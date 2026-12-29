"""
CR3BP 和 BCR4BP 坐标转换与相位角工具。
"""

export cr3bp_inertial_to_rotating , cr3bp_rotating_to_inertial  
export bcr4bp_emrot_to_sb1rot, bcr4bp_sb1rot_to_emrot
export polar_angle_p2 , unwrap_phase

"""
    cr3bp_inertial_to_rotating(μ, t, state; center=:p1) -> SVector{4} or SVector{6}

将以指定主天体为原点的平面或空间惯性状态转换到 CR3BP 旋转系。

# Arguments
- `μ`: 系统质量比 ``m₂/(m₁+m₂)``。
- `t`: 无量纲时间，同时也是旋转角（弧度）。
- `state`: 惯性状态 `[x, y, vx, vy]` 或 `[x, y, z, vx, vy, vz]`；不转换 STM。

# Keywords
- `center=:p1`: 惯性状态原点，可取 `:p1` 或 `:p2`。

# Returns
返回同维数的旋转系静态向量。输入中心或状态维数非法时抛出 `ArgumentError`。
"""
function cr3bp_inertial_to_rotating end

function cr3bp_inertial_to_rotating(μ::Real, t::Real, state::AbstractVector; kwargs...)
    length(state) == 4 && return cr3bp_inertial_to_rotating(μ, t, SVector{4}(state); kwargs...)
    length(state) == 6 && return cr3bp_inertial_to_rotating(μ, t, SVector{6}(state); kwargs...)
    throw(ArgumentError("state must contain 4 or 6 elements; STM transformation is not supported."))
end

function cr3bp_inertial_to_rotating(μ::Real, t::Real, state::SVector{6,T}; kwargs...) where {T<:Real}
    planar = cr3bp_inertial_to_rotating(μ, t, SVector(state[1], state[2], state[4], state[5]); kwargs...)
    return SVector(planar[1], planar[2], state[3], planar[3], planar[4], state[6])
end

# 单一状态向量版本
function cr3bp_inertial_to_rotating(
    μ::Real,
    t::Real,
    state::SVector{4,T};
    center::Symbol=:p1,
) where {T<:Real}
    center in (:p1, :p2) || throw(ArgumentError("center must be :p1 or :p2."))
    s, c = sincos(t)
    x, y, vx, vy = state
    x_offset = center === :p1 ? -μ : 1 - μ
    return SVector(
        x * c + y * s + x_offset,
        y * c - x * s,
        vx * c + y * c + vy * s - x * s,
        vy * c - x * c - vx * s - y * s,
    )
end


"""
    cr3bp_rotating_to_inertial(μ, t, state; center=:p1) -> SVector{4} or SVector{6}

将平面或空间 CR3BP 旋转状态转换到以指定主天体为原点的惯性系。

# Arguments
- `μ`: 系统质量比。
- `t`: 无量纲时间/旋转角。
- `state`: 旋转系状态 `[x, y, vx, vy]` 或 `[x, y, z, vx, vy, vz]`；不转换 STM。

# Keywords
- `center=:p1`: 输出惯性坐标系的原点，可取 `:p1` 或 `:p2`。

# Returns
返回同维数的惯性系静态向量；该函数是
`cr3bp_inertial_to_rotating` 的逆变换。
"""
function cr3bp_rotating_to_inertial end

function cr3bp_rotating_to_inertial(μ::Real, t::Real, state::AbstractVector; kwargs...)
    length(state) == 4 && return cr3bp_rotating_to_inertial(μ, t, SVector{4}(state); kwargs...)
    length(state) == 6 && return cr3bp_rotating_to_inertial(μ, t, SVector{6}(state); kwargs...)
    throw(ArgumentError("state must contain 4 or 6 elements; STM transformation is not supported."))
end

function cr3bp_rotating_to_inertial(μ::Real, t::Real, state::SVector{6,T}; kwargs...) where {T<:Real}
    planar = cr3bp_rotating_to_inertial(μ, t, SVector(state[1], state[2], state[4], state[5]); kwargs...)
    return SVector(planar[1], planar[2], state[3], planar[3], planar[4], state[6])
end

# 单一状态向量版本
function cr3bp_rotating_to_inertial(
    μ::Real,
    t::Real,
    state::SVector{4,T};
    center::Symbol=:p1,
) where {T<:Real}
    center in (:p1, :p2) || throw(ArgumentError("center must be :p1 or :p2."))
    s, c = sincos(t)
    x, y, vx, vy = state
    x_relative = center === :p1 ? μ + x : μ + x - 1
    return SVector(
        c * x_relative - y * s,
        s * x_relative + y * c,
        vx * c - s * x_relative - y * c - vy * s,
        c * x_relative + vy * c + vx * s - y * s,
    )
end

function _bcr4bp_rotation(θs, state, aux)
    n = length(state)
    n in (4, 6) || throw(ArgumentError("state must contain 4 or 6 elements"))
    state = n == 4 ? SVector{4}(state) : SVector{6}(state)
    indices = n == 4 ? SVector(1, 2) : SVector(1, 2, 3)
    position = state[indices]
    velocity = state[indices .+ length(indices)]

    s, c = sincos(θs)
    C = @SMatrix [-c -s 0; s -c 0; 0 0 1]
    dC = aux.EMRot.ws * @SMatrix [s -c 0; c s 0; 0 0 0]
    offset = SVector(1 - aux.SB1Rot.μ, 0, 0)
    dim = aux.dim
    return (position, velocity, C[indices, indices], dC[indices, indices],
            offset[indices], dim.EMRot_l / dim.SB1Rot_l, dim.EMRot_v / dim.SB1Rot_v)
end

"""
    bcr4bp_emrot_to_sb1rot(t_em, state, aux=Bcr4bp_Aux()) -> (t_sb1, state_sb1)

将地月旋转系的无量纲时间和状态转换到太阳–地月质心旋转系。
支持平面状态 `[x, y, vx, vy]` 和空间状态 `[x, y, z, vx, vy, vz]`，
返回目标系的无量纲时间和同维数的 `SVector`。
两系的相位满足 `θm = π - θs`，其中 `θs = t_em * aux.EMRot.ws`。
"""
function bcr4bp_emrot_to_sb1rot(t_em::Real, state::AbstractVector, aux=Bcr4bp_Aux())
    θs = t_em * aux.EMRot.ws
    t_sb1 = (π - θs) / aux.SB1Rot.wm
    r, v, C, dC, offset, length_scale, velocity_scale = _bcr4bp_rotation(θs, state, aux)
    r_sb1 = length_scale * (C * r) + offset
    v_sb1 = velocity_scale * (dC * r + C * v)
    return t_sb1, vcat(r_sb1, v_sb1)
end

"""
    bcr4bp_sb1rot_to_emrot(t_sb1, state, aux=Bcr4bp_Aux()) -> (t_em, state_em)

将太阳–地月质心旋转系的无量纲时间和状态转换到地月旋转系。
支持平面和空间状态，返回目标系的无量纲时间和同维数的 `SVector`。
这是 [`bcr4bp_emrot_to_sb1rot`](@ref) 的逆变换。
"""
function bcr4bp_sb1rot_to_emrot(t_sb1::Real, state::AbstractVector, aux=Bcr4bp_Aux())
    θs = π - t_sb1 * aux.SB1Rot.wm
    t_em = θs / aux.EMRot.ws
    r, v, C, dC, offset, length_scale, velocity_scale = _bcr4bp_rotation(θs, state, aux)
    r_em = transpose(C) * ((r - offset) / length_scale)
    v_em = transpose(C) * (v / velocity_scale - dC * r_em)
    return t_em, vcat(r_em, v_em)
end

"""
    polar_angle_p2(μ, u) -> (angle, angular_rate)

把极坐标形式 `u = [ρ, θ, ρ̇, θ̇]` 转换为相对第二主天体的方位角及其导数。

# Returns
返回 `(Ψ, dΨ)`，分别为包裹到 `[-π, π]` 的角度和无量纲角速度。
"""
@inline function polar_angle_p2(μ, u)
    ρ, θ, ρdot, θdot = u
    r = 1 + ρ
    s, c = sincos(θ)
    
    x = r * c - μ
    y = r * s
    Ψ = atan(y, x - (1 - μ)) 

    num = -s*ρdot + (r^2 - r*c)*θdot
    den = r^2 - 2r*c + 1
    dΨ = num/den
    return Ψ , dΨ
end

"""
    unwrap_phase(μ, sol) -> Vector

计算 ODE 解中每个状态相对第二主天体的方位角，并消除相邻样本之间的 ``2π``
跳变。

# Arguments
- `μ`: CR3BP 质量比。
- `sol`: 状态按 `[ρ, θ, ρ̇, θ̇, ...]` 排列的 `ODESolution`。

# Returns
返回与 `sol.u` 等长的累计连续相位向量。
"""
function unwrap_phase(μ, sol::ODESolution)
    Ψ = map(u -> first(polar_angle_p2(μ, u)), sol.u)
    isempty(Ψ) && return Ψ
    Ψ_unwrapped = similar(Ψ)
    Ψ_unwrapped[1] = Ψ[1]
    for j in Iterators.drop(eachindex(Ψ), 1)
        i = prevind(Ψ, j)
        d = mod(Ψ[j] - Ψ[i] + π, 2π) - π
        Ψ_unwrapped[j] = Ψ_unwrapped[i] + d
    end
    return Ψ_unwrapped
end
