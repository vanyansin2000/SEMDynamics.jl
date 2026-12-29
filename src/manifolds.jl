# Included by PeriodicOrbits.jl; reuse its dynamics, integration, and linear algebra.
import CairoMakie: lines!

export Manifold, compute_manifold, lines!

"""
    Manifold{S}

周期轨道的稳定或不稳定流形轨迹集，由 `compute_manifold` 构造。

# Fields
- `kind::Symbol`: `:stable` 或 `:unstable`。
- `eigenvalue::Float64`: 所选实双曲方向的 Floquet 乘子。
- `trajectories::Vector{S}`: 各条分支的稠密 ODE 解；`sol.u[1]` 为扰动初值，
  `sol.t[1]` 为参考轨道相位。稳定流形沿时间反向传播，不稳定流形正向传播。
"""
struct Manifold{S}
    kind::Symbol
    eigenvalue::Float64
    trajectories::Vector{S}
end

"""
    compute_manifold(orbit::PeriodicOrbit; kwargs...) -> Manifold
    compute_manifold(x0, P; dynamics=cr3bp_eqm!, aux=Bcr4bp_Aux(), kwargs...)
        -> Manifold

传播一个周期的状态转移矩阵（STM），选取 monodromy 矩阵的实双曲特征方向，
沿参考轨道输运并施加小扰动，得到流形的数值近似。复用现有的 STM 动力学与
`integration`；`dynamics` 必须同时支持物理状态和 STM 扩展状态。

`PeriodicOrbit` 输入复用其初值、周期、动力学和 ODE 参数。向量输入支持四维
`[x, y, vx, vy]` 或六维 `[x, y, z, vx, vy, vz]`，必须另外提供完整周期 `P`，
且初值应已修正为周期轨道；本函数检查周期闭合，不执行打靶。

# Keywords
- `kind=:unstable`: `:stable` 反向传播，`:unstable` 正向传播。
- `branch=:both`: `:positive`、`:negative` 或 `:both`，对应特征方向两侧。
- `n=50`: 在 `[0, P)` 上均匀选取的相位数，每个相位生成一条或两条轨迹。
- `ε=1e-6`: 无量纲完整状态空间中的扰动范数；局部种子采用一阶近似。
- `duration=P`: 每条流形轨迹的无量纲传播时长，须为正数。
- `eigen_tol=1e-4`: 实特征值判定与单位圆排除容差，排除中性乘子的数值偏差。
- `closure_tol=1e-7`: 周期闭合误差上限为 `closure_tol * max(1, norm(x0))`。
- `abstol`, `reltol`: STM 与流形积分容差，默认均为 `1e-12`。
- `cb=nothing`: 仅用于流形传播的 callback，主动终止时保留已传播的轨迹。
- 其余关键字传给流形传播的 `solve`，例如 `maxiters`。

若有多个实双曲方向，仅选取模最小的稳定乘子或模最大的不稳定乘子。
没有所需方向或轨道不闭合时抛出 `ArgumentError`；积分失败时抛出
`ODESolveFailedError`。返回值可直接交给 `lines!(ax, manifold)`。
"""
function compute_manifold(orbit::PeriodicOrbit; kwargs...)
    return compute_manifold(
        orbit.x0, orbit.P; dynamics=orbit.f, aux=orbit.sol.prob.p, kwargs...,
    )
end

function compute_manifold(
    x0::AbstractVector{<:Real},
    P::Real;
    dynamics::Function=cr3bp_eqm!,
    aux=Bcr4bp_Aux(),
    kind::Symbol=:unstable,
    branch::Symbol=:both,
    n::Integer=50,
    ε::Real=1e-6,
    duration::Real=P,
    eigen_tol::Real=1e-4,
    closure_tol::Real=1e-7,
    abstol::Real=DEFAULT_INTEGRATION_TOLERANCE,
    reltol::Real=DEFAULT_INTEGRATION_TOLERANCE,
    cb=nothing,
    kwargs...,
)
    length(x0) in (4, 6) && all(isfinite, x0) || throw(ArgumentError(
        "流形初值必须是有限的四维或六维状态向量。",
    ))
    kind in (:stable, :unstable) || throw(ArgumentError("kind 必须为 :stable 或 :unstable。"))
    branch in (:positive, :negative, :both) || throw(ArgumentError(
        "branch 必须为 :positive、:negative 或 :both。",
    ))
    n > 0 || throw(ArgumentError("相位数 n 必须为正整数。"))
    for (name, value) in ((:P, P), (:ε, ε), (:duration, duration),
                          (:closure_tol, closure_tol), (:abstol, abstol), (:reltol, reltol))
        isfinite(value) && value > 0 || throw(ArgumentError("$name 必须为有限正数。"))
    end
    isfinite(eigen_tol) && 0 < eigen_tol < 1 || throw(ArgumentError(
        "eigen_tol 必须为 0 与 1 之间的有限正数。",
    ))

    state = Float64.(x0)
    dimension = length(state)
    parameters = ode_params(dynamics, (; abstol, reltol, dense=true), aux)
    extended = [state; vec(Matrix{Float64}(I, dimension, dimension))]
    reference = integration(extended, (0.0, Float64(P)), parameters; return_solution=true)
    SciMLBase.successful_retcode(reference) && reference.t[end] == Float64(P) ||
        throw(ODESolveFailedError("流形参考轨道的 STM 积分失败（retcode=$(reference.retcode)）。"))
    norm(reference.u[end][1:dimension] - state) <= closure_tol * max(1, norm(state)) ||
        throw(ArgumentError("参考轨道在周期 P 内不闭合，请先修正初值或周期。"))

    stm(u) = reshape(view(u, dimension+1:length(u)), dimension, dimension)
    decomposition = eigen(stm(reference.u[end]))
    candidates = findall(decomposition.values) do λ
        abs(imag(λ)) <= eigen_tol * max(1, abs(λ)) &&
            (kind === :stable ? abs(λ) < 1 - eigen_tol : abs(λ) > 1 + eigen_tol)
    end
    isempty(candidates) && throw(ArgumentError("参考周期轨道没有可用的 $kind 实双曲方向。"))
    # ponytail: 仅传播最强实双曲方向；多模态流形需要独立的子空间采样。
    magnitudes = abs.(decomposition.values[candidates])
    index = candidates[kind === :stable ? argmin(magnitudes) : argmax(magnitudes)]
    eigenvalue = real(decomposition.values[index])
    direction = real.(decomposition.vectors[:, index])
    direction .*= sign(direction[argmax(abs.(direction))])

    signs = branch === :both ? (-1, 1) : branch === :positive ? (1,) : (-1,)
    phases = range(0.0, Float64(P); length=n+1)[1:end-1]
    propagation_time = kind === :stable ? -Float64(duration) : Float64(duration)
    solve_options = merge(parameters.dynamicsargs, (; kwargs...))
    trajectories = map(collect(Iterators.product(signs, phases))) do (side, phase)
        u = reference(phase)
        local_direction = stm(u) * direction
        seed = u[1:dimension] + side * ε * local_direction / norm(local_direction)
        solution = integration(
            seed, (phase, phase + propagation_time), parameters;
            cb, odeargs=solve_options, return_solution=true,
        )
        SciMLBase.successful_retcode(solution) || throw(ODESolveFailedError(
            "流形轨迹传播失败（phase=$phase, retcode=$(solution.retcode)）。",
        ))
        return solution
    end
    return Manifold(kind, eigenvalue, vec(trajectories))
end

"""
    lines!(ax::Union{Axis,Axis3}, manifold::Manifold; samples=1000, kwargs...) -> Lines

在现有 Makie 轴上原位绘制全部流形轨迹，返回单个 `Lines` 图元。
`Axis` 绘制 x-y 投影，`Axis3` 绘制 x-y-z；四维平面状态在三维轴上取 z=0。
每条轨迹均匀采样 `samples` 个点（至少 2 个），轨迹之间用 `NaN` 分隔，
避免误连不同分支。其余关键字原样传给 Makie 的 `lines!`。
"""
function lines!(ax::Union{Axis,Axis3}, manifold::Manifold; samples::Integer=1000, kwargs...)
    samples >= 2 || throw(ArgumentError("samples 必须至少为 2。"))
    return _plot_trajectories!(ax, manifold.trajectories, samples, ax isa Axis3 ? 3 : 2; kwargs...)
end
