# SEMDynamics.jl

[English](README.md) | 中文

| 文档 | 构建 | 许可证 |
|:---:|:---:|:---:|
| [![稳定版文档](https://img.shields.io/badge/docs-stable-blue.svg)](https://vanyansin2000.github.io/SEMDynamics.jl/stable/) [![开发版文档](https://img.shields.io/badge/docs-dev-blue.svg)](https://vanyansin2000.github.io/SEMDynamics.jl/dev/) | [![CI](https://github.com/vanyansin2000/SEMDynamics.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/vanyansin2000/SEMDynamics.jl/actions/workflows/CI.yml) | [![许可证：MPL-2.0](https://img.shields.io/badge/license-MPL--2.0-green.svg)](LICENSE) |

`SEMDynamics.jl` 是一个用于地月受限多体问题数值轨迹分析的 Julia 包。它提供圆型受限三体问题
（CR3BP）和地月双圆受限四体问题（BCR4BP）的运动方程，以及状态转移矩阵传播、事件回调、
坐标变换、轨迹绘图，以及平面远距逆行轨道（DRO）和空间 Halo 轨道的微分修正与稳定／不稳定流形计算。

除非另有说明，状态均以无量纲旋转坐标系表示，时间和周期也均为无量纲量。

## 安装

本仓库的 0.2.1 包含泰勒传播和流形接口。要在相邻的 Julia 项目使用这个版本，
请从包含该版本的本地 Git 仓库安装，固定到当前提交。

```julia
using Pkg
rev = readchomp(`git -C ../SEMDynamics.jl rev-parse HEAD`)
Pkg.add(url="../SEMDynamics.jl", rev=rev)
```

`Pkg.add("SEMDynamics")` 会选择 General 中的已注册版本。

SEMDynamics 要求 Julia 1.12 或更高版本。

## 快速开始

积分一条平面 CR3BP 轨迹：

```julia
using SEMDynamics

u0 = [0.8, 0.1, 0.02, -0.03] # [x, y, vx, vy]
ode_args = (; reltol = 1e-12 , abstol = 1e-12) # 默认值
uf , ts , us = integration(u0, (0.0, 10.0), ode_params(cr3bp_eqm! , ode_args , Bcr4bp_Aux()))
# 或者简写为
uf , ts , us = integration(u0, (0.0, 10.0), ode_params(cr3bp_eqm!))
```

`integration` 默认将求解失败和 callback 主动终止均视为失败，返回三个 `nothing`，
用于拒绝打靶中的碰撞轨迹。需要检查终止结果时，传入 `return_solution=true`：

```julia
sol = integration(u0, (0.0, 10.0), ode_params(cr3bp_eqm!); return_solution=true)
sol.retcode # 检查完成、主动终止或数值失败
```

### 生成平面 DRO

`generate_DRO` 使用微分修正生成具有指定完整周期的平面 CR3BP 远距逆行轨道。默认种子是周期为
`pi` 的 2:1 DRO。

```julia
using SEMDynamics

orbit = generate_DRO(P=pi)
orbit.x0 # 旋转坐标系中的六维初始状态
orbit.P  # 无量纲完整周期
orbit.C  # Jacobi 常数
```

当目标周期偏离参考种子时，求解器会沿周期进行短步长延拓，每一步使用割线预测和 Newton 修正：

```julia
orbit = generate_DRO(P=3.4, continuation_step=0.05)
```

较小的 `continuation_step` 通常更稳健，但需要更多次修正。所有周期轨道种子均采用完整六维形式
`[x, y, z, vx, vy, vz]`；也可以显式提供更接近目标轨道的种子及其对应周期：

```julia
orbit = generate_DRO(
    P=3.4,
    seed=[1.1754, 0.0, 0.0, 0.0, -0.4943, 0.0],
    seed_period=pi,
)
```

`orbit.sol` 保存 `[-P, 2P]` 内的稠密解，供相邻周期查询以避免外插。

### 生成 Halo 轨道与 9:2 NRHO

Halo 轨道族使用 `branch` 和平动点选择。初值位于 x-z 对称面，形式为
`[x, 0, z, 0, vy, 0]`。

```julia
northern_l1 = generate_halo(branch=:northern, lp=:L1)
southern_l2 = generate_halo(branch=:southern, lp=:L2)

# 将所选轨道族延拓到另一个无量纲周期
continued = generate_halo(branch=:northern, lp=:L1, P=2.75)

# 将南族 L2 延拓至 9:2 月球会合共振周期
nrho = generate_nrho_9_2()
```

Halo 与 DRO 使用相同的 `[x, z, vy]` 未知量和 `[y, vx, vz] = 0` 半周期条件，
默认打靶容差均为 `1e-10`。Halo 的默认周期延拓步长为 `0.005`。

`orbit_shooting(dynamics!, state_guess, P)` 在固定周期 `P` 下修正对称面上的六维
初值，支持自定义动力学。自定义打靶方程使用
`solve_shooting_residual(residual!, initial_guess, parameters)`，可将标量等参数原样传给残差函数。

```julia
residual!(r, u, target) = (r[1] = u[1] - target)
corrected = solve_shooting_residual(residual!, [0.0], 2.0)  # [2.0]
```

参数类型不属于 `Real` 时，旧调用 `orbit_shooting(residual!, initial_guess, parameters)`
仍然可用。`orbit_shooting` 的第三个位置参数为实数时，始终表示轨道周期。

### 检测事件

本包提供与 DifferentialEquations.jl 兼容的回调函数。碰撞检测使用离散 callback，
在积分步末记录进入配置半径内的状态；其他穿越事件使用连续 callback。

```julia
using SEMDynamics
using DifferentialEquations

aux = Bcr4bp_Aux()
events = dynamic_events()
callback = CallbackSet(
    cb_p2collision(events),
    cb_enter(events; terminate=false),
    cb_escape(events),
)

u0 = [1.05, 0.0, 0.0, 0.2]
problem = ODEProblem(bcr4bp_eqm!, u0, (0.0, 10.0), aux)
solution = solve(problem, Vern7(); callback, reltol=1e-12, abstol=1e-12)
```

`cb_enter` 与 `cb_escape` 分别检测向内、向外穿越同一个第二主天体作用球。
近月点/远月点与近地点/远地点采用相同的组合接口：

```julia
earth_apses = cb_apse_p1(events; terminate_perigee=false, terminate_apogee=false)
lunar_apses = cb_apse_p2(events; terminate_perilune=false, terminate_apolune=false)
```

### 绘制轨道

```julia
using CairoMakie
using SEMDynamics

orbit = generate_DRO(P=pi)
figure = Figure()
axis = Axis(figure[1, 1], aspect=AxisAspect(1))
cr3bp_set_scn!(axis)
plotPO!(axis, orbit; color=:crimson, linewidth=2)
display(figure)
```

### 计算与绘制不变流形

`compute_manifold` 返回 `Manifold`，其中 `manifold.trajectories` 保存各条轨迹的
稠密 ODE 解。计算时将单周期 STM 的实双曲特征方向沿轨道输运，在各采样相位施加
小扰动，再将稳定分支反向传播、不稳定分支正向传播。

```julia
using SEMDynamics, CairoMakie

orbit = generate_halo(branch=:northern, lp=:L1)
unstable = compute_manifold(orbit; kind=:unstable, n=30, duration=5.0)
stable = compute_manifold(orbit; kind=:stable, n=30, duration=5.0)
# 已修正的四维或六维初值向量需同时提供完整轨道周期
from_state = compute_manifold(orbit.x0, orbit.P; n=10, duration=1.0)

figure = Figure()
ax = Axis3(figure[1, 1])
plotPO!(ax, orbit; color=:black)
lines!(ax, unstable; color=:crimson)
lines!(ax, stable; color=:royalblue)
display(figure)
```

`branch=:both` 在 `n` 个相位的两侧各生成一条轨迹，设为 `:positive` 或 `:negative`
可仅计算一侧。`ε=1e-6` 指定完整无量纲状态空间中的扰动范数；种子采用一阶局部
近似，可减小 `ε` 检查敏感性。若有多个实双曲方向，仅计算最强的稳定或不稳定方向。
不存在所需实双曲方向时抛出 `ArgumentError`。`eigen_tol=1e-4` 排除单位圆附近的乘子，
包括中性乘子的数值分裂；研究弱双曲性时可调整该阈值。向量输入应已在周期 `P` 后闭合，
本接口不自动打靶修正。自定义 `dynamics` 必须支持带 STM 的扩展状态。

`lines!` 在 `Axis` 上绘制 x-y 投影，在 `Axis3` 上绘制 x-y-z（平面状态取 z=0），
轨迹间使用 `NaN` 分隔。绘图属性传给 Makie，`samples=1000` 控制每条轨迹的采样点数。
积分容差默认均为 `1e-12`。`cb` 仅用于流形轨迹，callback 主动终止时保留截断轨迹，
求解失败则抛出 `ODESolveFailedError`。

## 状态约定

| 模型 | 状态 | 带 STM 的状态 |
| --- | --- | --- |
| 平面 CR3BP/BCR4BP | `[x, y, vx, vy]` | 20 个元素：状态之后为 4x4 STM |
| 空间 CR3BP/BCR4BP | `[x, y, z, vx, vy, vz]` | 42 个元素：状态之后为 6x6 STM |

`cr3bp_eqm!` 和 `bcr4bp_eqm!` 根据状态长度自动分派。对于 CR3BP，`compute_jacobi` 用于计算
Jacobi 常数。

## 主要接口

| 接口 | 说明 |
| --- | --- |
| `Bcr4bp_Aux()` | 创建地月模型的物理常数和无量纲参数。 |
| `cr3bp_eqm!` | 平面、空间及带 STM 状态的 CR3BP 运动方程。 |
| `bcr4bp_eqm!` | 平面、空间及带 STM 状态的地月 BCR4BP 运动方程。 |
| `generate_DRO(P=...)` | 生成经过微分修正的平面 CR3BP DRO。 |
| `generate_halo(branch=..., lp=...)` | 生成北族或南族的 L1/L2 CR3BP Halo 轨道。 |
| `generate_nrho_9_2()` | 将 L2 Halo 分支延拓至 9:2 月球会合共振周期。 |
| `orbit_shooting(dynamics!, state_guess, P)` | 在固定周期下修正对称轨道初值。 |
| `solve_shooting_residual(residual!, initial_guess, parameters)` | 求解自定义非线性打靶方程。 |
| `compute_manifold(orbit)` / `compute_manifold(x0, P)` | 计算稳定或不稳定流形轨迹，以 `Manifold` 保存。 |
| `lines!(ax, manifold)` | 在 Makie `Axis` 或 `Axis3` 上原位绘制流形。 |
| `compute_jacobi` | 计算 CR3BP Jacobi 常数。 |
| `cb_enter` / `cb_escape` | 检测向内/向外穿越第二主天体作用球。 |
| `cb_apse_p1` / `cb_apse_p2` | 检测近地点/远地点或近月点/远月点。 |
| `cb_*` | 碰撞、能量穿越、截面穿越等其他事件回调。 |
| `cr3bp_inertial_to_rotating` / `cr3bp_rotating_to_inertial` | 在惯性系和旋转系之间转换 CR3BP 状态。 |
| `plotPO!`、`plot_traj_rot!`、`plot_traj_inertial!` | 用于周期轨道或积分轨迹的 Makie 绘图工具。 |

可以在 Julia 帮助模式中查看导出方法及其参数：

```julia
help?> generate_DRO
help?> generate_halo
```

## 文档

在线文档位于
[vanyansin2000.github.io/SEMDynamics.jl](https://vanyansin2000.github.io/SEMDynamics.jl/stable/)。

在仓库根目录中执行以下命令可在本地构建文档：

```sh
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --project=docs docs/make.jl
```

生成的网站写入 `docs/build/`。

## 测试

在仓库根目录运行测试套件：

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

## 贡献

欢迎提交 issue 和 pull request。行为变更请同时提供测试，并使用 Julia docstring 记录公开 API。

## 许可证

SEMDynamics.jl 按照 [Mozilla Public License 2.0](LICENSE) 发布。
