@testset "periodic-orbit manifolds" begin
    # A periodic oscillator with rotating, analytically known Floquet directions.
    function saddle_center!(du, u, p, t)
        rate = get(p, :rate, 0.2)
        a, b = rate * cos(2t), rate * sin(2t)
        A = [a 0 b-1 0; 0 0 0 1; b+1 0 -a 0; 0 -1 0 0]
        mul!(view(du, 1:4), A, view(u, 1:4))
        if length(u) == 20
            mul!(reshape(view(du, 5:20), 4, 4), A, reshape(view(u, 5:20), 4, 4))
        end
        return nothing
    end
    x0 = [0.0, 1.0, 0.0, 0.0]
    P = 2pi
    ε = 1e-5
    results = Dict{Symbol,Manifold}()
    for kind in (:stable, :unstable)
        manifold = compute_manifold(x0, P; dynamics=saddle_center!, kind, n=3, ε, duration=0.4)
        results[kind] = manifold
        @test manifold.kind === kind
        @test length(manifold.trajectories) == 6
        @test manifold.eigenvalue ≈ exp((kind === :stable ? -0.2 : 0.2) * P) rtol=1e-9
        for (index, sol) in enumerate(manifold.trajectories)
            phase = (index - 1) ÷ 2 * P / 3
            side = isodd(index) ? -1 : 1
            @test first(sol.t) ≈ phase
            time = phase + (kind === :stable ? -0.4 : 0.4)
            @test last(sol.t) ≈ time
            direction(t) = kind === :stable ? [-sin(t), cos(t)] : [cos(t), sin(t)]
            @test sol.u[1][[1, 3]] ≈ side * ε * direction(phase) atol=1e-11
            @test sol.u[end][[1, 3]] ≈ side * ε * exp(0.08) * direction(time) atol=1e-11
            @test norm(sol.u[1] - [0.0, cos(phase), 0.0, -sin(phase)]) ≈ ε atol=1e-10
        end
    end
    @test_throws ArgumentError compute_manifold(
        x0, P; dynamics=saddle_center!, aux=(; rate=0.0), n=1,
    )
    custom_aux = (; rate=0.3)
    reference = solve(ODEProblem(saddle_center!, x0, (0.0, P), custom_aux), Vern7();
                      abstol=1e-12, reltol=1e-12)
    custom_orbit = PeriodicOrbit(x0, 0.0, P, saddle_center!, reference)
    custom_result = compute_manifold(custom_orbit; n=1, duration=0.1)
    @test custom_result.eigenvalue ≈ exp(0.3P) rtol=1e-9
    @test custom_result.trajectories[1].prob.p === custom_aux
    for (branch, side) in ((:negative, -1), (:positive, 1))
        manifold = compute_manifold(x0, P; dynamics=saddle_center!, branch, n=1, duration=0.1)
        @test length(manifold.trajectories) == 1
        @test sign(manifold.trajectories[1].u[1][1]) == side
    end

    figure = Figure()
    for (column, axis) in enumerate((Axis(figure[1, 1]), Axis3(figure[1, 2])))
        plot = lines!(axis, results[:unstable]; samples=8, color=:red)
        points = plot[1][]
        @test length(points) == 6 * 9
        @test count(point -> any(isnan, point), points) == 6
        @test plot.color[] == RGBAf(1, 0, 0, 1)
        if column == 2
            @test all(point -> isnan(point[3]) || point[3] == 0, points)
        end
    end
    @test_throws ArgumentError lines!(Axis(Figure()[1, 1]), results[:stable]; samples=1)

    # Exercise the native six-state CR3BP STM and PeriodicOrbit overload together.
    orbit = generate_halo()
    for kind in (:stable, :unstable)
        manifold = compute_manifold(orbit; kind, n=2, duration=0.02)
        @test manifold isa Manifold
        @test length(manifold.trajectories) == 4
        @test all(length(sol.u[1]) == 6 for sol in manifold.trajectories)
        from_state = compute_manifold(orbit.x0, orbit.P; kind, n=2, duration=0.02)
        @test manifold.trajectories[1].u[end] ≈ from_state.trajectories[1].u[end]
        plot = lines!(Axis3(Figure()[1, 1]), manifold; samples=4)
        @test length(plot[1][]) == 20
    end
    # Neutral multipliers may split slightly around one in the numerical STM.
    dro = generate_DRO()
    for kind in (:stable, :unstable)
        @test_throws ArgumentError compute_manifold(dro; kind, n=1, duration=0.01)
    end

    @test_throws ArgumentError compute_manifold(zeros(5), P)
    @test_throws ArgumentError compute_manifold(fill(NaN, 4), P)
    for options in ((; n=0), (; ε=0.0), (; duration=Inf), (; kind=:center),
                    (; branch=:left), (; eigen_tol=1.0), (; closure_tol=NaN))
        @test_throws ArgumentError compute_manifold(x0, P; options...)
    end
    @test_throws ArgumentError compute_manifold(x0, -P)
    @test_throws ArgumentError compute_manifold(x0, 1.0; dynamics=saddle_center!)
    @test_throws ODESolveFailedError compute_manifold(
        x0, P; dynamics=saddle_center!, n=1, duration=10.0, maxiters=1,
    )
    callback = DiscreteCallback((u, t, integrator) -> true, terminate!)
    stopped = compute_manifold(x0, P; dynamics=saddle_center!, n=1, cb=callback)
    @test all(sol.retcode == ReturnCode.Terminated for sol in stopped.trajectories)
end
