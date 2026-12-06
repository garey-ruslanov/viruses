
using DifferentialEquations, Plots

plt = plot()

function h_constant_0(p, t)
    return [0.0]
end

function h_constant_1(p, t)
    return [1.0]
end

function h_constant_1(p, t, ::Type{Val{1}})
    return [0.0]
end

function rightside_DDE_1(u, h, p, t)
    return h(p, t - p.τ)
end

u0 = [1.0]
params = (τ = 1.0,)
problem_1 = DDEProblem(rightside_DDE_1, u0, h_constant_0, (0.0, 5.0), params; constant_lags=(params.τ))
solution_1 = solve(problem_1, MethodOfSteps(Tsit5()); abstol=1e-8, reltol=1e-8)
#plot!(plt, solution_1; ylim=(0.0, 12.0))

function rightside_DDE_neutral(u, h, p, t)
    return h(p, t - p.τ) .+ h(p, t - p.τ, Val{1})
end

u0 = [1.0]
params = (τ = 1.0,)
problem_neutral = DDEProblem(rightside_DDE_neutral, u0, h_constant_1, (0.0, 5.0), params; constant_lags=(params.τ))
solution_neutral = solve(problem_neutral, MethodOfSteps(Tsit5()); abstol=1e-8, reltol=1e-8)
#plot!(plt, solution_neutral)

function rightside_DDE_params(u, h, p, t)
    # todo
end

display(plt)
