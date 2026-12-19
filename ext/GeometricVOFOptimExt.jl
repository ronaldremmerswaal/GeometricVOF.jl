module GeometricVOFOptimExt

using GeometricVOF
using Optim
using Meshes: Point
using Unitful: Quantity, ustrip

import GeometricVOF: Cell, _cached_shift_guess, _cell_centroid, _gather_stencil!,
    _parabola_with_area, _parabolic_lvira_costfun, _reset_parabolic_shift_cache!,
    _set_parabolic_shift_cache!, _validate_fraction,
    _validate_stencil_lengths, normal_to_angle

mutable struct _ProstCostState
    valid::Bool
    angle::Float64
    scaled_curvature::Float64
    cost::Float64
    dangle::Float64
    dcurvature::Float64
end

function GeometricVOF.prost(p0::PlanarHS{2}, α::Real, c::Cell,
    αs::AbstractArray{<:Real}, cs;
    curvature_bounds=nothing,
    areas::Union{Nothing,AbstractArray}=nothing,
    origin::Point=_cell_centroid(c),
    workspace::Workspace=Workspace(c),
    maxiters::Integer=100,
)
    _validate_fraction(α)
    _validate_stencil_lengths(αs, cs, areas)
    _gather_stencil!(workspace, cs, areas)
    target_area = α * smeasure(c)
    scale = sqrt(abs(smeasure(c)))
    raw_κbounds = isnothing(curvature_bounds) ? (-8 / scale, 8 / scale) : curvature_bounds
    κbounds = (float(raw_κbounds[1]), float(raw_κbounds[2]))
    κbounds[1] < κbounds[2] || throw(ArgumentError("curvature_bounds must be increasing"))
    θ0 = normal_to_angle(p0.𝛈)
    cache = _reset_parabolic_shift_cache!(workspace).parabolic_shift
    state = _ProstCostState(false, 0.0, 0.0, 0.0, 0.0, 0.0)
    function evaluate!(x)
        if state.valid && x[1] == state.angle &&
           x[2] == state.scaled_curvature
            return state.cost, state.dangle, state.dcurvature
        end
        angle_in = x[1]
        scaled_curvature_in = x[2]
        curvature_in = scaled_curvature_in / scale
        parabola_in = _parabola_with_area(angle_in, curvature_in, target_area,
            c, origin, _cached_shift_guess(cache), workspace)
        cost, dangle, dcurvature = _parabolic_lvira_costfun(parabola_in, αs, c,
            workspace)
        _set_parabolic_shift_cache!(workspace, parabola_in.shift)
        dcurvature_scaled = dcurvature / scale
        state.valid = true
        state.angle = angle_in
        state.scaled_curvature = scaled_curvature_in
        state.cost = cost
        state.dangle = dangle
        state.dcurvature = dcurvature_scaled
        return cost, dangle, dcurvature_scaled
    end
    objective(x) = first(evaluate!(x))
    function gradient!(storage, x)
        _, dangle, dcurvature = evaluate!(x)
        storage[1] = dangle
        storage[2] = dcurvature
        return storage
    end
    lower = [θ0 - π, ustrip(κbounds[1] * scale)]
    upper = [θ0 + π, ustrip(κbounds[2] * scale)]
    initial = [θ0, clamp(0.0, lower[2], upper[2])]
    options = Optim.Options(iterations=maxiters)
    linesearch = Optim.LineSearches.BackTracking()
    result = Optim.optimize(objective, gradient!, initial,
        Optim.LBFGS(linesearch=linesearch), options)
    minimizer = Optim.minimizer(result)
    curvature_final = minimizer[2] / scale
    # The unconstrained result is kept only if it converged with the curvature
    # inside its bounds (the angle is periodic and needs no bound).
    if !Optim.converged(result) ||
       !(κbounds[1] < curvature_final < κbounds[2])
        _reset_parabolic_shift_cache!(workspace)
        state.valid = false
        result = Optim.optimize(objective, gradient!, lower, upper, initial,
            Optim.Fminbox(Optim.LBFGS(linesearch=linesearch)), options)
        minimizer = Optim.minimizer(result)
    end
    angle_final = minimizer[1]
    curvature_final = minimizer[2] / scale
    return _parabola_with_area(angle_final, curvature_final, target_area, c,
        origin, _cached_shift_guess(cache), workspace)
end

end
