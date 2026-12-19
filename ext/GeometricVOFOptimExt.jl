module GeometricVOFOptimExt

using GeometricVOF
using Optim
using Meshes: Point
using Unitful: Quantity, ustrip

import GeometricVOF: Cell, _cell_centroid, _gather_stencil!,
    _parabola_with_area, _parabolic_lvira_costfun, _validate_fraction,
    _validate_stencil_lengths, normal_to_angle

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
    function cost_and_gradient(x)
        angle_in = x[1]
        scaled_curvature_in = x[2]
        curvature_in = scaled_curvature_in / scale
        parabola_in = _parabola_with_area(angle_in, curvature_in, target_area, c,
            origin; workspace=workspace)
        cost, dangle, dcurvature = _parabolic_lvira_costfun(parabola_in, αs, c,
            workspace)
        return cost, dangle, dcurvature / scale
    end
    objective(x) = first(cost_and_gradient(x))
    function gradient!(storage, x)
        _, dangle, dcurvature = cost_and_gradient(x)
        storage[1] = dangle
        storage[2] = dcurvature
        return storage
    end
    lower = [θ0 - π, ustrip(κbounds[1] * scale)]
    upper = [θ0 + π, ustrip(κbounds[2] * scale)]
    initial = [θ0, clamp(0.0, lower[2], upper[2])]
    result = Optim.optimize(objective, gradient!, lower, upper, initial,
        Optim.Fminbox(Optim.LBFGS(linesearch=Optim.LineSearches.BackTracking())),
        Optim.Options(iterations=maxiters))
    minimizer = Optim.minimizer(result)
    angle_final = minimizer[1]
    curvature_final = minimizer[2] / scale
    return _parabola_with_area(angle_final, curvature_final, target_area, c,
        origin; workspace=workspace)
end

end
