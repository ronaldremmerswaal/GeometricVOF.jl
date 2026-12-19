using Aqua
using Test

@testset verbose=true "Aqua" begin
    # piracy check is enabled once Meshes.normal(::Segment) is no longer extended
    Aqua.test_all(GeometricVOF; piracies=false)
end
