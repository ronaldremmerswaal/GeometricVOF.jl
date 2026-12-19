using Aqua
using Test

@testset verbose=true "Aqua" begin
    Aqua.test_all(GeometricVOF)
end
