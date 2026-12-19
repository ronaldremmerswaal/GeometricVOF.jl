@testset "docstrings" begin
    if isdefined(Base.Docs, :hasdoc)
        for name in names(GeometricVOF)
            @test Base.Docs.hasdoc(GeometricVOF, name)
        end
    else
        meta = Base.Docs.meta(GeometricVOF)
        for name in names(GeometricVOF)
            @test haskey(meta, Base.Docs.Binding(GeometricVOF, name))
        end
    end
end
