@testset "README examples" begin
    readme = read(joinpath(@__DIR__, "..", "README.md"), String)
    blocks = [match.captures[1] for match in eachmatch(r"```julia\n(.*?)```"s, readme)]
    @test !isempty(blocks)
    examples = Module(:READMEExamples)
    for (index, block) in enumerate(blocks)
        Base.include_string(examples, block, "README block $index")
    end
end
