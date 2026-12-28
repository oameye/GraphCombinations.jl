using Test
using JET: JET
using GraphCombinations

@testset "JET" begin
    report = JET.report_package(GraphCombinations; target_modules=(GraphCombinations,))
    @test isempty(JET.get_reports(report))
end
