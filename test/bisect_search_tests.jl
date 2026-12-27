using MultiScaleArrays, Test

a = collect(3:3:30)
@test MultiScaleArrays.bisect_search(a, 20) == 7
@test MultiScaleArrays.bisect_search(a, 13) == 5
@test MultiScaleArrays.bisect_search(a, 12) == 4
for i in 1:30
    @test MultiScaleArrays.bisect_search(a, i) == ((i - 1) ÷ 3) + 1 #+1 for 1-based indexing
end

@testset "Insertion points" begin
    endpoints = [3, 3, 6, 6]
    @test MultiScaleArrays.bisect_search(Int[], 1) == 1
    @test MultiScaleArrays.bisect_search(endpoints, 0) == 1
    @test MultiScaleArrays.bisect_search(endpoints, 3) == 1
    @test MultiScaleArrays.bisect_search(endpoints, 4) == 3
    @test MultiScaleArrays.bisect_search(endpoints, 6) == 3
    @test MultiScaleArrays.bisect_search(endpoints, 7) == 5
end
