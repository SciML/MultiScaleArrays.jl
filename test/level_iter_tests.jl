using MultiScaleArrays, Test

struct Cell{B} <: AbstractMultiScaleArrayLeaf{B}
    values::Vector{B}
end
struct Population{T <: AbstractMultiScaleArray, B <: Number} <: AbstractMultiScaleArray{B}
    nodes::Vector{T}
    values::Vector{B}
    end_idxs::Vector{Int}
end
struct Tissue{T <: AbstractMultiScaleArray, B <: Number} <: AbstractMultiScaleArray{B}
    nodes::Vector{T}
    values::Vector{B}
    end_idxs::Vector{Int}
end
struct Embryo{T <: AbstractMultiScaleArray, B <: Number} <: AbstractMultiScaleArrayHead{B}
    nodes::Vector{T}
    values::Vector{B}
    end_idxs::Vector{Int}
end
struct TupleLevelNode{N <: Tuple} <: AbstractMultiScaleArray{Float64}
    nodes::N
    values::Vector{Float64}
    end_idxs::Vector{Int}
end

@noinline function tuple_pair_sum(root, depth::Int)
    total = 0.0
    for (x, y) in LevelIter(depth, root, root)
        total += x.values[1] * y.values[1]
    end
    return total
end

cell1 = Cell([1.0, 2.0, 3.0])
cell2 = Cell([4.0, 5.0])
cell3 = Cell([3.0, 2.0, 5.0])
cell4 = Cell([4.0, 6.0])
p1 = construct(Population, deepcopy([cell1, cell2]))
p2 = construct(Population, deepcopy([cell3, cell4]))
tis1 = construct(Tissue, deepcopy([p1, p2]))
tis2 = construct(Tissue, deepcopy([p2, p1]))
em = construct(Embryo, deepcopy([tis1, tis2]))

@test level_iter(em, 1) == em.nodes

pops = collect(level_iter(em, 2))
@test length(pops) == 4
@test pops[1] == em.nodes[1].nodes[1]
@test pops[2] == em.nodes[1].nodes[2]
@test pops[3] == em.nodes[2].nodes[1]
@test pops[4] == em.nodes[2].nodes[2]

cells = collect(level_iter(em, 3))
@test length(cells) == 8
@test cells[1] == em.nodes[1].nodes[1].nodes[1]
@test cells[end] == em.nodes[2].nodes[2].nodes[2]

@testset "Level iterator boundaries" begin
    @test level_iter(em, 1) === em.nodes
    @test collect(LevelIter(1, em)) == [(node,) for node in em.nodes]
    @test first(LevelIter(1)) === ()
    @test collect(LevelIter(2, em, em, em)) == [(node, node, node) for node in pops]

    empty_tissue = construct(Tissue, typeof(p1)[], [7.0])
    uneven = construct(Embryo, [empty_tissue, tis1])
    @test collect(level_iter(uneven, 2)) == tis1.nodes
    @test collect(LevelIter(2, uneven, em)) == collect(zip(tis1.nodes, pops))
    ranges = Tuple{Int, Int}[]
    for (_, lo, hi) in LevelIterIdx(uneven, 2)
        push!(ranges, (lo, hi))
    end
    @test ranges == [(1, 5), (6, 10)]
    @test isempty(level_iter(empty_tissue, 2))
    @test isempty(LevelIter(2, empty_tissue, uneven))
    @test isnothing(iterate(LevelIterIdx(empty_tissue, 2)))

    @test_throws "has no field" iterate(level_iter(em, 4))
    @test_throws "has no field" iterate(LevelIter(4, em))
    @test_throws "has no field" iterate(LevelIterIdx(em, 4))
end

@testset "Runtime-depth tuple zip allocations" begin
    branches = ntuple(_ -> construct(TupleLevelNode, ntuple(_ -> Cell([1.0]), 16)), 16)
    root = construct(TupleLevelNode, branches)
    depth = parse(Int, "2")
    @test tuple_pair_sum(root, depth) == 256.0
    @test (@allocated tuple_pair_sum(root, depth)) <= 1_000_000
end
