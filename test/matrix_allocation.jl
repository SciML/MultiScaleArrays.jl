using Test
using ArrayInterface: zeromatrix, undefmatrix
using MultiScaleArrays

struct ProbeLeaf{T} <: AbstractMultiScaleArrayLeaf{T}
    values::Vector{T}
end

struct ProbeBranch{T} <: AbstractMultiScaleArray{T}
    nodes::Vector{ProbeLeaf{T}}
    values::Vector{T}
    end_idxs::Vector{Int}
end

struct ProbeRoot{T} <: AbstractMultiScaleArrayHead{T}
    nodes::Vector{ProbeBranch{T}}
    values::Vector{T}
    end_idxs::Vector{Int}
end

@testset "Multiscale matrix allocation" begin
    for T in (Float32, ComplexF64)
        @testset "$T" begin
            first_branch = construct(ProbeBranch, [ProbeLeaf(T[1, 2]), ProbeLeaf(T[3, 4, 5])], T[6])
            second_branch = construct(ProbeBranch, [ProbeLeaf(T[7, 8, 9])], T[])
            root = construct(ProbeRoot, [first_branch, second_branch], T[10])
            for (step, n) in enumerate((10, 12, 10))
                @test length(root) == n
                @testset "$(nameof(allocate)) at $n" for allocate in (zeromatrix, undefmatrix)
                    matrix = allocate(root)
                    @test matrix isa Matrix{T}
                    @test size(matrix) == (n, n)
                    @test matrix !== allocate(root)
                    if allocate === zeromatrix
                        @test all(iszero, matrix)
                    end
                end
                if step == 1
                    add_node!(root, ProbeLeaf(T[11, 12]), 2)
                elseif step == 2
                    remove_node!(root, 2, 2)
                end
            end
        end
    end
end

@testset "No reads from uninitialized tree" begin
    leaf = ProbeLeaf(Vector{BigFloat}(undef, 10))
    branch = construct(ProbeBranch, [leaf], BigFloat[])
    root = construct(ProbeRoot, [branch], BigFloat[])
    matrix = zeromatrix(root)
    @test matrix isa Matrix{BigFloat}
    @test size(matrix) == (10, 10)
    @test all(iszero, matrix)
end
