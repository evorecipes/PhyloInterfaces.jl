using Test
using PhyloInterfaces

struct _DummyTimeTree <: AbstractTimeTree
    edge::Matrix{Int}
    el::Vector{Float64}
    labels::Vector{String}
    heights::Vector{Float64}
    tdates::Vector{Float64}
end

PhyloInterfaces.ntips(t::_DummyTimeTree) = length(t.labels)
PhyloInterfaces.ninternal(t::_DummyTimeTree) = length(t.heights) - length(t.labels)
PhyloInterfaces.tip_labels(t::_DummyTimeTree) = t.labels
PhyloInterfaces.edge_matrix(t::_DummyTimeTree) = (t.edge, t.el)
PhyloInterfaces.node_heights(t::_DummyTimeTree) = t.heights
PhyloInterfaces.tip_dates(t::_DummyTimeTree) = t.tdates
PhyloInterfaces.node_times(t::_DummyTimeTree) = maximum(t.tdates) .- t.heights
PhyloInterfaces.write_newick(t::_DummyTimeTree) = "($(t.labels[1]):$(t.el[1]),$(t.labels[2]):$(t.el[2]));"
PhyloInterfaces.read_newick(::Type{_DummyTimeTree}, s::AbstractString; T_dummy::Float64 = 1.0) =
    _DummyTimeTree([3 1; 3 2], [T_dummy, T_dummy], ["A", "B"], [0.0, 0.0, T_dummy], [2.0, 2.0])

struct _DummyTraj <: AbstractDemographicTrajectory
    d::Vector{String}
end
PhyloInterfaces.demes(tr::_DummyTraj) = tr.d

struct _DummyPrior <: AbstractTreePrior end

@testset "PhyloInterfaces.jl" begin
    t = _DummyTimeTree([3 1; 3 2], [1.5, 0.5], ["A", "B"], [0.0, 1.0, 1.5], [2020.0, 2019.0])
    @test t isa AbstractTimeTree
    @test t isa AbstractRootedTree
    @test t isa AbstractPhyloTree
    @test ntips(t) == 2
    @test ninternal(t) == 1
    @test ntotal_nodes(t) == 3
    @test root_node(t) == 3
    @test is_tip(t, 1) && is_tip(t, 2) && !is_tip(t, 3)
    @test is_root(t, 3) && !is_root(t, 1)
    @test tip_labels(t) == ["A", "B"]
    @test tip_states(t) === nothing
    @test isapprox(tree_length(t), 2.0)
    @test isapprox(root_height(t), 1.5)
    @test isapprox(root_distances(t), [1.5, 0.5, 0.0])
    @test isapprox(node_times(t), [2020.0, 2019.0, 2018.5])
    @test write_newick(t) == "(A:1.5,B:0.5);"

    @test collect(trees(t)) == [t]
    @test trees([t, t]) == [t, t]

    # Newick reader registration and dispatch
    @test_throws ErrorException read_newick("(A:1,B:1);")
    register_newick_reader!(_DummyTimeTree; priority = 5, kwarg_hint = :T_dummy)
    t2 = read_newick("(A:1,B:1);"; T_dummy = 2.5)
    @test t2 isa _DummyTimeTree
    @test isapprox(root_height(t2), 2.5)
    t3 = read_newick(_DummyTimeTree, "(A:1,B:1);"; T_dummy = 3.0)
    @test isapprox(root_height(t3), 3.0)

    tr = _DummyTraj(["Y1", "Y2", "Y3"])
    @test demes(tr) == ["Y1", "Y2", "Y3"]
    @test ndemes(tr) == 3

    @test !supports_ad_params(_DummyPrior())
end
