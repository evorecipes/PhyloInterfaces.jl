"""
    PhyloInterfaces

Lightweight, zero-dependency shared interface package for the `evorecipes`
phylogenetic and phylodynamic Julia ecosystem (`PhyloInference.jl`,
`Phylodynamics.jl`, and downstream tools).

Defines:
1. Shared abstract tree, demographic trajectory, and tree-prior type hierarchies.
2. Standard APE-indexed (`1:ntips` tips, `ntips + 1` root) tree accessors with
   unambiguous time/height conventions (`node_heights` = backward height from
   the most recent tip, `root_distances` = forward distance from the root,
   `node_times` = forward calendar/simulation time).
3. Shared Newick I/O verbs (`read_newick`, `write_newick`) with typed dispatch
   and zero-collision multi-package loading.
4. Generic tree-collection (`trees`), demographic-trajectory, and tree-prior traits.
"""
module PhyloInterfaces

# ------------------------------------------------------------------------------
# Exports
# ------------------------------------------------------------------------------

export AbstractPhyloTree,
       AbstractUnrootedTree,
       AbstractRootedTree,
       AbstractTimeTree,
       AbstractDemographicTrajectory,
       AbstractTreePrior,
       AbstractStructuredCoalescentPrior

export ntips,
       ninternal,
       ntotal_nodes,
       root_node,
       is_tip,
       is_root,
       tip_labels,
       edge_matrix,
       branch_lengths,
       tree_length,
       tip_dates,
       tip_states,
       node_heights,
       node_times,
       root_distances,
       root_height

export read_newick,
       write_newick,
       register_newick_reader!

export trees

export demes,
       ndemes,
       trajectory_heights,
       trajectory_times,
       birth_matrices,
       migration_matrices,
       population_vectors

export tree_logpdf,
       tree_logpdf_and_height_gradient!,
       supports_ad_params

# ------------------------------------------------------------------------------
# 1. Abstract Type Hierarchy
# ------------------------------------------------------------------------------

"""
    AbstractPhyloTree

Abstract supertype for all phylogenetic trees following APE `phylo` node numbering:
tips `1:ntips(t)`, root `ntips(t) + 1`, and remaining internal nodes
`(ntips(t) + 2):ntotal_nodes(t)`.
"""
abstract type AbstractPhyloTree end

"""Abstract supertype for unrooted phylogenetic trees (branch lengths in substitutions)."""
abstract type AbstractUnrootedTree <: AbstractPhyloTree end

"""Abstract supertype for rooted phylogenetic trees."""
abstract type AbstractRootedTree <: AbstractPhyloTree end

"""
    AbstractTimeTree <: AbstractRootedTree

Abstract supertype for time-scaled (dated) rooted phylogenies carrying tip dates
and backward node heights (`node_heights(t)`) / forward calendar times (`node_times(t)`).
"""
abstract type AbstractTimeTree <: AbstractRootedTree end

"""
    AbstractDemographicTrajectory

Abstract supertype for structured demographic histories (`F` transmission/birth
matrices, `G` migration matrices, `Y` deme population sizes) shared between
`Phylodynamics.TFGY` and `PhyloInference.DemographicTrajectory`.
"""
abstract type AbstractDemographicTrajectory end

"""Abstract supertype for phylogenetic tree priors (coalescent, birth-death, etc.)."""
abstract type AbstractTreePrior end

"""Abstract supertype for structured coalescent / compartmental epidemic tree priors."""
abstract type AbstractStructuredCoalescentPrior <: AbstractTreePrior end

# ------------------------------------------------------------------------------
# 2. Core APE-Indexed Tree Query Interface
# ------------------------------------------------------------------------------

"""Return the number of tips (leaves) in `tree`."""
function ntips end

"""Return the number of internal nodes in `tree`."""
function ninternal end

"""Return total number of nodes `ntips(tree) + ninternal(tree)`."""
ntotal_nodes(tree::AbstractPhyloTree) = ntips(tree) + ninternal(tree)

"""Return the root node index (APE convention: `ntips(tree) + 1`)."""
root_node(tree::AbstractPhyloTree) = ntips(tree) + 1

"""Return `true` if node `u` is a tip (`1 <= u <= ntips(tree)`)."""
is_tip(tree::AbstractPhyloTree, u::Int) = 1 <= u <= ntips(tree)

"""Return `true` if node `u` is the root node."""
is_root(tree::AbstractPhyloTree, u::Int) = u == root_node(tree)

"""Return the `Vector{String}` of tip labels ordered `1:ntips(tree)`."""
function tip_labels end

"""
    edge_matrix(tree::AbstractPhyloTree) -> (edge::Matrix{Int}, edge_length::Vector{Float64})

Return an APE-style `nedges × 2` `(parent, child)` integer matrix and matching
vector of branch lengths.
"""
function edge_matrix end

"""Return the vector of branch lengths (indexed per node or per edge depending on tree type)."""
function branch_lengths end

"""Return the sum of all branch lengths in `tree`."""
function tree_length(tree::AbstractPhyloTree)
    _, el = edge_matrix(tree)
    return sum(el)
end

"""Return forward calendar/sampling dates for tips `1:ntips(tree)`."""
function tip_dates end

"""Return integer deme/state assignments for tips `1:ntips(tree)` (or `nothing` if unannotated)."""
tip_states(::AbstractPhyloTree) = nothing

"""
    node_heights(tree::AbstractPhyloTree) -> Vector{Float64}

Return **backward** heights from the most recent tip (`height[latest_tip] == 0.0`,
`height[root] == root_height(tree)`). Matches BEAST, `TimeTree`, and `DatedTree.heights`.

For forward branch-length distances from the root (`dist[root] == 0.0`), use
[`root_distances`](@ref).
"""
function node_heights end

"""
    node_times(tree::AbstractPhyloTree) -> Vector{Float64}

Return **forward** calendar or simulation times for every node `1:ntotal_nodes(tree)`.
"""
function node_times end

"""
    root_distances(tree::AbstractPhyloTree) -> Vector{Float64}

Return **forward** path-length distances from the root (`dist[root] == 0.0`).
"""
function root_distances(tree::AbstractPhyloTree)
    edge, el = edge_matrix(tree)
    ntot = ntotal_nodes(tree)
    r = root_node(tree)
    children_map = [Tuple{Int, Float64}[] for _ in 1:ntot]
    for e in 1:size(edge, 1)
        push!(children_map[edge[e, 1]], (edge[e, 2], Float64(el[e])))
    end
    dists = zeros(Float64, ntot)
    stack = Int[r]
    while !isempty(stack)
        u = pop!(stack)
        du = dists[u]
        for (v, bl) in children_map[u]
            dists[v] = du + bl
            push!(stack, v)
        end
    end
    return dists
end

"""Return the backward height of the root node (`node_heights(tree)[root_node(tree)]`)."""
root_height(tree::AbstractPhyloTree) = node_heights(tree)[root_node(tree)]

# ------------------------------------------------------------------------------
# 3. Shared Newick I/O Verbs (Zero-Collision Multi-Package Dispatch)
# ------------------------------------------------------------------------------

struct _NewickReaderEntry
    T::Type
    priority::Int
    kwarg_hint::Union{Nothing, Symbol}
end

const _NEWICK_READERS = _NewickReaderEntry[]
const _NEWICK_LOCK = ReentrantLock()

"""
    register_newick_reader!(::Type{T}; priority::Int = 0, kwarg_hint::Union{Nothing, Symbol} = nothing)

Register a concrete tree type `T` as a default target for 1-argument
`read_newick(str; kwargs...)`. Higher `priority` wins when multiple packages
are loaded; if `kwarg_hint` is present in `kwargs`, that reader is chosen directly.
Explicit typed calls `read_newick(T, str; kwargs...)` always dispatch directly.
"""
function register_newick_reader!(
    ::Type{T};
    priority::Int = 0,
    kwarg_hint::Union{Nothing, Symbol} = nothing
) where {T}
    lock(_NEWICK_LOCK) do
        filter!(e -> e.T !== T, _NEWICK_READERS)
        push!(_NEWICK_READERS, _NewickReaderEntry(T, priority, kwarg_hint))
        sort!(_NEWICK_READERS; by = e -> e.priority, rev = true)
    end
    return T
end

function _select_newick_type(kw_keys)
    lock(_NEWICK_LOCK) do
        isempty(_NEWICK_READERS) &&
            error("No Newick reader registered; load PhyloInference.jl or Phylodynamics.jl, or pass an explicit tree type to `read_newick(T, str)`.")
        for entry in _NEWICK_READERS
            if entry.kwarg_hint !== nothing && entry.kwarg_hint in kw_keys
                return entry.T
            end
        end
        return _NEWICK_READERS[1].T
    end
end

"""
    read_newick(::Type{T}, str::AbstractString; kwargs...) -> T
    read_newick(str::AbstractString; kwargs...)

Parse a Newick (or extended Newick) string into a phylogenetic tree.
Pass an explicit target type (`TimeTree`, `UnrootedTree`, `PhyloTree`, `DatedTree`,
`MGPTree`) for unambiguous cross-package dispatch.
"""
function read_newick(str::AbstractString; kwargs...)
    T = _select_newick_type(keys(kwargs))
    return read_newick(T, str; kwargs...)
end

"""
    write_newick(tree::AbstractPhyloTree; kwargs...) -> String

Serialize a phylogenetic tree to a Newick string.
"""
function write_newick end

# ------------------------------------------------------------------------------
# 4. Tree Collection / Posterior Trait
# ------------------------------------------------------------------------------

"""
    trees(x)

Return an indexable or iterable collection of `AbstractPhyloTree` objects
contained in `x` (e.g., a `PhyloPosterior`, `Vector{<:AbstractTimeTree}`,
`TreeDatingResult`, or a single `AbstractPhyloTree`).
"""
trees(t::AbstractPhyloTree) = (t,)
trees(v::AbstractVector{<:AbstractPhyloTree}) = v

# ------------------------------------------------------------------------------
# 5. Demographic Trajectory Interface
# ------------------------------------------------------------------------------

"""Return the `Vector{String}` of deme names in a demographic trajectory."""
function demes end

"""Return the number of demes in a demographic trajectory."""
ndemes(traj::AbstractDemographicTrajectory) = length(demes(traj))

"""Return backward heights (ascending from `0.0` at present) of a demographic trajectory."""
function trajectory_heights end

"""Return forward times (in calendar/simulation time) of a demographic trajectory."""
function trajectory_times end

"""Return the vector of `m × m` birth/transmission rate matrices `F` along the trajectory."""
function birth_matrices end

"""Return the vector of `m × m` migration rate matrices `G` along the trajectory."""
function migration_matrices end

"""Return the vector of length-`m` deme population size vectors `Y` along the trajectory."""
function population_vectors end

# ------------------------------------------------------------------------------
# 6. Tree Prior Interface
# ------------------------------------------------------------------------------

"""Evaluate the log prior density `log p(tree | θ)` of a phylogenetic tree."""
function tree_logpdf end

"""
    tree_logpdf_and_height_gradient!(grad_h, prior::AbstractTreePrior, tree::AbstractTimeTree) -> Float64

Evaluate `log p(tree | θ)` and accumulate `∂ log p / ∂ h_u` into `grad_h`.
"""
function tree_logpdf_and_height_gradient! end

"""Return `true` if `prior` supports `ForwardDiff.Dual` differentiation w.r.t. its parameters."""
supports_ad_params(::AbstractTreePrior) = false

end # module PhyloInterfaces
