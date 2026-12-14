# PhyloInterfaces.jl

Lightweight, zero-dependency shared interface package for the [`evorecipes`](https://github.com/evorecipes) phylogenetic and phylodynamic Julia ecosystem — bridging [`PhyloInference.jl`](https://github.com/evorecipes/PhyloInference.jl) and [`Phylodynamics.jl`](https://github.com/evorecipes/Phylodynamics.jl) with zero export collisions and zero heavy dependencies.

## Installation

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/evorecipes/EvorecipesRegistry.git")
Pkg.add("PhyloInterfaces")
```

## Shared Contracts

- **Abstract type hierarchy**: `AbstractPhyloTree`, `AbstractUnrootedTree`, `AbstractRootedTree`, `AbstractTimeTree`, `AbstractDemographicTrajectory`, `AbstractTreePrior`, `AbstractStructuredCoalescentPrior`.
- **APE-indexed tree accessors**: `ntips`, `ninternal`, `ntotal_nodes`, `root_node`, `is_tip`, `is_root`, `tip_labels`, `edge_matrix`, `branch_lengths`, `tree_length`, `tip_dates`, `tip_states`.
- **Unambiguous time/height conventions**:
  - `node_heights(tree)` — backward time from the most recent tip (`0.0` at latest tip, `root_height(tree)` at root).
  - `root_distances(tree)` — forward branch-length distance from the root (`0.0` at root).
  - `node_times(tree)` — forward calendar or simulation time.
- **Typed Newick I/O**: `read_newick(TimeTree, str)`, `read_newick(PhyloTree, str)`, `read_newick(UnrootedTree, str)`, `write_newick(tree)`.
- **Tree collections & trajectories**: `trees(x)`, `demes`, `ndemes`, `trajectory_heights`, `trajectory_times`, `birth_matrices`, `migration_matrices`, `population_vectors`, `tree_logpdf`, `tree_logpdf_and_height_gradient!`, `supports_ad_params`.
