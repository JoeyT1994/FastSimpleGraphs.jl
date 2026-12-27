# FastSimpleGraphs.jl

[![Line coverage](https://raw.githubusercontent.com/JoeyT1994/FastSimpleGraphs.jl/coverage/coverage.svg)](https://github.com/JoeyT1994/FastSimpleGraphs.jl/actions/workflows/Coverage.yml)

FastSimpleGraphs.jl provides algorithms for simple, undirected graphs with arbitrary
vertex labels. It has no package dependencies.

FastSimpleGraphs.jl and [SimpleGraphs.jl](https://github.com/scheinerman/SimpleGraphs.jl)
are independent packages. Here, *simple* means that the graph has no self-loops or
parallel edges.

```julia
using Pkg
Pkg.add("FastSimpleGraphs")
```

## Usage

```julia
using FastSimpleGraphs

g = grid((4, 4))                            # vertices are (i, j) tuples
add_edge!(g, (1, 1) => (2, 2))
neighbors(g, (1, 1))                        # [(2, 1), (1, 2), (2, 2)]
shortest_path(g, (1, 1), (4, 4))            # a vector of edges
edge_coloring(g)                            # layers of disjoint edges

h = Graph(["a", "b", "c"], ["a" => "b", "b" => "c"])
center(h)                                   # ["b"]
```

## Timings

Against Graphs.jl 1.15, NamedGraphs.jl 0.14 and SimpleGraphs.jl 0.8 on a 40×40 grid, in
microseconds (Julia 1.12, one Apple laptop), with FastSimpleGraphs.jl's speedup in brackets. All but
Graphs.jl are addressing their vertices by `(i, j)` name here. Graphs.jl uses integers.

| | Graphs.jl | NamedGraphs.jl | SimpleGraphs.jl | FastSimpleGraphs.jl |
|---|---|---|---|---|
| Shortest path, corner to corner | 74 (20×) | 69 (19×) | 222 (60×) | 3.7 |
| Eccentricity of a vertex | 73 (21×) | 87 (25×) | 252 (73×) | 3.5 |
| Steiner tree, 3 terminals | 274 (20×) | 279 (20×) | – | 14 |
| Centre of a spanning tree | 179,000 (27,400×) | 214,000 (32,700×) | 399,000 (61,000×) | 6.5 |
| Induced subgraph, 400 vertices | 29 (3.2×) | 59 (6.4×) | 82 (8.8×) | 9.2 |
| Connected components | 12 (2.3×) | 12 (2.4×) | 148 (28×) | 5.3 |
| Build the grid | 52 (12×) | 73 (17×) | 3,620 (826×) | 4.4 |
| Copy | 11 (8.3×) | 134 (104×) | 114 (88×) | 1.3 |
| `has_edge` on every edge | 6.1 (0.9×) | 41 (6.0×) | 16 (2.4×) | 6.8 |
| `neighbors` of every vertex | 2.0 (0.5×) | 27 (6.9×) | 57 (15×) | 3.9 |

[benchmark/compare.jl](benchmark/compare.jl) makes this table.
[benchmark/run.jl](benchmark/run.jl) times these and the other operations that tensor network
codes lean on, for this package alone. SimpleGraphs.jl is timed with its cache of earlier results switched off.

The algorithms are faster because they are written for unweighted, undirected graphs only, and
because the neighbours of all the vertices lie in one vector, so that a search runs through memory
in order and a copy is a few block copies. Looking a vertex up by name costs an array read when the
names are integers or tuples of up to four integers that lie close together, as on a lattice, and a
hash of the name otherwise. Graphs.jl skips even that, so it wins when a loop does nothing but look
up integer vertices.

## What is in it

- **Graphs**: `Graph`, `Edge`, `vertices`, `edges`, `neighbors`, `degree`, `has_edge`,
  `add_edge!`, `remove_vertex!`, `subgraph`, `rename_vertices`, …
- **Traversal**: `shortest_path`, `connected_components`, `is_tree`, `center`, `diameter`,
  `postorder_edges`, `steiner_tree`, `spanning_tree`, `forest_cover`, `edge_sweep`
- **Loops**: `cycles`, `generalized_loops`
- **Edge colouring**: `edge_coloring`
- **Lattices**: `grid`, `chain`, `ring`, `comb_tree`, `hexagonal_lattice`, `triangular_lattice`,
  `heavy_hexagonal_lattice`, `lieb_lattice`, `kagome_lattice`, `penrose_tiling`
- **Partitions**: `PartitionedGraph`, `quotient`, `partitions`, `partition_edges`
- **Planar embeddings**: `planar_embedding`, `faces`, `vertex_polygon`

Graphs are undirected, unweighted and without self-loops.

A lookup by name costs a hash, or an array read on a lattice. Every algorithm in the package avoids it by working on vertex
positions internally, and your own hot loops can do the same with `vertex_index(g, v)` and
`neighbor_indices(g, i)`.

A modification that throws, for instance on a self-loop, leaves the graph as it was, and its
arguments may be read off the graph itself: `remove_edges!(g, edges(g))` is fine.

A type that wraps a `Graph` gets all of the queries by subtyping `AbstractGraph` and defining
`FastSimpleGraphs.graph(x)`.

Written mostly by Claude, with a bit of human guidance.
