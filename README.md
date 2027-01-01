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
microseconds (Julia 1.12, one Intel i9-9900K desktop), with FastSimpleGraphs.jl's speedup in brackets.
All but Graphs.jl are addressing their vertices by `(i, j)` name here. Graphs.jl uses integers.

| | Graphs.jl | NamedGraphs.jl | SimpleGraphs.jl | FastSimpleGraphs.jl |
|---|---|---|---|---|
| Shortest path, corner to corner | 21 (2.9×) | 33 (4.4×) | 493 (67×) | 7.4 |
| Eccentricity of a vertex | 17 (2.4×) | 16 (2.3×) | 550 (76×) | 7.2 |
| Steiner tree, 3 terminals | 734 (25×) | 99 (3.3×) | – | 30 |
| Centre of a spanning tree | 44 (3.0×) | 44 (3.0×) | 1,420 (95×) | 15 |
| Induced subgraph, 400 vertices | 74 (4.2×) | 34 (1.9×) | 244 (14×) | 18 |
| Connected components | 31 (2.9×) | 32 (3.0×) | 466 (44×) | 11 |
| Build the grid | 121 (14×) | 156 (18×) | 7,560 (859×) | 8.8 |
| Copy | 24 (5.7×) | 37 (8.8×) | 281 (67×) | 4.2 |
| `has_edge` on every edge | 14 (0.8×) | 64 (3.6×) | 48 (2.7×) | 18 |
| `neighbors` of every vertex | 3.4 (0.4×) | 18 (2.2×) | 192 (24×) | 8.2 |

[benchmark/compare.jl](benchmark/compare.jl) makes this table.
[benchmark/run.jl](benchmark/run.jl) times these and the other operations that tensor network
codes lean on, for this package alone. SimpleGraphs.jl is timed with its cache of earlier results switched off.

The path, eccentricity and centre rows compare like with like: breadth-first searches that ignore
weights, in every package. For Graphs.jl and NamedGraphs.jl that takes a few lines on top of
`bfs_parents` and `gdistances`, which are in the benchmark, and so does the centre for
SimpleGraphs.jl. The functions that Graphs.jl has for these, `a_star`, `eccentricity` and `center`,
allow for weights and take 216, 219 and 340,000 μs. Its Steiner tree allows for weights too, and is
timed as it is.

Much of what remains should be down to the storage: the neighbours of all the vertices lie in one
vector, so that a search runs through memory in order and a copy is a few block copies. Looking a
vertex up by name costs an array read when the names are integers or tuples of up to four integers
that lie close together, as on a lattice, and a hash of the name otherwise. Graphs.jl skips even
that, so it wins when a loop does nothing but look up integer vertices.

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
