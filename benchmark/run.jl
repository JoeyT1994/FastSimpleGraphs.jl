# Timings of the operations that tensor network codes lean on. No dependencies:
#
#     julia --project=. benchmark/run.jl
#
# prints the smallest of many timings, in microseconds, and the allocated kilobytes.
using FastSimpleGraphs
using Printf
using Random

function elapsed(f, repeats)
    start = time_ns()
    for _ in 1:repeats
        f()
    end
    return (time_ns() - start) / repeats
end

function measure(f; budget = 0.5)
    f()
    bytes = @allocated f()
    # repeat quick calls within one sample, so that the clock resolves them
    repeats = 1
    while repeats * elapsed(f, repeats) < 1.0e5
        repeats *= 2
    end
    best, start = Inf, time()
    while time() - start < budget
        best = min(best, elapsed(f, repeats))
    end
    return best / 1000, bytes / 1024
end

function random_graph(n, m)
    rng = MersenneTwister(1)
    g = Graph(n)
    while nedges(g) < m
        u, v = rand(rng, 1:n), rand(rng, 1:n)
        u == v || add_edge!(g, u, v)
    end
    return g
end

function count_edges(g, es)
    return count(e -> has_edge(g, src(e), dst(e)), es)
end
function sum_neighbors(g, vs)
    total = 0
    for v in vs, w in neighbors(g, v)
        total += w[1]
    end
    return total
end

function benchmarks()
    g = grid((40, 40))
    es, vs = collect(edges(g)), collect(vertices(g))
    tree = spanning_tree(g)
    named = rename_vertices(string, g)
    named_vs = collect(vertices(named))
    small = grid((10, 10))
    small_edges = collect(edges(small))
    cube = grid((6, 6, 6))
    heavy = heavy_hexagonal_lattice(7, 7)
    triangular = triangular_lattice(20, 40)
    messy = random_graph(200, 900)
    corners = [(1, 1), (1, 40), (40, 20)]
    scattered = [(i, j) for i in 2:6:40 for j in 2:6:40]
    block = [(i, j) for i in 11:30 for j in 11:30]
    columns = Dict(j => [(i, j) for i in 1:40] for j in 1:40)
    return [
        "grid 40×40, build" => () -> grid((40, 40)),
        "grid 40×40, build from edges" => () -> Graph(vs, es),
        "grid 40×40, build edge by edge" => () -> (h = Graph{Tuple{Int, Int}}(); foreach(e -> add_edge!(h, e), es); h),
        "copy" => () -> copy(g),
        "== on a copy" => (h = copy(g); () -> g == h),
        "has_edge, every edge" => () -> count_edges(g, es),
        "neighbors, every vertex" => () -> sum_neighbors(g, vs),
        "has_vertex, string names" => () -> count(v -> has_vertex(named, v), named_vs),
        "subgraph, 400 vertices" => () -> subgraph(g, block),
        "boundary_edges, 400 vertices" => () -> boundary_edges(g, block),
        "connected_components" => () -> connected_components(g),
        "shortest_path, corners" => () -> shortest_path(g, (1, 1), (40, 40)),
        "eccentricity" => () -> eccentricity(g, (1, 1)),
        "center, 40×40 tree" => () -> center(tree),
        "center, 40×40 grid" => () -> center(g),
        "spanning_tree" => () -> spanning_tree(g),
        "edge_sweep, 10×10" => () -> edge_sweep(small),
        "edge_sweep, 40×40" => () -> edge_sweep(g),
        "postorder_edges" => () -> postorder_edges(tree, (1, 1)),
        "steiner_tree, 2 terminals" => () -> steiner_tree(g, corners[1:2]),
        "steiner_tree, 3 terminals" => () -> steiner_tree(g, corners),
        "steiner_tree, 49 terminals" => () -> steiner_tree(g, scattered),
        "edge_coloring, 40×40" => () -> edge_coloring(g),
        "edge_coloring, triangular" => () -> edge_coloring(triangular),
        "edge_coloring, random" => () -> edge_coloring(messy),
        "restrict_edge_coloring" => (layers = edge_coloring(small); () -> restrict_edge_coloring(small, layers, small_edges)),
        "cycles, 10×10, length 8" => () -> cycles(small, 8),
        "cycles, heavy hex, length 12" => () -> cycles(heavy, 12),
        "generalized_loops, 10×10, 8 edges" => () -> generalized_loops(small, 8),
        "generalized_loops, 6×6×6, 6 edges" => () -> generalized_loops(cube, 6),
        "generalized_loops, heavy hex, 12 edges" => () -> generalized_loops(heavy, 12),
        "PartitionedGraph, 40 columns" => () -> PartitionedGraph(g, columns),
        "planar_embedding, 40×40" => () -> planar_embedding(g),
        "heavy_hexagonal_lattice, 7×7" => () -> heavy_hexagonal_lattice(7, 7),
        "triangular_lattice, periodic" => () -> triangular_lattice(20, 40; periodic = true),
    ]
end

function main()
    @printf("%-42s %12s %12s\n", "", "μs", "kB")
    for (name, f) in benchmarks()
        time, kilobytes = measure(f)
        @printf("%-42s %12.2f %12.1f\n", name, time, kilobytes)
    end
    return nothing
end
main()
