# The table of the README: the same operations in Graphs.jl, NamedGraphs.jl, SimpleGraphs.jl and
# this package, on a 40×40 grid, in microseconds.
#
#     julia --project=benchmark -e 'using Pkg; Pkg.develop(path = "."); Pkg.instantiate()'
#     julia --project=benchmark benchmark/compare.jl
import FastSimpleGraphs as F
import Graphs as G
import NamedGraphs as N
import SimpleGraphs as S
using Printf

include("measure.jl")

# Vertices are named (i, j), except in Graphs.jl, where they are integers.
code((i, j)) = i + 40 * (j - 1)

function sum_neighbors(neighbors, g, vs)
    total = 0
    for v in vs, w in neighbors(g, v)
        total += first(w)
    end
    return total
end
function count_edges(has_edge, g, pairs)
    total = 0
    for (u, v) in pairs
        total += has_edge(g, u, v)
    end
    return total
end

# Graphs.jl and NamedGraphs.jl have no unweighted form of these, so they are written here on the
# breadth-first searches that the packages do have. Their own `a_star`, `eccentricity` and `center`
# allow for weights, which costs them far more: see `weighted`.
function walk(parents, s, t)
    path = [s]
    while s != t
        s = parents[s]
        push!(path, s)
    end
    return path
end
bfs_path(g, s, t) = walk(G.bfs_parents(g, t), s, t)
bfs_eccentricity(g, v) = maximum(G.gdistances(g, v))
bfs_eccentricity(h::N.NamedGraph, v) = bfs_eccentricity(N.encoded_graph(h), N.encoded_vertex(h, v))

# The middle of a longest path in a tree, found by two searches as `F.center` does.
middle(path) = path[((length(path) + 1) ÷ 2):(length(path) ÷ 2 + 1)]
function tree_center(g, s)
    u = argmax(G.gdistances(g, s))
    return middle(bfs_path(g, argmax(G.gdistances(g, u)), u))
end
tree_center(h::N.NamedGraph, s) = map(i -> N.decoded_vertex(h, i), tree_center(N.encoded_graph(h), N.encoded_vertex(h, s)))
function tree_center(g::S.UndirectedGraph, s)
    u = argmax(S.dist(g, s))
    return middle(S.find_path(g, u, argmax(S.dist(g, u))))
end

function rows()
    n = 40
    f, g, s = F.grid((n, n)), G.grid([n, n]), S.Grid(n, n)
    ft = F.spanning_tree(f)
    names, integers = collect(F.vertices(f)), collect(1:(n * n))
    h = N.NamedGraph(g, names)
    links = [(F.src(e), F.dst(e)) for e in F.edges(ft)]
    gt = G.SimpleGraph(n * n)
    foreach(((u, v),) -> G.add_edge!(gt, code(u), code(v)), links)
    ht = N.NamedGraph(gt, names)
    st = S.UndirectedGraph{Tuple{Int, Int}}()
    foreach(((u, v),) -> S.add!(st, u, v), links)
    foreach(x -> (S.cache_clear(x); S.cache_off(x)), (s, st))
    pairs = [(F.src(e), F.dst(e)) for e in F.edges(f)]
    integer_pairs = [(code(u), code(v)) for (u, v) in pairs]
    a, b, c = (1, 1), (n, n), (1, n)
    block = [(i, j) for i in 11:30 for j in 11:30]
    integer_block = code.(block)

    # the searches above have to give the right answers
    @assert length(bfs_path(g, code(a), code(b))) == length(bfs_path(h, a, b)) == length(F.shortest_path(f, a, b)) + 1
    @assert bfs_eccentricity(g, 1) == bfs_eccentricity(h, a) == F.eccentricity(f, a)
    middles = Set(F.center(ft))
    @assert Set(tree_center(gt, 1)) == Set(code.(middles)) && Set(tree_center(ht, a)) == Set(tree_center(st, a)) == middles

    table = [
        "Shortest path, corner to corner" => (() -> bfs_path(g, code(a), code(b)), () -> bfs_path(h, a, b), () -> S.find_path(s, a, b), () -> F.shortest_path(f, a, b)),
        "Eccentricity of a vertex" => (() -> bfs_eccentricity(g, 1), () -> bfs_eccentricity(h, a), () -> S.eccentricity(s, a), () -> F.eccentricity(f, a)),
        "Steiner tree, 3 terminals" => (() -> G.steiner_tree(g, code.([a, b, c])), () -> G.steiner_tree(h, [a, b, c]), nothing, () -> F.steiner_tree(f, [a, b, c])),
        "Centre of a spanning tree" => (() -> tree_center(gt, 1), () -> tree_center(ht, a), () -> tree_center(st, a), () -> F.center(ft)),
        "Induced subgraph, 400 vertices" => (() -> G.induced_subgraph(g, integer_block), () -> G.induced_subgraph(h, block), () -> S.induce(s, Set(block)), () -> F.subgraph(f, block)),
        "Connected components" => (() -> G.connected_components(g), () -> G.connected_components(h), () -> S.components(s), () -> F.connected_components(f)),
        "Build the grid" => (() -> G.grid([n, n]), () -> N.NamedGraph(G.grid([n, n]), names), () -> S.Grid(n, n), () -> F.grid((n, n))),
        "Copy" => (() -> copy(g), () -> copy(h), () -> deepcopy(s), () -> copy(f)),
        "`has_edge` on every edge" => (() -> count_edges(G.has_edge, g, integer_pairs), () -> count_edges(G.has_edge, h, pairs), () -> count_edges(S.has, s, pairs), () -> count_edges(F.has_edge, f, pairs)),
        "`neighbors` of every vertex" => (() -> sum_neighbors(G.neighbors, g, integers), () -> sum_neighbors(G.neighbors, h, names), () -> sum_neighbors(S.neighbors, s, names), () -> sum_neighbors(F.neighbors, f, names)),
    ]
    # the functions of Graphs.jl that do the first two and the fourth, but allow for weights
    weighted = [
        "a_star" => () -> G.a_star(g, code(a), code(b)),
        "eccentricity" => () -> G.eccentricity(g, 1),
        "center" => () -> G.center(gt),
    ]
    return table, weighted
end

digits(t) = t < 10 ? @sprintf("%.1f", t) : replace(string(round(Int, round(t; sigdigits = 3))), r"(?<=\d)(?=(\d{3})+$)" => ",")
ratio(r) = r < 10 ? @sprintf("%.1f×", r) : digits(r) * "×"
function main()
    println("Julia ", VERSION, ", ", Sys.cpu_info()[1].model)
    foreach(m -> println(m, " ", pkgversion(m)), (G, N, S))
    table, weighted = rows()
    println("\n| | Graphs.jl | NamedGraphs.jl | SimpleGraphs.jl | FastSimpleGraphs.jl |\n|---|---|---|---|---|")
    for (name, fs) in table
        times = [isnothing(f) ? nothing : first(measure(f)) for f in fs]
        ours = last(times)
        cells = [isnothing(t) ? "–" : "$(digits(t)) ($(ratio(t / ours)))" for t in times[1:3]]
        println("| ", join([name; cells; digits(ours)], " | "), " |")
    end
    println("\nGraphs.jl, allowing for weights:")
    foreach(((name, f),) -> println("  ", name, " ", digits(first(measure(f)))), weighted)
    return nothing
end
main()
