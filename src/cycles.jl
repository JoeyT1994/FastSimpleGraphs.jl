# Enumeration of the connected sets of at most so many edges in which no vertex has degree one.
#
# A set that holds one edge at a vertex of degree two must hold the other, so the graph is first
# reduced to its strands: the paths whose inner vertices all have degree two. The search then grows
# connected sets of strands on the vertices where strands meet. At a leaf of the current set some
# further strand has to be added, so it branches on which one, and only a set with no leaves is a
# result and is extended at any of its vertices. Each branch rules out the strands tried by the
# branches before it, so that no set is produced twice.

struct Strand
    src::Int
    dst::Int                    # equal to `src` for a loop hanging off a single vertex
    edges::Vector{Int}
end

mutable struct LeaflessSearch
    const strands::Vector{Strand}
    const at_vertex::Vector{Vector{Int}}    # the strands at each vertex, loops once
    const free::Vector{Bool}                # strands neither in the current set nor ruled out
    const degree::Vector{Int}               # of each vertex, within the current set
    const touched::Vector{Int}              # the vertices of the current set, in order of arrival
    const current::Vector{Int}
    const ruled_out::Vector{Int}            # a stack, undone as the branches return
    const distance::Vector{Int}             # work space of `_closing_cost`, -1 between calls
    const queue::Vector{Int}
    const shortest::Int                     # length of the shortest strand
    const girth::Int                        # a lower bound on the length of any loop
    const results::Vector{Vector{Int}}
end

_other_end(s::Strand, v) = s.src == v ? s.dst : s.src

# A lower bound, no more than `limit`, on the number of edges in any addition to the current set
# that starts at its leaf `v` and does not end in a new leaf. It either runs into another vertex of
# the set or closes a loop of its own.
function _closing_cost(search::LeaflessSearch, v::Int, limit::Int)
    limit = min(limit, search.girth)
    distance, queue = search.distance, search.queue
    empty!(queue)
    push!(queue, v)
    distance[v] = 0
    best = limit
    head = 1
    # strands differ in length, so distances are corrected until they settle
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        for i in search.at_vertex[u]
            search.free[i] || continue
            strand = search.strands[i]
            w = _other_end(strand, u)
            d = distance[u] + length(strand.edges)
            (d >= best || w == v) && continue
            if search.degree[w] > 0
                best = d
            elseif distance[w] < 0 || d < distance[w]
                distance[w] = d
                push!(queue, w)
            end
        end
    end
    @inbounds for u in queue
        distance[u] = -1
    end
    return best
end

function _include!(search::LeaflessSearch, i::Int)
    strand = search.strands[i]
    search.free[i] = false
    push!(search.current, i)
    for v in (strand.src, strand.dst)
        search.degree[v] == 0 && push!(search.touched, v)
        search.degree[v] += 1
    end
    return search
end
function _exclude!(search::LeaflessSearch)
    i = pop!(search.current)
    strand = search.strands[i]
    for v in (strand.dst, strand.src)
        search.degree[v] -= 1
        search.degree[v] == 0 && pop!(search.touched)
    end
    push!(search.ruled_out, i)
    return search
end

# Try each free strand at `v` in turn, with `budget` edges left to spend.
function _branch!(search::LeaflessSearch, v::Int, budget::Int)
    for i in search.at_vertex[v]
        len = length(search.strands[i].edges)
        (search.free[i] && len <= budget) || continue
        _include!(search, i)
        _extend!(search, budget - len)
        _exclude!(search)
    end
    return search
end

function _extend!(search::LeaflessSearch, budget::Int)
    # the leaf with the fewest ways on
    leaf, fewest = 0, typemax(Int)
    total = 0
    @inbounds for v in search.touched
        search.degree[v] == 1 || continue
        ways = count(i -> search.free[i], search.at_vertex[v])
        ways == 0 && return search
        ways < fewest && ((leaf, fewest) = (v, ways))
        total += 1
    end
    first_ruled_out = length(search.ruled_out) + 1
    if leaf == 0
        edges = Int[]
        for i in search.current
            append!(edges, search.strands[i].edges)
        end
        push!(search.results, edges)
        if budget >= search.shortest
            # `touched` grows and shrinks again within each branch
            for k in 1:length(search.touched)
                _branch!(search, search.touched[k], budget)
            end
        end
    else
        # Each leaf needs an addition no shorter than its closing cost, and one that serves several
        # leaves is at least half as long as a walk that visits them all, so half their costs.
        total * search.shortest <= 2 * budget || return search
        cost = 0
        @inbounds for k in eachindex(search.touched)
            v = search.touched[k]
            search.degree[v] == 1 || continue
            c = _closing_cost(search, v, budget + 1)
            c <= budget || return search
            cost += c
        end
        cost <= 2 * budget || return search
        _branch!(search, leaf, budget)
    end
    while length(search.ruled_out) >= first_ruled_out
        search.free[pop!(search.ruled_out)] = true
    end
    return search
end

# The strands of the graph with the given edges, once everything that hangs off its loops by a
# single edge is stripped away. A component that is a single ring has no vertex for its strand to
# end at, so any will do.
function _strands(esrc, edst, n)
    nedges = length(esrc)
    at_vertex = [Int[] for _ in 1:n]
    for i in 1:nedges
        push!(at_vertex[esrc[i]], i)
        push!(at_vertex[edst[i]], i)
    end
    alive = fill(true, nedges)
    degree = map(length, at_vertex)
    stack = findall(==(1), degree)
    while !isempty(stack)
        v = pop!(stack)
        degree[v] == 1 || continue
        i = at_vertex[v][findfirst(k -> alive[k], at_vertex[v])]
        w = esrc[i] == v ? edst[i] : esrc[i]
        alive[i] = false
        degree[v] -= 1
        degree[w] -= 1
        degree[w] == 1 && push!(stack, w)
    end

    strands = Strand[]
    function follow!(start, i)
        path = Int[]
        v = start
        while true
            alive[i] = false
            push!(path, i)
            v = esrc[i] == v ? edst[i] : esrc[i]
            (degree[v] != 2 || v == start) && break
            i = at_vertex[v][findfirst(k -> alive[k], at_vertex[v])]
        end
        push!(strands, Strand(start, v, path))
        return nothing
    end
    for junctions in (true, false), v in 1:n
        (junctions ? degree[v] > 2 : degree[v] == 2) || continue
        for i in at_vertex[v]
            alive[i] && follow!(v, i)
        end
    end
    return strands
end

# The length of the shortest loop, or `limit` if there is none shorter.
function _girth(adj, limit)
    dist, parent, queue = fill(-1, length(adj)), zeros(Int, length(adj)), Int[]
    best = limit
    for s in eachindex(adj)
        empty!(queue)
        push!(queue, s)
        dist[s], parent[s] = 0, 0
        head = 1
        @inbounds while head <= length(queue)
            u = queue[head]
            head += 1
            2 * dist[u] + 1 < best || break
            for w in adj[u]
                if dist[w] < 0
                    dist[w], parent[w] = dist[u] + 1, u
                    push!(queue, w)
                elseif w != parent[u]
                    best = min(best, dist[u] + dist[w] + 1)
                end
            end
        end
        _reset!(dist, queue)
    end
    return best
end

"""
    generalized_loops(g, max_edges)

Every connected subgraph of `g` with at most `max_edges` edges and no vertex of degree one: the
loops of `g` and the ways of joining them up.
"""
function generalized_loops(g::Graph{V}, max_edges::Integer) where {V}
    max_edges = Int(min(max_edges, g.nedges))
    max_edges < 3 && return Graph{V}[]
    esrc, edst = _edge_codes(g)
    n = nvertices(g)
    strands = filter!(s -> length(s.edges) <= max_edges, _strands(esrc, edst, n))
    isempty(strands) && return Graph{V}[]
    girth = _girth(g.adj, max_edges + 1)
    girth > max_edges && return Graph{V}[]
    at_vertex = [Int[] for _ in 1:n]
    for (i, s) in enumerate(strands)
        push!(at_vertex[s.src], i)
        s.src == s.dst || push!(at_vertex[s.dst], i)
    end
    search = LeaflessSearch(
        strands, at_vertex, fill(true, length(strands)), zeros(Int, n), Int[], Int[], Int[],
        fill(-1, n), Int[], minimum(s -> length(s.edges), strands), girth, Vector{Int}[]
    )
    for (i, s) in enumerate(strands)
        _include!(search, i)
        _extend!(search, max_edges - length(s.edges))
        _exclude!(search)
        empty!(search.ruled_out)            # strand i stays ruled out
    end
    position = zeros(Int, n)
    return [_edge_set_graph(g.names, esrc, edst, sort!(set), position) for set in search.results]
end

# The graph made of the edges in `set`. `position` is a zeroed work vector.
function _edge_set_graph(names::Vector{V}, esrc, edst, set, position) where {V}
    ends = Vector{Int}(undef, 2 * length(set))
    kept = sizehint!(V[], length(set) + 1)
    @inbounds for (k, i) in enumerate(set), (l, v) in ((2k - 1, esrc[i]), (2k, edst[i]))
        if position[v] == 0
            push!(kept, names[v])
            position[v] = length(kept)
        end
        ends[l] = position[v]
    end
    @inbounds for i in set
        position[esrc[i]] = position[edst[i]] = 0
    end
    adj, nedges = _pack(ends, length(kept))
    return _graph(kept, adj, nedges)
end

# Extend the path by each neighbour of its last vertex from which it can still get back to its
# start, at distance `dist`, in time.
function _extend_cycles!(cycles, names, adj, dist, path, onpath, max_length)
    s, u = first(path), last(path)
    @inbounds for w in adj[u]
        if w == s
            # each cycle is found in both directions, keep the one that leaves s for the smaller neighbour
            (length(path) >= 3 && path[2] < u) && push!(cycles, names[path])
        elseif !onpath[w] && dist[w] >= 0 && length(path) + dist[w] <= max_length
            push!(path, w)
            onpath[w] = true
            _extend_cycles!(cycles, names, adj, dist, path, onpath, max_length)
            pop!(path)
            onpath[w] = false
        end
    end
    return cycles
end

"""
    cycles(g, max_length)

The simple cycles of `g` with at most `max_length` vertices, each once, as vectors of vertices.
"""
function cycles(g::Graph{V}, max_length::Integer) where {V}
    cycles = Vector{V}[]
    n = nvertices(g)
    max_length = Int(min(max_length, n))
    max_length < 3 && return cycles
    adj = g.adj
    onpath = fill(false, n)
    dist, queue, path = fill(-1, n), Int[], Int[]
    for s in 1:n
        # Distances from s through later vertices only, as each cycle is found from its first. No
        # vertex of a cycle is further than half way round.
        push!(queue, s)
        dist[s] = 0
        head = 1
        @inbounds while head <= length(queue)
            u = queue[head]
            head += 1
            2 * (dist[u] + 1) <= max_length || break
            for w in adj[u]
                (w > s && dist[w] < 0) || continue
                dist[w] = dist[u] + 1
                push!(queue, w)
            end
        end
        push!(path, s)
        onpath[s] = true
        _extend_cycles!(cycles, g.names, adj, dist, path, onpath, max_length)
        pop!(path)
        onpath[s] = false
        _reset!(dist, queue)
        empty!(queue)
    end
    return cycles
end

"""
    cycle_edges(cycle)

The closed walk of edges around a cycle given as a vector of vertices.
"""
function cycle_edges(cycle::AbstractVector)
    n = length(cycle)
    return [Edge(cycle[i], cycle[mod1(i + 1, n)]) for i in 1:n]
end
