# Remove the elements of the sorted vector `b` from the sorted vector `a`.
function _setdiff_sorted!(a::Vector{Int}, b::Vector{Int})
    k, m = 0, 1
    @inbounds for x in a
        while m <= length(b) && b[m] < x
            m += 1
        end
        (m <= length(b) && b[m] == x) && continue
        a[k += 1] = x
    end
    return resize!(a, k)
end

# A breadth-first spanning forest, as its own sorted adjacency lists, and its number of edges.
function _spanning_forest!(visited::Vector{Bool}, queue::Vector{Int}, adj::Vector{Vector{Int}})
    n = length(adj)
    forest = [Int[] for _ in 1:n]
    fill!(visited, false)
    nedges = 0
    @inbounds for s in 1:n
        (visited[s] || isempty(adj[s])) && continue
        visited[s] = true
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for w in adj[u]
                if !visited[w]
                    visited[w] = true
                    push!(forest[u], w)
                    push!(forest[w], u)
                    push!(queue, w)
                    nedges += 1
                end
            end
        end
    end
    foreach(sort!, forest)
    return forest, nedges
end

# Split the edges into forests, greedily: each one spans what is left after the ones before it.
function _forest_cover(adj::Vector{Vector{Int}})
    remaining = map(copy, adj)
    nremaining = sum(length, adj; init = 0) >> 1
    visited, queue = Vector{Bool}(undef, length(adj)), Int[]
    forests = Vector{Vector{Int}}[]
    while nremaining > 0
        forest, nedges = _spanning_forest!(visited, queue, remaining)
        foreach(_setdiff_sorted!, remaining, forest)
        nremaining -= nedges
        push!(forests, forest)
    end
    return forests
end

_with_adjacency(g::Graph{V}, adj, nedges) where {V} = Graph{V}(copy(g.names), copy(g.codes), adj, nedges, copy(g.dense))

"""
    spanning_forest(g)

A breadth-first spanning tree of every connected component of `g`, on all of its vertices.
"""
function spanning_forest(g::Graph)
    forest, nedges = _spanning_forest!(Vector{Bool}(undef, nvertices(g)), Int[], g.adj)
    return _with_adjacency(g, forest, nedges)
end

"""
    spanning_tree(g)

A breadth-first spanning tree of the connected graph `g`.
"""
function spanning_tree(g::Graph)
    is_connected(g) || throw(ArgumentError("the graph is not connected, use `spanning_forest`"))
    return spanning_forest(g)
end

"""
    forest_cover(g)

Forests on the vertices of `g` whose edges partition the edges of `g`. They are collected
greedily, so their number is an upper bound on the arboricity.
"""
function forest_cover(g::Graph)
    return [_with_adjacency(g, forest, sum(length, forest; init = 0) >> 1) for forest in _forest_cover(g.adj)]
end

"""
    default_root(g)

A vertex of largest eccentricity.
"""
function default_root(g::Graph)
    nvertices(g) == 0 && throw(ArgumentError("the graph has no vertices"))
    is_tree(g) && return g.names[_farthest!(fill(-1, nvertices(g)), Int[], g.adj, 1)]
    return g.names[argmax(_eccentricities(g.adj))]
end

"""
    edge_sweep(g; root = default_root)

An ordering of the edges of `g` that visits each one in both directions: every tree of every
forest of [`forest_cover`](@ref) is swept inwards to its root, then back out. `root` maps
a tree to the root to use.
"""
function edge_sweep(g::Graph{V}; root = default_root) where {V}
    names = g.names
    n = nvertices(g)
    sequence = Edge{V}[]
    sizehint!(sequence, 2 * g.nedges)
    order, stack, queue = Int[], Int[], Int[]
    parent, ptr, dist, position = zeros(Int, n), zeros(Int, n), fill(-1, n), zeros(Int, n)
    for forest in _forest_cover(g.adj)
        for s in 1:n
            (parent[s] != 0 || isempty(forest[s])) && continue
            if root === default_root
                r = _farthest!(dist, queue, forest, s)
            else
                tree = _induced(names, forest, copy(_bfs!(dist, queue, forest, s)), position)
                _reset!(dist, queue)
                r = vertex_index(g, root(tree))
            end
            empty!(order)
            _postorder!(order, parent, ptr, stack, forest, r)
            inwards = (length(sequence) + 1):(length(sequence) + length(order) - 1)
            for k in 1:(length(order) - 1)
                u = order[k]
                push!(sequence, Edge{V}(names[u], names[parent[u]]))
            end
            for k in reverse(inwards)
                push!(sequence, reverse(sequence[k]))
            end
        end
        fill!(parent, 0)
    end
    return sequence
end

"""
    steiner_tree(g, terminals)

A small tree in `g` connecting the vertices `terminals`: a shortest path for two of them, and at
most twice the smallest possible number of edges for more. The result holds only the vertices of
the tree.
"""
function steiner_tree(g::Graph{V}, terminals) where {V}
    names, adj = g.names, g.adj
    n = nvertices(g)
    ts = _distinct_codes(g, terminals)
    length(ts) <= 1 && return Graph{V}(names[ts])

    # Mehlhorn's form of the 2-approximation of Kou, Markowsky and Berman. One breadth-first
    # search from all the terminals at once gives each vertex its nearest terminal.
    nearest, parent, dist = zeros(Int, n), zeros(Int, n), zeros(Int, n)
    for (k, t) in enumerate(ts)
        nearest[t] = k
    end
    queue = copy(ts)
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        for w in adj[u]
            nearest[w] == 0 || continue
            nearest[w], parent[w], dist[w] = nearest[u], u, dist[u] + 1
            push!(queue, w)
        end
    end

    # An edge between the regions of two terminals closes a path between them. A minimum spanning
    # tree of the terminals under these paths (Kruskal) is one under shortest-path distance.
    links = Tuple{Int, Int, Int}[]
    @inbounds for u in queue, w in adj[u]
        u < w && nearest[u] != nearest[w] && push!(links, (dist[u] + dist[w] + 1, u, w))
    end
    sort!(links)
    group = collect(eachindex(ts))
    function find(k)
        while group[k] != k
            k = group[k] = group[group[k]]
        end
        return k
    end
    # The paths meet only within a region, where they follow its search tree, so they form a tree.
    tree = Tuple{Int, Int}[]
    intree = falses(n)
    intree[ts] .= true
    missing_links = length(ts) - 1
    for (_, u, w) in links
        k, l = find(nearest[u]), find(nearest[w])
        k == l && continue
        group[k] = l
        push!(tree, (u, w))
        for x in (u, w)
            while !intree[x]
                intree[x] = true
                push!(tree, (x, parent[x]))
                x = parent[x]
            end
        end
        missing_links -= 1
        missing_links == 0 && break
    end
    missing_links == 0 || throw(ArgumentError("the terminals are not connected"))
    return add_edges!(Graph{V}(names[findall(intree)]), (Edge{V}(names[u], names[w]) for (u, w) in tree))
end
