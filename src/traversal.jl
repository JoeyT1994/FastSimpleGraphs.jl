# Breadth-first search from `s`. `dist` must hold -1 for every vertex on entry; the vertices
# reached are left in `queue` in order of distance, so `_reset!` can undo the search cheaply.
function _bfs!(dist::Vector{Int}, queue::Vector{Int}, adj, s::Int)
    resize!(queue, length(adj))
    @inbounds queue[1] = s
    @inbounds dist[s] = 0
    head, tail = 1, 1
    @inbounds while head <= tail
        u = queue[head]
        head += 1
        d = dist[u] + 1
        for w in adj[u]
            dist[w] < 0 || continue
            dist[w] = d
            queue[tail += 1] = w
        end
    end
    return resize!(queue, tail)
end

function _reset!(dist::Vector{Int}, queue::Vector{Int})
    @inbounds for u in queue
        dist[u] = -1
    end
    return dist
end

# A vertex as far from `s` as possible. In a tree it has the largest eccentricity.
function _farthest!(dist, queue, adj, s)
    u = last(_bfs!(dist, queue, adj, s))
    _reset!(dist, queue)
    return u
end

"""
    connected_components(g)

The vertices of each connected component of `g`.
"""
function connected_components(g::Graph{V}) where {V}
    names, adj = g.names, g.adj
    n = length(names)
    label, queue = zeros(Int, n), Vector{Int}(undef, n)
    components = Vector{V}[]
    @inbounds for s in 1:n
        label[s] == 0 || continue
        c = length(components) + 1
        label[s] = c
        queue[1] = s
        head, tail = 1, 1
        while head <= tail
            u = queue[head]
            head += 1
            for w in adj[u]
                label[w] == 0 || continue
                label[w] = c
                queue[tail += 1] = w
            end
        end
        # filled below, in the order of the vertices
        push!(components, sizehint!(V[], tail))
    end
    @inbounds for i in 1:n
        push!(components[label[i]], names[i])
    end
    return components
end

"""
    is_connected(g)

Whether every vertex of `g` can be reached from every other. False for a graph with no vertices.
"""
function is_connected(g::Graph)
    n = nvertices(g)
    (n == 0 || g.nedges < n - 1) && return false
    return length(_bfs!(fill(-1, n), Int[], g.adj, 1)) == n
end

"""
    is_tree(g)

Whether `g` is connected and has no loops.
"""
is_tree(g::Graph) = g.nedges == nvertices(g) - 1 && is_connected(g)

# Eccentricity of every vertex, `typemax(Int)` on a disconnected graph. A search from `s` bounds
# the eccentricity of every other vertex, by `ecc(s) - d` and `d` from below and `ecc(s) + d` from
# above at distance `d`, and those whose bounds meet need no search of their own (Takes and
# Kosters). Searching in turn from the vertices of largest upper and smallest lower bound makes
# this happen soon on most graphs. On a ring it never does.
function _eccentricities(adj)
    n = length(adj)
    ecc = fill(typemax(Int), n)
    n == 0 && return ecc
    dist, queue = fill(-1, n), Int[]
    lower, upper = zeros(Int, n), fill(typemax(Int), n)
    unsettled = collect(1:n)
    s, take_upper = 1, true
    while true
        e = dist[last(_bfs!(dist, queue, adj, s))]
        length(queue) == n || return ecc
        ecc[s] = e
        kept = 0
        highest, lowest = 0, 0
        @inbounds for v in unsettled
            v == s && continue
            d = dist[v]
            lower[v] = max(lower[v], e - d, d)
            upper[v] = min(upper[v], e + d)
            if lower[v] == upper[v]
                ecc[v] = lower[v]
                continue
            end
            unsettled[kept += 1] = v
            (highest == 0 || upper[v] > upper[highest]) && (highest = v)
            (lowest == 0 || lower[v] < lower[lowest]) && (lowest = v)
        end
        kept == 0 && return ecc
        resize!(unsettled, kept)
        fill!(dist, -1)
        s = take_upper ? highest : lowest
        take_upper = !take_upper
    end
    return
end

"""
    eccentricity(g, v)

The largest distance from `v` to any vertex, `typemax(Int)` if some vertex cannot be reached.
"""
function eccentricity(g::Graph, v)
    dist, queue = fill(-1, nvertices(g)), Int[]
    _bfs!(dist, queue, g.adj, vertex_index(g, v))
    return length(queue) == nvertices(g) ? dist[last(queue)] : typemax(Int)
end

"""
    eccentricities(g)

The eccentricity of each vertex, in the order of `vertices(g)`.
"""
eccentricities(g::Graph) = _eccentricities(g.adj)

"""
    radius(g)

The smallest eccentricity of a vertex, `typemax(Int)` on a disconnected graph.
"""
radius(g::Graph) = minimum(_eccentricities(g.adj))

"""
    diameter(g)

The largest distance between two vertices, `typemax(Int)` on a disconnected graph.
"""
diameter(g::Graph) = maximum(_eccentricities(g.adj))

"""
    periphery(g)

The vertices of largest eccentricity.
"""
function periphery(g::Graph)
    ecc = _eccentricities(g.adj)
    return g.names[findall(==(maximum(ecc; init = 0)), ecc)]
end

"""
    center(g)

The vertices of smallest eccentricity. Linear time on a tree.
"""
function center(g::Graph)
    is_tree(g) && return g.names[_tree_center(g.adj)]
    ecc = _eccentricities(g.adj)
    return g.names[findall(==(minimum(ecc; init = typemax(Int))), ecc)]
end

# The middle one or two vertices of a longest path.
function _tree_center(adj)
    n = length(adj)
    dist, queue = fill(-1, n), Int[]
    u = _farthest!(dist, queue, adj, 1)
    v = last(_bfs!(dist, queue, adj, u))
    d = dist[v]
    # walk back from v towards u, to the vertices at distance d ÷ 2 and (d + 1) ÷ 2 from u
    mid = Int[]
    w = v
    @inbounds while true
        (dist[w] == (d + 1) >> 1 || dist[w] == d >> 1) && push!(mid, w)
        dist[w] == d >> 1 && break
        dw = dist[w]
        for x in adj[w]
            if dist[x] == dw - 1
                w = x
                break
            end
        end
    end
    return sort!(mid)
end

"""
    shortest_path(g, s, t)

A shortest path from `s` to `t` as a vector of edges, empty if `s == t` or there is none.
"""
function shortest_path(g::Graph{V}, s, t) where {V}
    names, adj = g.names, g.adj
    i, j = vertex_index(g, s), vertex_index(g, t)
    path = Edge{V}[]
    i == j && return path
    # search from t, so that the parents lead from s to t
    parent = zeros(Int, length(adj))
    parent[j] = j
    queue = Vector{Int}(undef, length(adj))
    queue[1] = j
    head, tail = 1, 1
    found = false
    @inbounds while head <= tail && !found
        u = queue[head]
        head += 1
        for w in adj[u]
            if parent[w] == 0
                parent[w] = u
                if w == i
                    found = true
                    break
                end
                queue[tail += 1] = w
            end
        end
    end
    found || return path
    u = i
    while u != j
        p = parent[u]
        push!(path, Edge{V}(names[u], names[p]))
        u = p
    end
    return path
end

# Depth-first search from `root`, appending the vertices reached to `order` as they finish.
# `parent` (zero where unvisited) is filled in, and `ptr` and `stack` are returned zeroed/empty.
function _postorder!(order, parent, ptr, stack, adj, root)
    parent[root] = root
    push!(stack, root)
    @inbounds while !isempty(stack)
        u = stack[end]
        a = adj[u]
        k = ptr[u] + 1
        descended = false
        while k <= length(a)
            w = a[k]
            if parent[w] == 0
                parent[w] = u
                ptr[u] = k
                push!(stack, w)
                descended = true
                break
            end
            k += 1
        end
        if !descended
            pop!(stack)
            ptr[u] = 0
            push!(order, u)
        end
    end
    return order
end

function _postorder(g::Graph, root)
    n = nvertices(g)
    order, parent = sizehint!(Int[], n), zeros(Int, n)
    _postorder!(order, parent, zeros(Int, n), Int[], g.adj, vertex_index(g, root))
    return order, parent
end

"""
    postorder_vertices(g, root)

The vertices reachable from `root` in depth-first post-order: children before parents, `root`
last.
"""
postorder_vertices(g::Graph, root) = g.names[first(_postorder(g, root))]

"""
    postorder_edges(g, root)

The edges of the depth-first tree from `root` in post-order, each pointing towards `root`.
"""
function postorder_edges(g::Graph{V}, root) where {V}
    order, parent = _postorder(g, root)
    names = g.names
    return Edge{V}[Edge{V}(names[order[k]], names[parent[order[k]]]) for k in 1:(length(order) - 1)]
end

"""
    is_chain(g)

Whether `g` is a path: connected, with two ends and every other vertex of degree two. A single
vertex counts.
"""
is_chain(g::Graph) = is_tree(g) && all(a -> length(a) <= 2, g.adj)

"""
    is_ring(g)

Whether `g` is a single cycle.
"""
is_ring(g::Graph) = g.nedges == nvertices(g) && all(a -> length(a) == 2, g.adj) && is_connected(g)
