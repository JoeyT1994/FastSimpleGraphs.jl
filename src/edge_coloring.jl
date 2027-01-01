# Edge colouring on vertex codes. The table holds, for each colour and vertex, the neighbour
# reached along the edge of that colour, or zero when the colour is free at the vertex. A
# dictionary avoids a quadratic table on graphs with a high-degree hub.
_color_table(k, n) = k * n <= 1 << 24 ? zeros(Int, k, n) : Dict{Tuple{Int, Int}, Int}()
@inline _reached(table::Matrix{Int}, c, v) = @inbounds table[c, v]
@inline _reached(table::Dict, c, v) = get(table, (c, v), 0)
@inline _reach!(table::Matrix{Int}, c, v, w) = @inbounds table[c, v] = w
@inline _reach!(table::Dict, c, v, w) = table[(c, v)] = w

@inline function _paint!(table, c, u, v)
    _reach!(table, c, u, v)
    _reach!(table, c, v, u)
    return c
end

function _free_color(table, v, k)
    for c in 1:k
        iszero(_reached(table, c, v)) && return c
    end
    return 0
end

function _edge_color(table, u, v, k)
    for c in 1:k
        _reached(table, c, u) == v && return c
    end
    return 0
end

# Exchange the colours a and b along the path that leaves `u` by colour `b`. Colour `a` must be
# free at `u`, so that the path cannot return to it. Stops short of exchanging if the path
# reaches `avoid`, and returns whether it exchanged.
function _swap_path!(table, u, a, b, path, avoid = 0)
    empty!(path)
    w, c = u, b
    while !iszero(w)
        w == avoid && return false
        push!(path, w)
        w = _reached(table, c, w)
        c = c == a ? b : a
    end
    for x in path
        ra, rb = _reached(table, a, x), _reached(table, b, x)
        _reach!(table, a, x, rb)
        _reach!(table, b, x, ra)
    end
    return true
end

# Colour the edges one at a time. An edge whose ends share no free colour gets one by a single
# exchange along a two-coloured path. That always works on a bipartite graph, where the path
# from one end cannot reach the other. Returns `nothing` when some edge cannot be coloured so.
_color_by_exchange(endpoints, order, n, k) = _color_by_exchange!(_color_table(k, n), endpoints, order, k)
function _color_by_exchange!(table, endpoints, order, k)
    path = Int[]
    for i in order
        u, v = endpoints[i]
        c = 0
        for j in 1:k
            if iszero(_reached(table, j, u)) && iszero(_reached(table, j, v))
                c = j
                break
            end
        end
        if c == 0
            for a in 1:k, b in 1:k
                (iszero(_reached(table, a, u)) && iszero(_reached(table, b, v))) || continue
                if _swap_path!(table, u, a, b, path, v)
                    c = b
                    break
                end
            end
        end
        c == 0 && return nothing
        _paint!(table, c, u, v)
    end
    return table
end

# The algorithm of Misra and Gries, which always succeeds with `k` one more than the largest
# degree.
_color_misra_gries(endpoints, n, k) = _color_misra_gries!(_color_table(k, n), endpoints, k)
function _color_misra_gries!(table, endpoints, k)
    fan, path = Int[], Int[]
    for (u, v) in endpoints
        # a maximal fan of u: each next edge of u has a colour that is free on the vertex before
        empty!(fan)
        push!(fan, v)
        grown = true
        while grown
            grown = false
            for c in 1:k
                w = _reached(table, c, u)
                (iszero(w) || w in fan || !iszero(_reached(table, c, fan[end]))) && continue
                push!(fan, w)
                grown = true
                break
            end
        end
        c, d = _free_color(table, u, k), _free_color(table, fan[end], k)
        c == d || _swap_path!(table, u, c, d, path)      # now d is free at u
        # rotate the fan up to the first vertex where d is free
        j = 1
        while !iszero(_reached(table, d, fan[j]))
            j += 1
            j > length(fan) && return nothing
        end
        for i in 1:(j - 1)
            ci = _edge_color(table, u, fan[i + 1], k)
            _reach!(table, ci, fan[i + 1], 0)
            _paint!(table, ci, u, fan[i])
        end
        _paint!(table, d, u, fan[j])
    end
    return table
end

# Exhaustive search, on the edge with the fewest colours left at each step.
_color_exhaustively(endpoints, n, k) = _color_exhaustively!(_color_table(k, n), endpoints, k)
function _color_exhaustively!(table, endpoints, k)
    todo = trues(length(endpoints))
    function solve(nleft, nused)
        nleft == 0 && return true
        best, fewest = 0, k + 1
        for i in eachindex(endpoints)
            todo[i] || continue
            u, v = endpoints[i]
            options = count(c -> iszero(_reached(table, c, u)) && iszero(_reached(table, c, v)), 1:k)
            options < fewest && ((best, fewest) = (i, options))
        end
        fewest == 0 && return false
        u, v = endpoints[best]
        todo[best] = false
        for c in 1:min(k, nused + 1)        # unused colours are interchangeable
            (iszero(_reached(table, c, u)) && iszero(_reached(table, c, v))) || continue
            _paint!(table, c, u, v)
            solve(nleft - 1, max(nused, c)) && return true
            _reach!(table, c, u, 0)
            _reach!(table, c, v, 0)
        end
        todo[best] = true
        return false
    end
    return solve(length(endpoints), 0) ? table : nothing
end

# The edges of each connected component, in the order given.
function _edge_components(endpoints, n)
    group = collect(1:n)
    function find(v)
        while group[v] != v
            v = group[v] = group[group[v]]
        end
        return v
    end
    for (u, v) in endpoints
        group[find(u)] = find(v)
    end
    number = zeros(Int, n)
    components = Vector{Tuple{Int, Int}}[]
    for e in endpoints
        r = find(e[1])
        number[r] == 0 && (push!(components, Tuple{Int, Int}[]); number[r] = length(components))
        push!(components[number[r]], e)
    end
    return components
end

# Exhaustive search on each connected component by itself. Searched as one graph, every colouring of
# one component would be tried against every colouring of the others. Those that have a colouring by
# exchange need no search.
function _color_by_component(endpoints, n, k)
    table = _color_table(k, n)
    # the components with fewest edges first, as they are the quickest to rule out
    for component in sort!(_edge_components(endpoints, n); by = length)
        # a colour covers at most half of its vertices
        length(component) <= k * (length(unique(Iterators.flatten(component))) >> 1) || return nothing
        orders = (eachindex(component), reverse(eachindex(component)))
        any(orders) do order
            isnothing(_color_by_exchange!(table, component, order, k)) || return true
            for (u, v) in component, c in 1:k       # wipe the failed attempt
                _reach!(table, c, u, 0)
                _reach!(table, c, v, 0)
            end
            return false
        end && continue
        isnothing(_color_exhaustively!(table, component, k)) && return nothing
    end
    return table
end

function _color_edges(endpoints::Vector{Tuple{Int, Int}}, n::Int, requested)
    degrees = zeros(Int, n)
    for (u, v) in endpoints
        degrees[u] += 1
        degrees[v] += 1
    end
    Δ = maximum(degrees; init = 0)
    # a colour covers at most n ÷ 2 edges
    lower = max(Δ, cld(length(endpoints), max(1, n >> 1)))
    upper = Δ + 1
    if !isnothing(requested)
        requested >= lower || throw(ArgumentError("this graph is not $requested-edge colorable"))
        lower = upper = requested
    end
    for k in lower:upper, order in (eachindex(endpoints), reverse(eachindex(endpoints)))
        table = _color_by_exchange(endpoints, order, n, k)
        isnothing(table) || return table, k
    end
    table = isnothing(requested) ? _color_misra_gries(endpoints, n, upper) : nothing
    isnothing(table) && (table = _color_by_component(endpoints, n, upper))
    isnothing(table) && throw(ArgumentError("this graph is not $upper-edge colorable"))
    return table, upper
end

"""
    edge_coloring(g)
    edge_coloring(g, k)
    edge_coloring(g, es)
    edge_coloring(g, es, k)

Group the edges of `g`, or just the edges `es`, into layers of disjoint edges. An edge repeated in
`es`, in either direction, is coloured once. With no `k`,
use as few layers as found: the largest degree Δ, or else Δ + 1. A bipartite graph always gets
Δ layers, and for other graphs the result can be one more than the minimum.

Pass `k` for exactly `k` layers, some of which may be empty. If the fast methods find no such
colouring, an exhaustive search of each connected component finds one or reports that there is none.
"""
edge_coloring(g::Graph) = _edge_coloring(g, _edge_endpoints(g), nothing)
edge_coloring(g::Graph, k::Integer) = _edge_coloring(g, _edge_endpoints(g), Int(k))
edge_coloring(g::Graph, es) = _edge_coloring(g, _edge_endpoints(g, es), nothing)
edge_coloring(g::Graph, es, k::Integer) = _edge_coloring(g, _edge_endpoints(g, es), Int(k))

# The edges as pairs of vertex positions: all of them, straight from the adjacency lists, or
# the given ones, checked to be in the graph.
function _edge_endpoints(g::Graph)
    endpoints = Vector{Tuple{Int, Int}}(undef, g.nedges)
    k = 0
    @inbounds for (i, a) in enumerate(g.adj), j in a
        j > i && (endpoints[k += 1] = (i, j))
    end
    return endpoints
end
function _edge_endpoints(g::Graph, es)
    endpoints = Tuple{Int, Int}[]
    for e in es
        u, v = _endpoints(e)
        i, j = _code(g, u), _code(g, v)
        (i != 0 && j != 0 && _has_edge(g.adj, i, j)) || throw(ArgumentError("edge $e is not in the graph"))
        push!(endpoints, (i, j))
    end
    # a repeat, in either direction, is the same edge
    return unique!(e -> minmax(e...), endpoints)
end

function _edge_coloring(g::Graph, endpoints, requested)
    table, k = _color_edges(endpoints, nvertices(g), requested)
    return _layers(table, endpoints, g.names, k)
end

function _layers(table, endpoints, names::Vector{V}, k) where {V}
    layers = [sizehint!(Edge{V}[], cld(length(endpoints), max(k, 1))) for _ in 1:k]
    @inbounds for (u, v) in endpoints
        push!(layers[_edge_color(table, u, v, k)], Edge{V}(names[u], names[v]))
    end
    return layers
end

"""
    restrict_edge_coloring(g, layers, es = edges(g))

Check that `layers` is an edge colouring of `g`: each layer holds disjoint edges of `g`, and no
edge is repeated. Returns the layers cut down to the edges `es`, which must all be coloured, as
[`ordered_edge`](@ref)s and without the layers left empty. A colouring of the whole graph can so
be reused for any subset of its edges.
"""
function restrict_edge_coloring(g::Graph{V}, layers, es = edges(g)) where {V}
    # an edge is known by where it is in the store of the adjacency lists
    names, adj = g.names, g.adj
    active, seen = falses(length(adj.store)), falses(length(adj.store))
    nactive = 0
    for e in es
        k = _edge_position(g, e)
        nactive += !active[k]
        active[k] = true
    end
    layer_of = zeros(Int, nvertices(g))         # the last layer to use each vertex
    result = Vector{Edge{V}}[]
    for (l, layer) in enumerate(layers)
        kept = Edge{V}[]
        for edge in layer
            i, j = minmax(map(v -> _code(g, v), _endpoints(edge))...)
            k = _edge_position(g, edge)
            seen[k] && throw(ArgumentError("repeated edge $edge"))
            (layer_of[i] == l || layer_of[j] == l) && throw(ArgumentError("the edges within a layer must be disjoint"))
            seen[k] = true
            layer_of[i] = layer_of[j] = l
            if active[k]
                push!(kept, Edge{V}(names[i], names[j]))
                nactive -= 1
            end
        end
        isempty(kept) || push!(result, kept)
    end
    nactive == 0 || throw(ArgumentError("the layers leave out some of the edges"))
    return result
end

# The place of an edge in the list of its earlier vertex, as a position in the common store.
function _edge_position(g::Graph, e)
    i, j = minmax(map(v -> _code(g, v), _endpoints(e))...)
    if i != 0
        a = g.adj[i]
        k = searchsortedfirst(a, j)
        k <= length(a) && a[k] == j && return a.offset + k
    end
    throw(ArgumentError("edge $e is not in the graph"))
end
