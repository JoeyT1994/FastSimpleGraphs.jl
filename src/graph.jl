"""
    AbstractGraph{V}

Supertype of graphs with vertices of type `V`. A subtype that wraps a [`Graph`](@ref) only
has to define [`graph`](@ref) to get every query in this package.
"""
abstract type AbstractGraph{V} end

"""
    AbstractEdge{V}

Supertype of [`Edge`](@ref) and [`PartitionEdge`](@ref).
"""
abstract type AbstractEdge{V} end

# graphs and edges are scalars in a broadcast: `has_vertex.(g, vs)`
Base.broadcastable(g::AbstractGraph) = Ref(g)
Base.broadcastable(e::AbstractEdge) = Ref(e)

"""
    Edge(src, dst)
    Edge(src => dst)

A directed pair of vertex names. `Edge(a => b) != Edge(b => a)`, although an
undirected graph holds both or neither.
"""
struct Edge{V} <: AbstractEdge{V}
    src::V
    dst::V
end
Edge(s, d) = Edge{promote_type(typeof(s), typeof(d))}(s, d)
Edge(p::Pair) = Edge(p.first, p.second)
Edge{V}(p::Pair) where {V} = Edge{V}(p.first, p.second)
Edge(e::Edge) = e
Edge{V}(e::Edge) where {V} = Edge{V}(e.src, e.dst)
Base.convert(::Type{Edge{V}}, e::Edge) where {V} = Edge{V}(e)
Base.convert(::Type{Edge{V}}, e::Edge{V}) where {V} = e

"""
    src(e)

The vertex the edge `e` leaves.
"""
src(e::Edge) = e.src

"""
    dst(e)

The vertex the edge `e` enters.
"""
dst(e::Edge) = e.dst
Base.reverse(e::Edge{V}) where {V} = Edge{V}(e.dst, e.src)
Base.Pair(e::Edge) = e.src => e.dst
Base.:(==)(a::Edge, b::Edge) = a.src == b.src && a.dst == b.dst
Base.isequal(a::Edge, b::Edge) = isequal(a.src, b.src) && isequal(a.dst, b.dst)
Base.hash(e::Edge, h::UInt) = hash(e.dst, hash(e.src, hash(:Edge, h)))
Base.show(io::IO, e::Edge) = (show(io, e.src); print(io, " => "); show(io, e.dst))

@inline _endpoints(e::Edge) = (e.src, e.dst)
@inline _endpoints(e::Pair) = (e.first, e.second)

"""
    Graph{V}()
    Graph(vertices)
    Graph(vertices, edges)
    Graph(n::Integer)

An undirected simple graph whose vertices are named by values of type `V`. `edges` holds
`Edge`s or `Pair`s. `Graph(n)` has the vertices `1:n`.

Vertices keep their insertion order, except that [`remove_vertex!`](@ref) moves the last vertex
into the gap it leaves.
"""
mutable struct Graph{V} <: AbstractGraph{V}
    const names::Vector{V}              # code => name
    const codes::Dict{V, Int}           # name => code, unless `dense` is active
    const adj::Adjacency                # sorted neighbour codes of each code
    nedges::Int
    const dense::DenseIndex             # name => code as an array, when the names allow
end

# Wrap ready-made storage.
function _graph(names::Vector{V}, adj::Adjacency, nedges::Int) where {V}
    codes, dense = Dict{V, Int}(), DenseIndex()
    _index!(codes, dense, names)
    return Graph{V}(names, codes, adj, nedges, dense)
end
_all_distinct(g::Graph) = _all_distinct(g.codes, g.dense, g.names)

Graph{V}() where {V} = Graph{V}(V[], Dict{V, Int}(), Adjacency(), 0, DenseIndex())
function Graph{V}(vs) where {V}
    names = collect(V, vs)
    adj = Adjacency(fill(Slot(1, 0, 0), length(names)), Int[], 0)
    g = _graph(names, adj, 0)
    _all_distinct(g) && return g
    unique!(names)
    resize!(adj.slots, length(names))
    return _graph(names, adj, 0)
end
function Graph(vs)
    names = vs isa AbstractArray ? vs : collect(vs)
    return Graph{eltype(names)}(names)
end
Graph(n::Integer) = Graph{Int}(Base.OneTo(Int(n)))
Graph(g::Graph) = copy(g)
Graph(vs, es) = add_edges!(Graph(vs), es)
Graph{V}(vs, es) where {V} = add_edges!(Graph{V}(vs), es)

"""
    graph(g)

The [`Graph`](@ref) underlying `g`. Define this for a subtype of [`AbstractGraph`](@ref)
and the queries of this package work on it.
"""
graph(g::Graph) = g

function Base.copy(g::Graph{V}) where {V}
    return Graph{V}(copy(g.names), copy(g.codes), copy(g.adj), g.nedges, copy(g.dense))
end

function Base.:(==)(g::Graph, h::Graph)
    (nvertices(g) == nvertices(h) && g.nedges == h.nedges) || return false
    perm = Vector{Int}(undef, nvertices(g))       # code in g => code in h
    same_order = true
    for (i, v) in enumerate(g.names)
        j = _code(h, v)
        j == 0 && return false
        perm[i] = j
        same_order &= i == j
    end
    same_order && return all(i -> _same_codes(g.adj[i], h.adj[i]), eachindex(g.adj))
    for (i, a) in enumerate(g.adj)
        b = h.adj[perm[i]]
        length(a) == length(b) || return false
        all(j -> insorted(perm[j], b), a) || return false
    end
    return true
end

# Equal graphs hash alike, whatever the order of their vertices. As with an array, do not modify a
# graph that is the key of a dictionary.
function Base.hash(g::Graph, h::UInt)
    hashes = map(hash, g.names)
    total = UInt(0)
    for (i, a) in enumerate(g.adj)
        total += hash(hashes[i])
        for j in a
            j > i && (total += hash(minmax(hashes[i], hashes[j])))
        end
    end
    return hash(total, hash(:Graph, h))
end

function Base.show(io::IO, g::Graph{V}) where {V}
    return print(io, "Graph{", V, "} with ", nvertices(g), " vertices and ", g.nedges, " edges")
end

"""
    vertextype(x)

The type of the vertices of a graph or an edge, given itself or its type.
"""
vertextype(::Union{AbstractGraph{V}, AbstractEdge{V}}) where {V} = V
vertextype(::Type{<:Union{AbstractGraph{V}, AbstractEdge{V}}}) where {V} = V

"""
    edgetype(g)

The type of the edges of a graph, given itself or its type.
"""
edgetype(::AbstractGraph{V}) where {V} = Edge{V}
edgetype(::Type{<:AbstractGraph{V}}) where {V} = Edge{V}

"""
    nvertices(g)

The number of vertices of `g`.
"""
nvertices(g::Graph) = length(g.names)

"""
    nedges(g)

The number of edges of `g`.
"""
nedges(g::Graph) = g.nedges

#
# Names and codes
#

@inline _code(g::Graph, v) = _lookup(g.codes, g.dense, v)

@noinline _missing_vertex(v) = throw(ArgumentError("vertex $(repr(v)) is not in the graph"))

"""
    vertex_index(g, v)

The position of vertex `v` in `vertices(g)`, so that `vertices(g)[vertex_index(g, v)] == v`.
Positions are stable until a vertex is removed.
"""
@inline function vertex_index(g::Graph, v)
    i = _code(g, v)
    i == 0 && _missing_vertex(v)
    return i
end
@inline function vertex_index(g::Graph{V}, v::V) where {V <: DenseName}
    i = _code(g, v)
    i == 0 && _missing_dense_vertex(typeof(v), _coordinates(v)...)
    return i
end
# bare integers again, for the same reason as in `_lookup`
@noinline _missing_dense_vertex(::Type{V}, xs::Vararg{Int, N}) where {V, N} = _missing_vertex(_from_coordinates(V, xs))

"""
    has_vertex(g, v)

Whether `v` is a vertex of `g`.
"""
@inline has_vertex(g::Graph, v) = _code(g, v) != 0

"""
    vertices(g)

The vertices of `g`, as a read-only vector backed by the graph. `v in vertices(g)` is a hash
lookup. `collect` it before modifying the graph in a loop over it.
"""
vertices(g::Graph) = VertexList(g)

struct VertexList{V} <: AbstractVector{V}
    graph::Graph{V}
end
Base.size(vs::VertexList) = (length(vs.graph.names),)
Base.IndexStyle(::Type{<:VertexList}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(vs::VertexList, i::Int) = vs.graph.names[i]
Base.in(v, vs::VertexList) = has_vertex(vs.graph, v)
Base.collect(vs::VertexList) = copy(vs.graph.names)

#
# Edges
#

"""
    edges(g)

Iterate the edges of `g`, each once, as `Edge`s pointing from the earlier vertex to the
later one. `e in edges(g)` ignores the direction of `e`.
"""
edges(g::Graph) = EdgeIter(g)

struct EdgeIter{V}
    graph::Graph{V}
end
Base.length(es::EdgeIter) = es.graph.nedges
Base.eltype(::Type{EdgeIter{V}}) where {V} = Edge{V}
Base.in(e::Union{Edge, Pair}, es::EdgeIter) = has_edge(es.graph, e)
function Base.iterate(es::EdgeIter{V}, (i, k) = (1, 1)) where {V}
    names, adj = es.graph.names, es.graph.adj
    @inbounds while i <= length(adj)
        a = adj[i]
        while k <= length(a)
            j = a[k]
            j > i && return Edge{V}(names[i], names[j]), (i, k + 1)
            k += 1
        end
        i += 1
        k = 1
    end
    return nothing
end

"""
    directed_edges(g)

Every edge of `g` in both directions.
"""
function directed_edges(g::Graph{V}) where {V}
    names = g.names
    es = Vector{Edge{V}}(undef, 2 * g.nedges)
    k = 0
    @inbounds for (i, a) in enumerate(g.adj), j in a
        es[k += 1] = Edge{V}(names[i], names[j])
    end
    return es
end

# The edges of `g` as two vectors of codes, in the order of `edges(g)`.
function _edge_codes(g::Graph)
    esrc, edst = Vector{Int}(undef, g.nedges), Vector{Int}(undef, g.nedges)
    k = 0
    @inbounds for (i, a) in enumerate(g.adj), j in a
        if j > i
            k += 1
            esrc[k], edst[k] = i, j
        end
    end
    return esrc, edst
end

"""
    has_edge(g, u, v)
    has_edge(g, e)

Whether `g` joins `u` and `v`, in either direction. False if one of them is not in the graph.
"""
@inline function has_edge(g::Graph, u, v)
    i, j = _code(g, u), _code(g, v)
    (i == 0 || j == 0) && return false
    return _has_edge(g.adj, i, j)
end
@inline has_edge(g::Graph, e::Union{Edge, Pair}) = has_edge(g, _endpoints(e)...)

"""
    neighbors(g, v)

The neighbours of `v`, as a view into the graph.

Do not hold on to it across a modification of the graph, nor modify the graph in a loop over it:
the view does not follow the change, so it can skip neighbours, repeat them, give wrong ones or
throw a `BoundsError`. Loop over a copy instead:

```julia
for w in collect(neighbors(g, v))
    remove_edge!(g, v, w)
end
```
"""
@inline function neighbors(g::Graph{V}, v) where {V}
    i = vertex_index(g, v)
    return NeighborList{V}(g.names, @inbounds g.adj[i])
end

struct NeighborList{V} <: AbstractVector{V}
    names::Vector{V}
    codes::Codes
end
Base.size(ns::NeighborList) = size(ns.codes)
Base.IndexStyle(::Type{<:NeighborList}) = IndexLinear()
# a list held across a modification can also hold codes that are no longer valid
@inline function Base.getindex(ns::NeighborList, k::Int)
    @boundscheck checkbounds(ns, k)
    return ns.names[_checked(ns.codes, k)]
end
@inline function Base.iterate(ns::NeighborList, k::Int = 1)
    k <= length(ns.codes) || return nothing
    return ns.names[_checked(ns.codes, k)], k + 1
end

"""
    neighbor_indices(g, i)

The positions in `vertices(g)` of the neighbours of the `i`th vertex, sorted. This skips the
lookup by name, for loops that already work with positions:

```julia
i = vertex_index(g, v)
for j in neighbor_indices(g, i)
    w = vertices(g)[j]
end
```

The result reads the graph's own storage. As with [`neighbors`](@ref), `collect` it before
modifying the graph.
"""
Base.@propagate_inbounds neighbor_indices(g::Graph, i::Integer) = NeighborIndices(g.adj[Int(i)])

struct NeighborIndices <: AbstractVector{Int}
    codes::Codes
end
Base.size(is::NeighborIndices) = size(is.codes)
Base.IndexStyle(::Type{NeighborIndices}) = IndexLinear()
@inline function Base.getindex(is::NeighborIndices, k::Int)
    @boundscheck checkbounds(is, k)
    return _checked(is.codes, k)
end
@inline function Base.iterate(is::NeighborIndices, k::Int = 1)
    k <= length(is.codes) || return nothing
    return _checked(is.codes, k), k + 1
end

"""
    degree(g, v)

The number of neighbours of `v`.
"""
@inline function degree(g::Graph, v)
    i = vertex_index(g, v)
    return length(@inbounds g.adj[i])
end

"""
    is_leaf(g, v)

Whether `v` has exactly one neighbour.
"""
is_leaf(g::Graph, v) = degree(g, v) == 1

"""
    leaves(g)

The vertices of `g` with exactly one neighbour.
"""
leaves(g::Graph) = g.names[findall(a -> length(a) == 1, g.adj)]

"""
    incident_edges(g, v; dir = :out)

The edges at `v`, pointing away from it (`:out`), into it (`:in`), or both.
"""
function incident_edges(g::Graph{V}, v; dir = :out) where {V}
    dir in (:out, :in, :both) || throw(ArgumentError("dir = $dir not supported"))
    names = g.names
    i = vertex_index(g, v)
    a = g.adj[i]
    es = Edge{V}[]
    sizehint!(es, dir === :both ? 2 * length(a) : length(a))
    if dir !== :in
        for j in a
            push!(es, Edge{V}(names[i], names[j]))
        end
    end
    if dir !== :out
        for j in a
            push!(es, Edge{V}(names[j], names[i]))
        end
    end
    return es
end

"""
    boundary_edges(g, vs; dir = :out)

The edges with exactly one end in `vs`, pointing out of `vs` (`:out`) or into it (`:in`).
"""
function boundary_edges(g::Graph{V}, vs; dir = :out) where {V}
    dir in (:out, :in) || throw(ArgumentError("dir = $dir not supported"))
    names = g.names
    inside = _distinct_codes(g, vs)
    isin = falses(nvertices(g))
    isin[inside] .= true
    es = Edge{V}[]
    @inbounds for i in inside, j in g.adj[i]
        isin[j] && continue
        push!(es, dir === :out ? Edge{V}(names[i], names[j]) : Edge{V}(names[j], names[i]))
    end
    return es
end

#
# Modification
#

# The code of `v`, which is added if missing.
@inline function _code!(g::Graph, v)
    i = _code(g, v)
    return i == 0 ? _new_code!(g, v) : i
end
function _new_code!(g::Graph{V}, v) where {V}
    name = convert(V, v)
    if name !== v
        # the conversion may round `v` to a name that is taken
        i = _code(g, name)
        i == 0 || return i
    end
    push!(g.names, name)
    _push_vertex!(g.adj)
    _index_add!(g.codes, g.dense, g.names)
    return length(g.names)
end

# Undo the addition of the vertices after the first `n`, which must have no edges yet.
function _drop_new_vertices!(g::Graph, n::Int)
    while length(g.names) > n
        _index_set!(g.codes, g.dense, pop!(g.names), 0)
        _pop_vertex!(g.adj, length(g.adj))
    end
    return g
end

# A collection that is safe to loop over while a graph is modified: `vertices(g)`, `edges(g)`,
# `neighbors(g, v)` and generators over them all read the graph as they go.
_detached(xs::Union{Array, Tuple, AbstractRange}) = xs
_detached(xs) = collect(xs)

"""
    add_vertex!(g, v)

Add the vertex `v` to `g`, if it is not already there.
"""
function add_vertex!(g::Graph, v)
    _code!(g, v)
    return g
end

"""
    add_vertices!(g, vs)

Add each of the vertices `vs` that is not already in `g`.
"""
function add_vertices!(g::Graph, vs)
    n = nvertices(g)
    try
        for v in _detached(vs)
            add_vertex!(g, v)
        end
    catch
        _drop_new_vertices!(g, n)
        rethrow()
    end
    return g
end

"""
    add_edge!(g, u, v)
    add_edge!(g, u => v)

Add the edge between `u` and `v`, along with either vertex if it is missing. A self-loop is an
error, and leaves `g` as it was.
"""
function add_edge!(g::Graph{V}, u, v) where {V}
    i, j = _code(g, u), _code(g, v)
    if i == 0 || j == 0
        # settle both names before touching the graph
        a, b = convert(V, u), convert(V, v)
        isequal(a, b) && _self_loop(u)
        i, j = _code!(g, a), _code!(g, b)
    end
    i == j && _self_loop(u)
    if _insert_sorted!(g.adj, i, j)
        _insert_sorted!(g.adj, j, i)
        g.nedges += 1
    end
    return g
end
add_edge!(g::Graph, e::Union{Edge, Pair}) = add_edge!(g, _endpoints(e)...)

"""
    add_edges!(g, es)

Add many edges at once. Each touched adjacency list is sorted a single time, so this is the
way to build a graph with high-degree vertices. If any of the edges is a self-loop, none is added.
"""
function add_edges!(g::Graph, es)
    n = nvertices(g)
    ends = Int[]        # the codes of both ends of each edge in turn
    try
        _edge_ends!(ends, g, _detached(es))
    catch
        _drop_new_vertices!(g, n)
        rethrow()
    end
    _add_ends!(g, ends)
    return g
end
function _add_ends!(g::Graph, ends::Vector{Int})
    adj, n = g.adj, nvertices(g)
    if length(ends) <= 16 || length(ends) < n >> 6
        # too few to go through all the vertices for
        for k in 1:2:length(ends)
            if _insert_sorted!(adj, ends[k], ends[k + 1])
                _insert_sorted!(adj, ends[k + 1], ends[k])
                g.nedges += 1
            end
        end
        return g
    end
    room = zeros(Int, n)
    for i in ends
        room[i] += 1
    end
    # with no edges yet, the lists can be laid out in order
    g.nedges == 0 && (empty!(adj.store); fill!(adj.slots, Slot(1, 0, 0)); adj.unused = 0)
    touched = findall(!=(0), room)
    for i in touched
        needed = adj.slots[i].len + room[i]
        needed > adj.slots[i].cap && _reserve!(adj, i, needed)
    end
    g.nedges += (length(ends) - _append_ends!(adj, ends, touched)) >> 1
    return g
end
function _edge_ends!(ends, g::Graph, es)
    resize!(ends, 2 * length(es))
    k = 0
    for e in es
        u, v = _endpoints(e)
        i, j = _code!(g, u), _code!(g, v)
        i == j && _self_loop(u)
        ends[k += 1] = i
        ends[k += 1] = j
    end
    return ends
end
@noinline _self_loop(v) = throw(ArgumentError("self-loops are not supported: $(repr(v))"))

"""
    remove_edge!(g, u, v)
    remove_edge!(g, e)

Remove the edge between `u` and `v`, if there is one. The vertices stay.
"""
function remove_edge!(g::Graph, u, v)
    i, j = _code(g, u), _code(g, v)
    (i == 0 || j == 0) && return g
    if _delete_sorted!(g.adj, i, j)
        _delete_sorted!(g.adj, j, i)
        g.nedges -= 1
    end
    return g
end
remove_edge!(g::Graph, e::Union{Edge, Pair}) = remove_edge!(g, _endpoints(e)...)

"""
    remove_edges!(g, es)

Remove each of the edges `es` that is in `g`.
"""
function remove_edges!(g::Graph, es)
    for e in _detached(es)
        remove_edge!(g, e)
    end
    return g
end

"""
    remove_vertex!(g, v)

Remove `v` and its edges. The last vertex of `g` takes the place of `v` in `vertices(g)`.
"""
function remove_vertex!(g::Graph, v)
    names, adj = g.names, g.adj
    i, n = vertex_index(g, v), length(names)
    for j in adj[i]
        _delete_sorted!(adj, j, i)
    end
    g.nedges -= length(adj[i])
    _index_set!(g.codes, g.dense, names[i], 0)
    if i != n
        # relabel the last vertex, n, as i
        for j in adj[n]
            _delete_sorted!(adj, j, n)
            _insert_sorted!(adj, j, i)
        end
        names[i] = names[n]
        _index_set!(g.codes, g.dense, names[i], i)
    end
    pop!(names)
    _pop_vertex!(adj, i)
    return g
end

"""
    remove_vertices!(g, vs)

Remove the vertices `vs` and their edges. If any of them is not in `g`, none is removed.
"""
function remove_vertices!(g::Graph, vs)
    for v in g.names[_distinct_codes(g, vs)]
        remove_vertex!(g, v)
    end
    return g
end

# The codes of the vertices `vs`, less any repeats.
_distinct_codes(g::Graph, vs) = unique!(Int[vertex_index(g, v) for v in vs])

"""
    merge_vertices!(g, vs; merged_vertex = first(vs))

Contract the vertices `vs` into the single vertex `merged_vertex`, which is added if it is not
in `g` yet.
"""
function merge_vertices!(g::Graph, vs; merged_vertex = first(vs))
    merging = g.names[_distinct_codes(g, vs)]
    # Conversion to the graph's name type may select an existing vertex.
    target = g.names[_code!(g, merged_vertex)]
    for v in merging
        isequal(v, target) && continue
        for w in collect(neighbors(g, v))
            isequal(w, target) || add_edge!(g, target, w)
        end
        remove_vertex!(g, v)
    end
    return g
end

# Non-mutating counterparts
for f in (
        :add_vertex, :add_vertices, :remove_vertex, :remove_vertices, :add_edge, :add_edges,
        :remove_edge, :remove_edges, :merge_vertices,
    )
    mutating = Symbol(f, :!)
    @eval @doc $("    $f(g, args...)\n\nA modified copy of `g`: see [`$mutating`](@ref).") $f
end
add_vertex(g::Graph, v) = add_vertex!(copy(g), v)
add_vertices(g::Graph, vs) = add_vertices!(copy(g), vs)
remove_vertex(g::Graph, v) = remove_vertex!(copy(g), v)
remove_vertices(g::Graph, vs) = remove_vertices!(copy(g), vs)
add_edge(g::Graph, args...) = add_edge!(copy(g), args...)
add_edges(g::Graph, es) = add_edges!(copy(g), es)
remove_edge(g::Graph, args...) = remove_edge!(copy(g), args...)
remove_edges(g::Graph, es) = remove_edges!(copy(g), es)
merge_vertices(g::Graph, vs; kwargs...) = merge_vertices!(copy(g), vs; kwargs...)

"""
    rename_vertices(f, g)

The graph `g` with each vertex `v` renamed to `f(v)`. `f` must not map two vertices to the
same name.
"""
function rename_vertices(f, g::Graph)
    renamed = _graph(map(f, g.names), copy(g.adj), g.nedges)
    _all_distinct(renamed) || throw(ArgumentError("vertex names must be unique"))
    return renamed
end

# The subgraph on the codes `kept`, in that order. `position` is a zeroed work vector.
function _induced(names::Vector{V}, adj, kept::Vector{Int}, position::Vector{Int}) where {V}
    room = 0
    @inbounds for (k, i) in enumerate(kept)
        position[i] = k
        room += length(adj[i])
    end
    slots, store = Vector{Slot}(undef, length(kept)), Vector{Int}(undef, room)
    induced = Adjacency(slots, store, 0)
    next = 1
    @inbounds for (k, i) in enumerate(kept)
        first = next
        for j in adj[i]
            # written every time, but only kept when j is in the subgraph
            store[next] = position[j]
            next += position[j] != 0
        end
        slots[k] = Slot(first, next - first, next - first)
        _sort_unique!(induced, k)
    end
    resize!(store, next - 1)
    @inbounds for i in kept
        position[i] = 0
    end
    return _graph(names[kept], induced, (next - 1) >> 1)
end

"""
    subgraph(g, vs)

The subgraph of `g` induced by the vertices `vs`, which keep the order they are given in.
"""
function subgraph(g::Graph, vs)
    kept = _distinct_codes(g, vs)
    return _induced(g.names, g.adj, kept, zeros(Int, nvertices(g)))
end

"""
    edge_subgraph(g, es)

The graph made of the edges `es` and the vertices they touch.
"""
function edge_subgraph(g::Graph{V}, es) where {V}
    h = Graph{V}()
    for e in es
        has_edge(g, e) || throw(ArgumentError("edge $e is not in the graph"))
        add_edge!(h, e)
    end
    return h
end

"""
    ordered_edge(g, u, v)
    ordered_edge(g, e)

The edge between `u` and `v` pointing the way `edges(g)` gives it: from the earlier vertex of
`g` to the later one. This does not rely on the vertex names being comparable.
"""
function ordered_edge(g::Graph{V}, u, v) where {V}
    return vertex_index(g, u) < vertex_index(g, v) ? Edge{V}(u, v) : Edge{V}(v, u)
end
ordered_edge(g::Graph, e::Union{Edge, Pair}) = ordered_edge(g, _endpoints(e)...)

"""
    collect_vertices(g, vs)

The vertices named by `vs` as a vector, checked to be distinct vertices of `g`. `vs` is one
vertex, a collection of vertices, an edge, or a vector of edges. A tuple that is itself a vertex
name counts as one vertex, and on a graph with vertex type `Any` only a vector is a collection.
"""
function collect_vertices(g::Graph{V}, vs) where {V}
    single = V === Any ? !(vs isa AbstractVector) : vs isa V
    result = V[]
    for v in (single ? (vs,) : vs)
        v isa V || throw(ArgumentError("vertex $(repr(v)) does not match the graph's vertex type $V"))
        has_vertex(g, v) || _missing_vertex(v)
        push!(result, v)
    end
    allunique(result) || throw(ArgumentError("repeated vertex in $(repr(vs))"))
    return result
end
collect_vertices(g::Graph, e::Edge) = collect_vertices(g, [e.src, e.dst])
collect_vertices(g::Graph, es::AbstractVector{<:Edge}) = reduce(vcat, (collect_vertices(g, e) for e in es); init = vertextype(g)[])
