# The two halves of a `Graph`'s storage: the neighbours of each vertex, by code, and the way from
# a name to its code. The code of a vertex is its position in `vertices(g)`.

#
# Adjacency lists
#

# Where the neighbours of one vertex lie in the common store: `len` of them from `first` on, with
# room for `cap`.
struct Slot
    first::Int
    len::Int32
    cap::Int32
end

# The sorted neighbour codes of every vertex, in one vector, so that a search runs through memory
# in order and copying a graph copies a few vectors. A list that outgrows its slot moves to the
# end of the store, with twice the room, and the store is packed again once half of it is unused.
# The store itself never gets shorter, even then: only a copy gives the memory back. A list that is
# read after the graph was modified may so be out of date, but is never outside the store.
mutable struct Adjacency <: AbstractVector{AbstractVector{Int}}
    const slots::Vector{Slot}
    const store::Vector{Int}
    used::Int                   # the slots lie in the first so many entries of the store
    unused::Int                 # how many of those are in no slot
end
Adjacency(slots, store, unused) = Adjacency(slots, store, length(store), unused)
Adjacency() = Adjacency(Slot[], Int[], 0)

# Cut off the store of lists that were just made, and that nothing else can be reading yet.
function _trim!(adj::Adjacency, used::Int)
    resize!(adj.store, used)
    adj.used = used
    return adj
end

# One list, as a read-only vector. It is cheaper to make and to loop over than a `SubArray`.
struct Codes <: AbstractVector{Int}
    store::Vector{Int}
    offset::Int
    len::Int
end
Base.size(a::Codes) = (a.len,)
Base.IndexStyle(::Type{Codes}) = IndexLinear()
@inline function Base.getindex(a::Codes, k::Int)
    @boundscheck checkbounds(a, k)
    return @inbounds a.store[a.offset + k]
end
# a list never reaches beyond the store, which does not shrink
@inline function Base.iterate(a::Codes, k::Int = 1)
    k <= a.len || return nothing
    return (@inbounds a.store[a.offset + k]), k + 1
end

function _same_codes(a::Codes, b::Codes)
    length(a) == length(b) || return false
    for k in 1:length(a)
        @inbounds a[k] == b[k] || return false
    end
    return true
end

Base.size(adj::Adjacency) = (length(adj.slots),)
Base.IndexStyle(::Type{Adjacency}) = IndexLinear()
Base.eltype(::Type{Adjacency}) = Codes
@inline function Base.getindex(adj::Adjacency, i::Int)
    @boundscheck checkbounds(adj.slots, i)
    slot = @inbounds adj.slots[i]
    return Codes(adj.store, slot.first - 1, Int(slot.len))
end
Base.copy(adj::Adjacency) = Adjacency(copy(adj.slots), adj.store[1:adj.used], adj.unused)

# Empty lists with the same room as those of `adj`.
function _empty_like(adj::Adjacency)
    slots = [Slot(s.first, 0, s.cap) for s in adj.slots]
    return Adjacency(slots, Vector{Int}(undef, adj.used), adj.unused)
end

# The adjacency lists of `n` vertices joined by the edges `ends`, given as the codes of both ends
# of each in turn, and the number of distinct edges.
function _pack(ends::Vector{Int}, n::Int)
    slots = fill(Slot(1, 0, 0), n)
    @inbounds for i in ends
        slots[i] = Slot(1, 0, slots[i].cap + Int32(1))
    end
    next = 1
    @inbounds for i in 1:n
        cap = slots[i].cap
        slots[i] = Slot(next, 0, cap)
        next += cap
    end
    adj = Adjacency(slots, Vector{Int}(undef, length(ends)), 0)
    return adj, (length(ends) - _append_ends!(adj, ends, 1:n)) >> 1
end

# Add the edges `ends` to lists with room for them, and put those of `touched` in order. Returns
# the number of repeats dropped.
function _append_ends!(adj::Adjacency, ends::Vector{Int}, touched)
    @inbounds for k in 1:2:length(ends)
        _push!(adj, ends[k], ends[k + 1])
        _push!(adj, ends[k + 1], ends[k])
    end
    dropped = 0
    for i in touched
        dropped += _sort_unique!(adj, i)
    end
    return dropped
end

# Append to a list that has room.
@inline function _push!(adj::Adjacency, i::Int, j::Int)
    @inbounds begin
        slot = adj.slots[i]
        adj.store[slot.first + slot.len] = j
        adj.slots[i] = Slot(slot.first, slot.len + Int32(1), slot.cap)
    end
    return adj
end

# Sort a list and drop its repeats, returning how many there were.
function _sort_unique!(adj::Adjacency, i::Int)
    slot, store = adj.slots[i], adj.store
    from, to = slot.first, slot.first + slot.len - 1
    ordered = true
    @inbounds for k in (from + 1):to
        ordered &= store[k - 1] < store[k]
    end
    ordered && return 0
    if slot.len <= 32
        @inbounds for k in (from + 1):to
            x = store[k]
            l = k - 1
            while l >= from && store[l] > x
                store[l + 1] = store[l]
                l -= 1
            end
            store[l + 1] = x
        end
    else
        sort!(view(store, from:to))
    end
    last_kept = from
    @inbounds for k in (from + 1):to
        store[k] == store[last_kept] || (store[last_kept += 1] = store[k])
    end
    adj.slots[i] = Slot(from, last_kept - from + 1, slot.cap)
    return to - last_kept
end

# Give list `i` room for `cap` entries, which is more than it has.
@noinline function _reserve!(adj::Adjacency, i::Int, cap::Int)
    adj.unused > adj.used >> 1 + 64 && _compact!(adj)
    slots, store = adj.slots, adj.store
    slot = slots[i]
    # the last one can grow where it is
    at_end = slot.cap > 0 && slot.first + slot.cap - 1 == adj.used
    first = at_end ? slot.first : adj.used + 1
    adj.used = first + cap - 1
    adj.used > length(store) && resize!(store, adj.used)
    if !at_end
        copyto!(store, first, store, slot.first, Int(slot.len))
        adj.unused += slot.cap
    end
    slots[i] = Slot(first, slot.len, cap)
    return adj
end

function _compact!(adj::Adjacency)
    slots, store = adj.slots, adj.store
    old = store[1:adj.used]
    next = 1
    for (i, slot) in enumerate(slots)
        copyto!(store, next, old, slot.first, Int(slot.len))
        slots[i] = Slot(next, slot.len, slot.cap)       # the room may have just been reserved
        next += slot.cap
    end
    adj.used, adj.unused = next - 1, 0
    return adj
end

function _insert_sorted!(adj::Adjacency, i::Int, j::Int)
    k = searchsortedfirst(adj[i], j)
    slot = adj.slots[i]
    (k <= slot.len && @inbounds(adj[i][k]) == j) && return false
    if slot.len == slot.cap
        _reserve!(adj, i, max(4, 2 * Int(slot.cap)))
        slot = adj.slots[i]
    end
    store = adj.store
    @inbounds for l in (slot.first + slot.len):-1:(slot.first + k)
        store[l] = store[l - 1]
    end
    @inbounds store[slot.first + k - 1] = j
    adj.slots[i] = Slot(slot.first, slot.len + Int32(1), slot.cap)
    return true
end

function _delete_sorted!(adj::Adjacency, i::Int, j::Int)
    k = searchsortedfirst(adj[i], j)
    slot, store = adj.slots[i], adj.store
    (k <= slot.len && @inbounds(adj[i][k]) == j) || return false
    @inbounds for l in (slot.first + k - 1):(slot.first + slot.len - 2)
        store[l] = store[l + 1]
    end
    adj.slots[i] = Slot(slot.first, slot.len - Int32(1), slot.cap)
    return true
end

# Remove from list `i` the entries of the sorted vector `b`.
function _setdiff_sorted!(adj::Adjacency, i::Int, b)
    slot, store = adj.slots[i], adj.store
    kept, m = 0, 1
    @inbounds for x in adj[i]
        while m <= length(b) && b[m] < x
            m += 1
        end
        (m <= length(b) && b[m] == x) && continue
        store[slot.first + kept] = x
        kept += 1
    end
    adj.slots[i] = Slot(slot.first, kept, slot.cap)
    return adj
end

_push_vertex!(adj::Adjacency) = push!(adj.slots, Slot(1, 0, 0))

# Drop the last list, moving it into the place of list `i`.
function _pop_vertex!(adj::Adjacency, i::Int)
    adj.unused += adj.slots[i].cap
    adj.slots[i] = adj.slots[end]
    pop!(adj.slots)
    return adj
end

@noinline function _has_edge_long(adj::Adjacency, i::Int, j::Int)
    a, b = @inbounds adj[i], adj[j]
    return length(a) <= length(b) ? insorted(j, a) : insorted(i, b)
end
@inline function _has_edge(adj::Adjacency, i::Int, j::Int)
    a = @inbounds adj[i]
    # short lists are quicker to scan than to bisect
    length(a) <= 16 || return _has_edge_long(adj, i, j)
    for x in a
        x == j && return true
    end
    return false
end

#
# Names to codes
#

# Names that are integers, or tuples of up to four integers, and sit closely enough together are
# looked up through an array over their bounding box, which is many times quicker than a
# dictionary. Every other graph uses the dictionary. Only one of the two is kept.
mutable struct DenseIndex
    active::Bool
    countdown::Int              # vertex additions left before the next attempt to build the table
    lo::NTuple{4, Int}          # lower corner of the box, padded with zeros
    dims::NTuple{4, Int}        # its size, padded with ones, or all zeros when not in use
    table::Vector{Int}          # code of the name at each point of the box, 0 where there is none
end
DenseIndex() = DenseIndex(false, 16, (0, 0, 0, 0), (0, 0, 0, 0), Int[])
Base.copy(d::DenseIndex) = DenseIndex(d.active, d.countdown, d.lo, d.dims, copy(d.table))

const DenseName = Union{Int, Tuple{Int, Vararg{Int}}}
@inline _coordinates(v::Int) = (v,)
@inline _coordinates(v::Tuple) = v
_from_coordinates(::Type{Int}, xs) = only(xs)
_from_coordinates(::Type, xs) = xs

# Where the name with coordinates `v` sits in the table, 0 if it is outside the box or there is no
# table in use.
@inline function _dense_slot(d::DenseIndex, v::Tuple{Int})
    x = v[1] - d.lo[1]
    return (x % UInt) < (d.dims[1] % UInt) ? x + 1 : 0
end
@inline function _dense_slot(d::DenseIndex, v::Tuple{Int, Int})
    x, y = v[1] - d.lo[1], v[2] - d.lo[2]
    inside = ((x % UInt) < (d.dims[1] % UInt)) & ((y % UInt) < (d.dims[2] % UInt))
    return inside ? x + d.dims[1] * y + 1 : 0
end
@inline function _dense_slot(d::DenseIndex, v::NTuple{N, Int}) where {N}
    N <= 4 || return 0
    slot, stride = 1, 1
    for k in 1:N
        x = v[k] - d.lo[k]
        (x % UInt) < (d.dims[k] % UInt) || return 0
        slot += x * stride
        stride *= d.dims[k]
    end
    return slot
end

# For a known member of a one-dimensional box, the table's own bounds
# check covers the only coordinate. Keep the per-axis checks in higher ranks.
@inline _write_slot(d::DenseIndex, v::Tuple{Int}) = v[1] - d.lo[1] + 1
@inline _write_slot(d::DenseIndex, v) = _dense_slot(d, v)

# A box may have this many points around `n` names.
_max_volume(n) = 8 * n + 64

# Put the table over the box from `lo` to `hi`, if that is not too large for `names`.
function _fill_dense!(d::DenseIndex, names, lo::NTuple{4, Int}, hi::NTuple{4, Int})
    # A single axis can span the entire Int range. Widen before subtracting and
    # stop after each factor, so even the next product fits in the wider type.
    limit = _max_volume(length(names))
    volume = widen(1)
    for k in 1:4
        volume *= widen(hi[k]) - lo[k] + 1
        volume <= limit || return false
    end
    d.active, d.lo, d.dims = true, lo, hi .- lo .+ 1
    fill!(resize!(d.table, Int(volume)), 0)
    for (i, v) in enumerate(names)
        d.table[_write_slot(d, _coordinates(v))] = i
    end
    return true
end

function _disable_dense!(d::DenseIndex, n::Int)
    d.active, d.dims = false, (0, 0, 0, 0)
    d.countdown = max(16, n >> 1)
    empty!(d.table)
    return d
end

_pad(v::NTuple{N, Int}) where {N} = ntuple(k -> k <= N ? v[k] : 0, Val(4))

# Try to put the names in a table.
_try_dense!(d::DenseIndex, names::Vector) = false
function _try_dense!(d::DenseIndex, names::Vector{V}) where {V <: DenseName}
    (isconcretetype(V) && !isempty(names)) || return false
    lo = hi = _coordinates(first(names))
    length(lo) <= 4 || return false
    for v in names
        x = _coordinates(v)
        lo, hi = map(min, lo, x), map(max, hi, x)
    end
    return _fill_dense!(d, names, _pad(lo), _pad(hi))
end

# Index all the names afresh.
function _index!(codes::Dict, d::DenseIndex, names)
    empty!(codes)
    _disable_dense!(d, length(names))
    _try_dense!(d, names) || _fill_codes!(codes, names)
    return nothing
end
function _fill_codes!(codes::Dict, names)
    sizehint!(codes, length(names))
    for (i, v) in enumerate(names)
        codes[v] = i
    end
    return codes
end

# Whether the index, freshly made, gives every name its own code.
_all_distinct(codes::Dict, d::DenseIndex, names) =
    d.active ? all(i -> _lookup(codes, d, names[i]) == i, eachindex(names)) : length(codes) == length(names)

# The code of a name, 0 if there is none.
@inline _lookup(codes::Dict, d::DenseIndex, v) = get(codes, v, 0)
@inline function _lookup(codes::Dict{V, Int}, d::DenseIndex, v::V) where {V <: DenseName}
    # Only concrete name types can have a table. In a union, 1 and (1,)
    # have identical coordinates but are different dictionary keys.
    isconcretetype(V) || return get(codes, v, 0)
    slot = _dense_slot(d, _coordinates(v))
    return slot == 0 ? _lookup_outside(codes, d, _coordinates(v)...) : @inbounds d.table[slot]
end
# Kept out of line and given bare integers, so that in the usual case the name stays in registers.
@noinline function _lookup_outside(codes::Dict{V, Int}, d::DenseIndex, xs::Vararg{Int, N}) where {V, N}
    return d.active ? 0 : get(codes, _from_coordinates(V, xs), 0)
end
# a value of another type can still be `isequal` to a name
function _lookup(codes::Dict{V, Int}, d::DenseIndex, v) where {V <: DenseName}
    d.active || return get(codes, v, 0)
    name = _as_name(V, v)
    return isnothing(name) ? 0 : _lookup(codes, d, name)
end

_as_name(::Type, v) = nothing
function _as_name(::Type{Int}, v::Number)
    (isinteger(v) && typemin(Int) <= real(v) <= typemax(Int)) || return nothing
    x = Int(v)
    return isequal(x, v) ? x : nothing          # tells -0.0 from 0
end
function _as_name(::Type{NTuple{N, Int}}, v::NTuple{N, Any}) where {N}
    xs = map(x -> _as_name(Int, x), v)
    return any(isnothing, xs) ? nothing : NTuple{N, Int}(xs)
end

# Record the name just added to `names`. One outside the box stretches it, or switches to the
# dictionary if the names have become too sparse. The table is tried again once enough vertices
# have been added for that to cost little per vertex.
function _index_add!(codes::Dict, d::DenseIndex, names)
    name, i = last(names), length(names)
    if d.active
        slot = _dense_slot(d, _coordinates(name))
        if slot != 0
            @inbounds d.table[slot] = i
        elseif !_stretch!(d, names, _pad(_coordinates(name)))
            _disable_dense!(d, i)
            _fill_codes!(codes, names)
        end
    else
        codes[name] = i
        (d.countdown -= 1) <= 0 && _index!(codes, d, names)
    end
    return nothing
end

# Stretch the box to hold `x`, doubling it along each direction of growth so that a graph built
# one vertex at a time is tabulated only O(log n) times.
@noinline function _stretch!(d::DenseIndex, names, x::NTuple{4, Int})
    lo, hi = d.lo, d.lo .+ (d.dims .- 1)
    # Clip the doubled box to representable coordinates before testing its volume.
    roomy_lo = map(lo, hi, x) do l, h, y
        y >= l && return l
        return Int(max(typemin(Int), 2 * widen(y) - h - 1))
    end
    roomy_hi = map(lo, hi, x) do l, h, y
        y <= h && return h
        return Int(min(typemax(Int), 2 * widen(y) - l + 1))
    end
    return _fill_dense!(d, names, roomy_lo, roomy_hi) || _fill_dense!(d, names, min.(lo, x), max.(hi, x))
end

# Record that `name` now has code `i`, or with `i = 0` that it has left the graph.
function _index_set!(codes::Dict, d::DenseIndex, name, i::Int)
    if d.active
        d.table[_write_slot(d, _coordinates(name))] = i
    elseif i == 0
        delete!(codes, name)
    else
        codes[name] = i
    end
    return nothing
end
