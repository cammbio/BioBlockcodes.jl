"""
    $(TYPEDSIGNATURES)

Checks whether a codon set is 1-circular, i.e. whether each cyclic equivalence class contains at most
one codon of the set.

# Arguments

  - `codon_set::Vector{LongDNA}`: Codon set to check.

# Returns

  - `Bool`: `true` if `codon_set` is 1-circular, otherwise `false`.

# Throws

  - `ArgumentError`: If `codon_set` is invalid.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> is_1_circular([dna"AAC", dna"ACA"])
false

julia> is_1_circular([dna"ACA", dna"TGT"])
true
```
"""
function is_1_circular(codon_set::Vector{T}) where {T <: LongDNA}
    # validate codon_set
    _validate_codon_set(codon_set)

    # one representative per cyclic equivalence class
    classes = [minimum(string(left_shift_codon(codon, k)) for k in 0:2) for codon in codon_set]
    return allunique(classes)
end


"""
    $(TYPEDSIGNATURES)

Returns the edges of the codon graph (E1) and the additional edges of the extended graph (E2) as
vertex labels. An edge that belongs to both kinds is contained in both sets.

# Arguments

  - `codon_set::Vector{LongDNA}`: Codon set.

# Returns

  - `Tuple{Set{Tuple{String, String}}, Set{Tuple{String, String}}}`: The E1 edges and the E2 edges.

# Throws

  - `ArgumentError`: If `codon_set` is invalid.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> e1, e2 = get_edge_types([dna"ACG"]);

julia> sort(collect(e1))
2-element Vector{Tuple{String, String}}:
 ("A", "CG")
 ("AC", "G")

julia> sort(collect(e2))
2-element Vector{Tuple{String, String}}:
 ("C", "GA")
 ("GA", "C")
```
"""
function get_edge_types(codon_set::Vector{T}) where {T <: LongDNA}
    # validate codon_set
    _validate_codon_set(codon_set)

    e1 = Set(CodonGraphData(codon_set).edge_labels)
    e2 = Set{Tuple{String, String}}()
    for codon in codon_set
        n2 = string(codon[2])
        n3n1 = string(codon[3], codon[1])
        push!(e2, (n2, n3n1), (n3n1, n2))
    end
    return e1, e2
end


"""
    $(TYPEDSIGNATURES)

Finds a shortest cycle of length at least 4 in the extended codon graph. Such a cycle is the reason why
a 1-circular codon set is not strong C3. The cycle starts at a single nucleotide if possible.

# Arguments

  - `codon_set::Vector{LongDNA}`: Codon set.

# Returns

  - `Vector{String}`: Vertex labels of the cycle in order, empty if there is no such cycle.

# Throws

  - `ArgumentError`: If `codon_set` is invalid.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> get_shortest_forbidden_cycle([dna"ACA", dna"TGT", dna"AGA", dna"TCT"])
4-element Vector{String}:
 "C"
 "AA"
 "G"
 "TT"

julia> get_shortest_forbidden_cycle([dna"ATC", dna"GGA", dna"CTT"])
String[]
```
"""
function get_shortest_forbidden_cycle(codon_set::Vector{T}) where {T <: LongDNA}
    # validate codon_set
    _validate_codon_set(codon_set)

    cgd = CodonGraphData(codon_set)
    _expand_graph!(cgd)
    return _cycle_labels(cgd, _get_shortest_cycle(cgd.graph, 4))
end


"""
    $(TYPEDSIGNATURES)

Finds a minimal obstruction in a codon set that is not strong C3: a subset that is not strong C3, while
removing any single codon from it gives a strong C3 codon set. Codons are removed one after another as
long as the rest is not strong C3. The result is minimal, but not necessarily the smallest such subset.

# Arguments

  - `codon_set::Vector{LongDNA}`: Codon set.

# Returns

  - `Vector{LongDNA}`: A minimal obstruction, empty if `codon_set` is strong C3.

# Throws

  - `ArgumentError`: If `codon_set` is invalid.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> get_minimal_obstruction([dna"ATG", dna"ACG", dna"TTC", dna"TCC"])
2-element Vector{LongSequence{DNAAlphabet{4}}}:
 TTC
 TCC
```
"""
function get_minimal_obstruction(codon_set::Vector{T}) where {T <: LongDNA}
    # validate codon_set
    _validate_codon_set(codon_set)

    is_strong_c3(codon_set) && return T[]
    obstruction = copy(codon_set)
    for codon in codon_set
        rest = filter(!=(codon), obstruction)
        if !isempty(rest) && !is_strong_c3(rest)
            obstruction = rest
        end
    end
    return obstruction
end


"""
    $(TYPEDSIGNATURES)

Collects for each property that a codon set lacks a witness that explains why. A field is `nothing`
or empty if the property holds.

  - `g_cycle`: a shortest cycle in the codon graph, so the set is not circular.
  - `comma_witness`: codons `x`, `y` and a codon `z` of the set that appears in `xy` starting at
    position `k` (2 or 3), so the set is not comma-free.
  - `shift_witness`: the shift `s` (1 or 2) and the shifted codon set whose codon graph has the cycle
    `cycle`, so the set is not C3 although it is circular.
  - `shifted_pair`: two codons of the set that are cyclic shifts of each other, so it is not 1-circular.
  - `missing_anticodons`: codons whose anticodon is not in the set, so it is not self-complementary.
  - `forbidden_cycle`: a shortest cycle of length at least 4 in the extended graph.
  - `minimal_obstruction`: a minimal obstruction (see `get_minimal_obstruction`).

# Arguments

  - `codon_set::Vector{LongDNA}`: Codon set.

# Returns

  - `NamedTuple`: The witnesses described above.

# Throws

  - `ArgumentError`: If `codon_set` is invalid.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> w = get_property_witnesses([dna"ACA", dna"CAG"]);

julia> w.comma_witness
("ACA", "CAG", "ACA", 3)
```
"""
function get_property_witnesses(codon_set::Vector{T}) where {T <: LongDNA}
    # validate codon_set
    _validate_codon_set(codon_set)

    codons = string.(codon_set)
    cgd = CodonGraphData(codon_set)
    g_cycle = _cycle_labels(cgd, _get_shortest_cycle(cgd.graph, 2))

    # C3: only interesting if the set itself is circular
    shift_witness = nothing
    if isempty(g_cycle)
        for shift in 1:2
            shifted = left_shift_codon_set(LongDNA{4}.(codon_set), shift)
            shifted_cgd = CodonGraphData(shifted)
            cycle = _cycle_labels(shifted_cgd, _get_shortest_cycle(shifted_cgd.graph, 2))
            if !isempty(cycle)
                shift_witness = (shift = shift, codon_set = string.(shifted), cycle = cycle)
                break
            end
        end
    end

    anticodons = string.(get_comp_rev_codon_set(codon_set))
    return (
        g_cycle = g_cycle,
        comma_witness = _get_comma_witness(codons),
        shift_witness = shift_witness,
        shifted_pair = _get_shifted_pair(codons),
        missing_anticodons = [(c, a) for (c, a) in zip(codons, anticodons) if !(a in codons)],
        forbidden_cycle = get_shortest_forbidden_cycle(codon_set),
        minimal_obstruction = get_minimal_obstruction(codon_set),
    )
end


# shortest simple cycle with at least min_length edges as vertex indices, empty if there is none
# (depth-first search from every vertex, a cycle is only found from its smallest vertex)
function _get_shortest_cycle(graph::SimpleDiGraph, min_length::Int)
    best = Int[]
    function dfs(start::Int, path::Vector{Int})
        !isempty(best) && length(path) >= length(best) && return
        for w in sort(outneighbors(graph, path[end]))
            if w == start && length(path) >= min_length
                if isempty(best) || length(path) < length(best)
                    best = copy(path)
                end
            elseif w > start && !(w in path)
                push!(path, w)
                dfs(start, path)
                pop!(path)
            end
        end
    end
    for start in vertices(graph)
        dfs(start, [start])
    end
    return best
end


# vertex labels of a cycle, starting at a single nucleotide if possible
function _cycle_labels(cgd::CodonGraphData, cycle::Vector{Int})
    labels = [cgd.vert_labels[i] for i in cycle]
    k = findfirst(label -> length(label) == 1, labels)
    return k === nothing ? labels : vcat(labels[k:end], labels[1:(k - 1)])
end


# codons x, y and a codon z of the set that appears in xy at position k (2 or 3), nothing if comma-free
function _get_comma_witness(codons::Vector{String})
    for x in codons, y in codons, k in 2:3
        z = (x * y)[k:(k + 2)]
        z in codons && return (x, y, z, k)
    end
    return nothing
end


# two codons of the set that are cyclic shifts of each other, nothing if 1-circular
function _get_shifted_pair(codons::Vector{String})
    for (i, x) in enumerate(codons), y in codons[(i + 1):end]
        y in (x[2:3] * x[1:1], x[3:3] * x[1:2]) && return (x, y)
    end
    return nothing
end
