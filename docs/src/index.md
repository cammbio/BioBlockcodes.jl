```@meta
CurrentModule = BioBlockcodes
```

# Tutorial

First of all, load the required packages:

```jldoctest is_circular_tutorial
julia> using BioBlockcodes, BioSequences
```

`BioSequences` provides the `dna"..."` string macro that produces `LongDNA` values which are required later.

## Testing a codon set for circularity with `is_circular`

This tutorial walks you through `is_circular(codons::Vector{LongDNA})`, the
convenience method that answers a single question: *do the given codons form a
circular code?*

### Background

A set of codons (words of length 3 over the DNA alphabet) is a **circular code**
if every sequence written on a circle can be decoded into codons in only one way,
regardless of where you start reading. Circular codes are of interest in
theoretical biology because they allow the reading frame to be retrieved locally,
without a start signal.

`BioBlockcodes` decides circularity with a graph criterion: it builds the
*codon graph* of the set (vertices are the mononucleotides and dinucleotides
occurring in the codons, and each codon `N1N2N3` contributes the edges
`N1 -> N2N3` and `N1N2 -> N3`) and checks that this directed graph contains no
cycle. A codon set is circular **if and only if** its codon graph is acyclic.

### The two methods of `is_circular`

`is_circular` is defined for two argument types:

  - [`is_circular(cgd::CodonGraphData)`](@ref) works on a codon graph you have
    already constructed.
  - `is_circular(codons::Vector{LongDNA})` takes the raw codon set, builds the
    [`CodonGraphData`](@ref) for you, and forwards to the method above.

Use the vector method when you just want a yes/no answer and do not need the
graph object for anything else.


### Build a codon set

A codon set is simply a vector of DNA sequences in which every sequence has length 3:

```jldoctest is_circular_tutorial
julia> codon_set = [dna"AAC", dna"GTT"]
2-element Vector{LongSequence{DNAAlphabet{4}}}:
 AAC
 GTT
```

You can also build the vector from strings, which is handy for longer sets:

```jldoctest is_circular_tutorial
julia> LongDNA{4}.(["AAC", "GTT"])
2-element Vector{LongSequence{DNAAlphabet{4}}}:
 AAC
 GTT
```

### Call `is_circular`

```jldoctest is_circular_tutorial
julia> is_circular(codon_set)
true
```

The codon graph of `{AAC, GTT}` has no directed cycle, so the set is a circular
code.

### A non-circular example

The set `{AGA, AAG, GAA}` consists of the three cyclic permutations of the same
pattern. Its codon graph contains a cycle, so it is **not** a circular code:

```jldoctest is_circular_tutorial
julia> is_circular([dna"AGA", dna"AAG", dna"GAA"])
false
```

### Relationship to the `CodonGraphData` method

The following two calls are equivalent; the vector method just spares you the
explicit construction step:

```jldoctest is_circular_tutorial
julia> is_circular([dna"AAC", dna"GTT"])
true

julia> cgd = CodonGraphData([dna"AAC", dna"GTT"]);

julia> is_circular(cgd)
true
```

Reach for the `CodonGraphData` method when you also need to run other checks on
the same set (for example [`is_c3`](@ref), [`is_comma_free`](@ref) or
[`is_self_complementary`](@ref)), so the graph is built only once.

### Notes and errors

  - Every codon in `codons` must be a valid length-3 DNA sequence. An invalid
    codon set (wrong length, empty, duplicates, …) raises an `ArgumentError`
    while the `CodonGraphData` is being constructed.
  - The order of the codons in the vector does not affect the result.
  - `is_circular` tests circularity only. Stronger properties such as
    comma-freeness or the C3 property have their own predicates.

## Testing a codon set for the C3 property with `is_c3`

This section covers `is_c3(codons::Vector{LongDNA})`, which decides whether a
codon set is a *C3 code*. The setup and codon-set construction from the
`is_circular` section above carry over unchanged; only the property being tested
is new.

### Background

A codon set is **C3** if the set itself *and* both of its reading-frame shifts
are circular. The two frame shifts are obtained by rotating every codon
`N1N2N3` cyclically by one and by two positions; `is_c3` builds the codon graph
for each of the three sets and checks that none of them contains a cycle.

C3 sits strictly between the two other predicates in this tutorial: every C3 code
is [`is_circular`](@ref), and every [`is_strong_c3`](@ref) code is C3, but
neither implication reverses.

### The two methods of `is_c3`

As with `is_circular`, the predicate is defined for both argument types:

  - [`is_c3(cgd::CodonGraphData)`](@ref) works on an existing codon graph.
  - `is_c3(codons::Vector{LongDNA})` builds the [`CodonGraphData`](@ref)
    internally and forwards to the method above. Note that the two frame-shifted
    sets get their own graphs regardless of which method you call.

### Checking a codon set

```jldoctest is_circular_tutorial
julia> is_c3([dna"AAC", dna"ATG"])
true
```

`{AAC, ATG}` is circular and stays circular under both frame shifts, so it is a
C3 code.

### Circular but not C3

Circularity of the set alone is not enough. `{AAC, CCA}` is circular, but one of
its frame shifts is not, so it fails the C3 test:

```jldoctest is_circular_tutorial
julia> is_circular([dna"AAC", dna"CCA"])
true

julia> is_c3([dna"AAC", dna"CCA"])
false
```

### Relationship to the `CodonGraphData` method

The two calls below are equivalent; pass a `CodonGraphData` when you want to run
several checks on the same set without rebuilding its graph:

```jldoctest is_circular_tutorial
julia> is_c3([dna"AAC", dna"ATG"])
true

julia> cgd = CodonGraphData([dna"AAC", dna"ATG"]);

julia> is_c3(cgd)
true
```

### Notes and errors

  - An invalid codon set raises an `ArgumentError` while the `CodonGraphData` is
    being constructed, exactly as for `is_circular`.
  - The order of the codons does not affect the result.
  - A `false` result does not say which frame is to blame; call
    [`is_circular`](@ref) on the set to see whether circularity already fails or
    only one of the shifts does.

## Testing a codon set for the strong C3 property with `is_strong_c3`

This section covers `is_strong_c3(codons::Vector{LongDNA})`, which decides
whether a codon set is a *strong comma-free C3 code*. The setup and codon-set
construction from the `is_circular` section above carry over unchanged; only the
property being tested is new.

### Background

The relevant properties form a hierarchy, each one strictly stronger than the
one before:

  1. **circular** – the codon graph is acyclic (see the previous section).
  2. **C3** – the code *and* both of its frame shifts (obtained by cyclically
     shifting every codon one and two positions to the left) are circular. This
     is what [`is_c3`](@ref) checks.
  3. **strong C3** – the code is C3 *and* its *expanded* codon graph contains no
     cycle longer than length 2. The expanded graph adds, for every codon
     `N1N2N3`, the vertices `N2` and `N3N1` together with the two edges
     `N2 -> N3N1` and `N3N1 -> N2`.

So `is_strong_c3(codons)` returns `true` only for sets that already pass
`is_circular` and `is_c3`.

### The two methods of `is_strong_c3`

Like `is_circular`, the predicate is defined for both argument types:

  - [`is_strong_c3(cgd::CodonGraphData)`](@ref) works on an existing codon graph.
  - `is_strong_c3(codons::Vector{LongDNA})` builds the [`CodonGraphData`](@ref)
    internally and forwards to the method above.

### Checking a codon set

```jldoctest is_circular_tutorial
julia> is_strong_c3([dna"GGA", dna"TAA"])
true
```

The set `{GGA, TAA}` is circular, stays circular under both frame shifts, and its
expanded graph has only length-2 cycles, so it is strong C3.

### C3 but not strong C3

Passing `is_c3` is necessary but not sufficient. The set `{AAC, ACC}` is C3, yet
its expanded graph contains a longer cycle, so it fails the strong C3 test:

```jldoctest is_circular_tutorial
julia> is_c3([dna"AAC", dna"ACC"])
true

julia> is_strong_c3([dna"AAC", dna"ACC"])
false
```

### A codon set that fails outright

`{AGA, AAG, CTG, TGA, TTC}` is not even circular, so every stronger property
fails as well:

```jldoctest is_circular_tutorial
julia> is_strong_c3([dna"AGA", dna"AAG", dna"CTG", dna"TGA", dna"TTC"])
false
```

### Relationship to the `CodonGraphData` method

As with `is_circular`, the two calls below are equivalent; pass a
`CodonGraphData` when you want to run several checks on the same set without
rebuilding the graph each time:

```jldoctest is_circular_tutorial
julia> is_strong_c3([dna"GGA", dna"TAA"])
true

julia> cgd = CodonGraphData([dna"GGA", dna"TAA"]);

julia> is_strong_c3(cgd)
true
```

### Notes and errors

  - An invalid codon set raises an `ArgumentError` while the `CodonGraphData` is
    being constructed, exactly as for `is_circular`.
  - The order of the codons does not affect the result.
  - `is_strong_c3` returning `false` tells you the set is not strong C3, but not
    which weaker property it still satisfies; call [`is_c3`](@ref) or
    [`is_circular`](@ref) to locate the set in the hierarchy.

## Explaining why a property fails

The predicates above answer yes or no. The functions in this section also say
*why* a codon set lacks a property, which helps when checking results by hand.

### 1-circularity with `is_1_circular`

A codon set is *1-circular* if no two of its codons are cyclic shifts of each
other, that is, every cyclic equivalence class contains at most one codon of the
set. Every circular codon set is 1-circular.

```jldoctest is_circular_tutorial
julia> is_1_circular([dna"AAC", dna"ACA"])
false
```

### The edges of the expanded graph with `get_edge_types`

[`get_edge_types`](@ref) returns the edges of the codon graph (E1) and the
additional edges of the expanded graph (E2) as pairs of vertex labels. For a
codon `N1N2N3`, the E1 edges are `N1 -> N2N3` and `N1N2 -> N3`, the E2 edges are
`N2 -> N3N1` and `N3N1 -> N2`.

```jldoctest is_circular_tutorial
julia> e1, e2 = get_edge_types([dna"AAC", dna"ACC"]);

julia> sort(collect(e1))
4-element Vector{Tuple{String, String}}:
 ("A", "AC")
 ("A", "CC")
 ("AA", "C")
 ("AC", "C")

julia> sort(collect(e2))
4-element Vector{Tuple{String, String}}:
 ("A", "CA")
 ("C", "CA")
 ("CA", "A")
 ("CA", "C")
```

### A shortest forbidden cycle with `get_shortest_forbidden_cycle`

Every edge joins a mononucleotide and a dinucleotide, so a cycle longer than 2
in the expanded graph has length at least 4. [`get_shortest_forbidden_cycle`](@ref)
returns a shortest such cycle as a list of vertex labels, starting at a
mononucleotide. For the set `{AAC, ACC}` from the section above:

```jldoctest is_circular_tutorial
julia> get_shortest_forbidden_cycle([dna"AAC", dna"ACC"])
4-element Vector{String}:
 "A"
 "AC"
 "C"
 "CA"
```

The cycle `A -> AC -> C -> CA -> A` uses the E1 edges of `AAC` and `ACC` and the
E2 edges `C -> CA` of `ACC` and `CA -> A` of `AAC`. For a strong C3 set the
result is empty.

### A minimal obstruction with `get_minimal_obstruction`

[`get_minimal_obstruction`](@ref) returns a subset that is not strong C3, while
removing any single codon from it gives a strong C3 set. Codons are removed one
after another, so the result is minimal, but not necessarily the smallest such
subset. For a strong C3 set the result is empty.

```jldoctest is_circular_tutorial
julia> get_minimal_obstruction([dna"AAC", dna"ACC", dna"GGA"])
2-element Vector{LongSequence{DNAAlphabet{4}}}:
 AAC
 ACC
```

### All reasons at once with `get_property_witnesses`

[`get_property_witnesses`](@ref) collects a witness for every property the set
lacks: a cycle in the codon graph (not circular), a codon read in a shifted
frame (not comma-free), a frame shift whose codon graph has a cycle (not C3),
two codons that are cyclic shifts of each other (not 1-circular), the codons
whose anticodon is missing (not self-complementary), and a shortest forbidden
cycle with a minimal obstruction (not strong C3). A field is `nothing` or empty
if the property holds.

```jldoctest is_circular_tutorial
julia> w = get_property_witnesses([dna"AAC", dna"CCA"]);

julia> w.shift_witness
(shift = 1, codon_set = ["ACA", "CAC"], cycle = ["A", "CA", "C", "AC"])
```

`{AAC, CCA}` is circular, but shifting every codon one position to the left
gives `{ACA, CAC}`, whose codon graph contains the cycle
`A -> CA -> C -> AC -> A`. So `{AAC, CCA}` is not C3.

## Plotting graphs

The codon graph behind every predicate in the previous sections can be drawn.
The plotting functions live in the package extension `BioBlockcodesGraphMakie`,
so they only become available once a [Makie](https://docs.makie.org) backend and
`GraphMakie` have been loaded. Codon sets and `CodonGraphData` are built exactly
as before.

### Loading the extension

`BioBlockcodesGraphMakie` is a *weak-dependency* extension. Its trigger packages
are `CairoMakie`, `GraphMakie` and `NetworkLayout`; loading them next to
`BioBlockcodes` activates the extension automatically:

```@example plotting
using BioBlockcodes, BioSequences
using CairoMakie, GraphMakie
CairoMakie.activate!(type = "png") # hide
nothing # hide
```

Until the extension is active, `plot_codon_graph` is only an empty function stub
and calling it throws a `MethodError`. Use `CairoMakie` for writing image files
and, for example, `GLMakie` for an interactive window; the plotting code itself
is backend-agnostic.

### Plotting a single codon graph with `plot_codon_graph`

`plot_codon_graph(cgd::CodonGraphData; fig_size = (600, 400), spring = 100)`
takes a [`CodonGraphData`](@ref) and returns a `Makie.Figure` with the directed
codon graph laid out by a spring (force-directed) algorithm. Vertices are
labelled with the mononucleotides and dinucleotides of the codon graph; edges
carry arrow heads showing their direction.

```@example plotting
codon_set = [dna"CAA", dna"GTC"]
cgd = CodonGraphData(codon_set)
fig = plot_codon_graph(cgd)
```

The function returns the figure rather than displaying it, so you decide what to
do with it — `save("codon_graph.png", fig)` to write a file, `display(fig)` to
show it, or embed it in a larger layout.

### Adjusting size and layout

Two keyword arguments control the output:

  - `fig_size::Tuple{Int, Int}` – width and height of the figure in pixels.
  - `spring::Real` – the `C` parameter of the spring layout. Larger values push
    the vertices further apart, which helps with dense graphs; smaller values
    make the drawing more compact.

```@example plotting
plot_codon_graph(cgd; fig_size = (900, 600), spring = 200)
```

Because the layout is force-directed and seeded randomly, successive calls can
produce slightly different arrangements of the same graph.

### Adding a title

`plot_codon_graph` uses the `graph_title` field of the `CodonGraphData` as the
axis title. Set it when constructing the graph:

```@example plotting
cgd_titled = CodonGraphData([dna"CAA", dna"GTC"]; graph_title = "X = {CAA, GTC}")
plot_codon_graph(cgd_titled)
```

### Fixed positions, edge types and a highlighted cycle

Further keyword arguments help to compare graphs and to show why a codon set is
not strong C3:

  - `layout = :circle` – all 20 possible vertices get a fixed place on a circle,
    so a vertex is at the same position for every codon set.
  - `edge_types = get_edge_types(codon_set)` – E1 edges in blue, edges that are
    only E2 in orange, mononucleotides and dinucleotides in different colours.
    `show_e1 = false` or `show_e2 = false` hides one kind of edge.
  - `highlight` – the vertex labels of a cycle, for example from
    [`get_shortest_forbidden_cycle`](@ref), drawn in red.
  - `show_unused = true` – with `layout = :circle`, the vertices that do not
    occur in the graph are drawn as dashed circles.
  - `background` – for example `:transparent` for a page with a dark theme.

```@example plotting
codon_set_4 = [dna"ACA", dna"TGT", dna"AGA", dna"TCT"]
cgd_expanded = CodonGraphData(codon_set_4)
_expand_graph!(cgd_expanded)
plot_codon_graph(cgd_expanded; layout = :circle, edge_types = get_edge_types(codon_set_4),
                 highlight = get_shortest_forbidden_cycle(codon_set_4), show_unused = true)
```

Without these keyword arguments, `plot_codon_graph` draws the same picture as
before.

### Plotting several graphs side by side

`plot_multiple_codon_graphs(cgd_list::Vector{CodonGraphData}; fig_title = nothing,
fig_size = (1800, 900))` arranges a list of codon graphs in a grid (the number of
columns is chosen from the number of graphs) and returns one `Figure`. Pass
`fig_title` for a caption above the whole grid:

```@example plotting
cgd_list = [
    CodonGraphData([dna"ATA", dna"GGA"]; graph_title = "set 1"),
    CodonGraphData([dna"TTC", dna"GCA"]; graph_title = "set 2"),
]
plot_multiple_codon_graphs(cgd_list; fig_title = "Two codon graphs")
```

### Notes

  - Both functions take `CodonGraphData`, not a raw codon vector; build the graph
    first with [`CodonGraphData`](@ref).
  - An invalid `CodonGraphData`, an empty `cgd_list`, or invalid entries in it
    raise an `ArgumentError`.
  - The extension is optional: `BioBlockcodes` itself has no dependency on Makie,
    so scripts that only test codon properties stay lightweight.

# API 

```@index
```

```@autodocs
Modules = [BioBlockcodes]
```
