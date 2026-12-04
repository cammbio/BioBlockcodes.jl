# determine number of columns for grid layout based on amount of graphs
function _get_col_count(graph_count::Int)
    # do not allow 0 or negative graph count
    if graph_count <= 0
        throw(ArgumentError("graph_count must be a positive integer."))
    end

    col_count = max(1, ceil(Int, sqrt(graph_count)))
    return col_count
end


"""
    plot_codon_graph(cgd::CodonGraphData; fig_size::Tuple{Int, Int} = (1800, 900)) -> Figure

Creates a single visualization of a codon graph in a Figure.

# Arguments

  - `cgd::CodonGraphData`: Codon graph to plot.

# Keyword Arguments

  - `fig_size::Tuple{Int, Int}=(1800, 900)`: Size of the generated figure in pixels.
  - `spring=100`: Parameter of the spring layout.
  - `layout::Symbol=:spring`: `:spring` or `:circle`. With `:circle`, all 20 possible vertices have a fixed
    position on a circle, so graphs of different codon sets can be compared directly.
  - `edge_types=nothing`: The E1 and E2 edges from `get_edge_types`. If given, E1 edges are drawn in blue,
    edges that are only E2 in orange, nucleotides and dinucleotides in different colours.
  - `highlight::Vector{String}=String[]`: Vertex labels of a cycle, e.g. from
    `get_shortest_forbidden_cycle`, drawn in red.
  - `show_e1::Bool=true`, `show_e2::Bool=true`: Hide the E1 or E2 edges (needs `edge_types`). Highlighted
    edges are always shown.
  - `background=:white`: Background colour of figure and axis, e.g. `:transparent` for a page with a dark
    theme.
  - `show_unused::Bool=false`: With `layout = :circle`, also mark the positions of the dinucleotides and
    nucleotides that do not occur in the graph (dashed circles).

# Returns

  - `Figure`: Makie figure containing the plotted graph.

# Throws

  - `ArgumentError`: If `cgd` is invalid or `layout` is unknown.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> codon_set = [dna"CAA", dna"GTC"];

julia> cgd = CodonGraphData(codon_set);

julia> fig = plot_codon_graph(cgd);

julia> typeof(fig)
Makie.Figure

julia> codon_set = [dna"ACA", dna"TGT", dna"AGA", dna"TCT"];

julia> cgd = CodonGraphData(codon_set);

julia> _expand_graph!(cgd);

julia> fig = plot_codon_graph(
           cgd;
           layout = :circle,
           edge_types = get_edge_types(codon_set),
           highlight = get_shortest_forbidden_cycle(codon_set),
       );

julia> typeof(fig)
Makie.Figure
```
"""
function plot_codon_graph(
    cgd::CodonGraphData;
    fig_size::Tuple{Int, Int} = (600, 400),
    spring = 100,
    layout::Symbol = :spring,
    edge_types::Union{Nothing, Tuple{Set{Tuple{String, String}}, Set{Tuple{String, String}}}} = nothing,
    highlight::Vector{String} = String[],
    show_e1::Bool = true,
    show_e2::Bool = true,
    background = :white,
    show_unused::Bool = false,
)
    layout in (:spring, :circle) || throw(ArgumentError("layout must be :spring or :circle, got :$layout."))
    # without options: the original plot
    if layout == :spring && edge_types === nothing && isempty(highlight) && background == :white
        return _plot_codon_graph_plain(cgd; fig_size, spring)
    end
    return _plot_codon_graph_styled(
        cgd;
        fig_size,
        spring,
        layout,
        edge_types,
        highlight,
        show_e1,
        show_e2,
        background,
        show_unused,
    )
end


function _plot_codon_graph_plain(cgd::CodonGraphData; fig_size::Tuple{Int,Int}=(600, 400), spring=100)
    # create plot figure
    fig = Figure(size=fig_size)
    ax = Axis(
        fig[1, 1];
        xgridvisible=false,
        ygridvisible=false,
        xticksvisible=false,
        yticksvisible=false,
        xticklabelsvisible=false,
        yticklabelsvisible=false,
    )
    hidespines!(ax) # remove axis spines
    ax.title = cgd.graph_title
    graphplot!(
        ax,
        cgd.graph;
        layout=NetworkLayout.Spring(C=spring),
        nlabels=cgd.vert_labels,
        nlabels_color=:black,
        nlabels_size=28,
        nlabels_offset=Point2f(0, 0),
        nlabels_align=(:center, :center),
        node_color=:lightgrey,
        node_size=50,
        arrow_shift=:end,
        arrow_size=15,
        edge_width=2,
        edge_curvature=0.9,
    )

    return fig
end


# colours of the styled plot: E1 and E2 edges, highlighted cycle, nucleotides and dinucleotides
const _E1_COLOR = Makie.to_color("#4dabf7")
const _E2_COLOR = Makie.to_color("#ffa94d")
const _CYCLE_COLOR = Makie.to_color("#ff5c5c")
const _BASE_COLOR = Makie.to_color("#ffe08a")
const _DINUC_COLOR = Makie.to_color("#b9d6fb")
const _NO_COLOR = Makie.RGBAf(0, 0, 0, 0)

# all 20 possible vertices in the order A, AA, AC, AG, AT, C, CA, ..., T, ..., TT
const _ALL_LABELS = vcat([[string(b); [string(b, d) for d in "ACGT"]] for b in "ACGT"]...)


# fixed position of a vertex label on the unit circle, starting at the top and going clockwise
function _circle_position(label::String)
    i = findfirst(==(label), _ALL_LABELS)
    i === nothing && throw(ArgumentError("unknown vertex label \"$label\"."))
    angle = pi / 2 - 2pi * (i - 1) / length(_ALL_LABELS)
    return Point2f(cos(angle), sin(angle))
end


function _plot_codon_graph_styled(
    cgd::CodonGraphData;
    fig_size::Tuple{Int, Int},
    spring,
    layout::Symbol,
    edge_types,
    highlight::Vector{String},
    show_e1::Bool,
    show_e2::Bool,
    background,
    show_unused::Bool,
)
    fig = Figure(size = fig_size, backgroundcolor = background)
    ax = Axis(
        fig[1, 1];
        backgroundcolor = background,
        xgridvisible = false,
        ygridvisible = false,
        xticksvisible = false,
        yticksvisible = false,
        xticklabelsvisible = false,
        yticklabelsvisible = false,
    )
    hidespines!(ax) # remove axis spines
    ax.title = cgd.graph_title

    labels = cgd.vert_labels
    # edge labels in the order of edges(cgd.graph), Graphs is a dependency of BioBlockcodes
    graphs = BioBlockcodes.Graphs
    edge_labels = [(labels[graphs.src(e)], labels[graphs.dst(e)]) for e in graphs.edges(cgd.graph)]
    cycle_edges = Set((highlight[i], highlight[mod1(i + 1, length(highlight))]) for i in eachindex(highlight))
    edge_color = map(edge_labels) do e
        e in cycle_edges && return _CYCLE_COLOR
        edge_types === nothing && return Makie.to_color(:black)
        is_e1 = e in edge_types[1]
        ((is_e1 && !show_e1) || (!is_e1 && !show_e2)) && return _NO_COLOR
        return is_e1 ? _E1_COLOR : _E2_COLOR
    end
    edge_width = [e in cycle_edges ? 4.0 : 2.0 for e in edge_labels]
    node_color =
        edge_types === nothing ? :lightgrey : [length(l) == 1 ? _BASE_COLOR : _DINUC_COLOR for l in labels]

    # positions of vertices that do not occur, as dashed circles (only with fixed positions)
    if show_unused && layout == :circle
        for label in setdiff(_ALL_LABELS, labels)
            pos = _circle_position(label)
            poly!(ax, Circle(pos, 0.07f0); color = _NO_COLOR, strokecolor = (:gray, 0.7), strokewidth = 1,
                  linestyle = :dash)
            text!(ax, pos; text = label, align = (:center, :center), fontsize = 12, color = (:gray, 0.9))
        end
    end

    graphplot!(
        ax,
        cgd.graph;
        layout = layout == :circle ? [_circle_position(l) for l in labels] : NetworkLayout.Spring(C = spring),
        nlabels = labels,
        nlabels_color = edge_types === nothing ? :black : Makie.to_color("#1d2128"),
        nlabels_size = layout == :circle ? 16 : 28,
        nlabels_offset = Point2f(0, 0),
        nlabels_align = (:center, :center),
        node_color = node_color,
        node_size = layout == :circle ? 34 : 50,
        edge_color = edge_color,
        edge_width = edge_width,
        arrow_shift = :end,
        arrow_size = 15,
    )
    if layout == :circle
        ax.aspect = DataAspect()
        limits!(ax, -1.2, 1.2, -1.2, 1.2)
    end

    return fig
end

"""
    plot_multiple_codon_graphs(cgd_list::Vector{CodonGraphData}; fig_title::Union{String, Nothing}=nothing, fig_size::Tuple{Int, Int}=(1800, 900)) -> Figure

Creates a grid visualization of multiple codon graphs in a Figure.

# Arguments

  - `cgd_list::Vector{CodonGraphData}`: List of codon graphs to plot.

# Keyword Arguments

  - `fig_title::Union{String, Nothing}=nothing`: Optional global title above the grid.
  - `fig_size::Tuple{Int, Int}=(1800, 900)`: Size of the generated figure in pixels.

# Returns

  - `Figure`: Makie figure containing all plotted graphs.

# Throws

  - `ArgumentError`: If `cgd_list` is empty or contains invalid entries.

# Examples

```jldoctest
julia> using BioBlockcodes, BioSequences

julia> codon_set_1 = [dna"ATA", dna"GGA"];

julia> codon_set_2 = [dna"TTC", dna"GCA"];

julia> cgd_1 = CodonGraphData(codon_set_1);

julia> cgd_2 = CodonGraphData(codon_set_2);

julia> cgd_list = [cgd_1, cgd_2];

julia> fig = plot_multiple_codon_graphs(cgd_list);

julia> typeof(fig)
Makie.Figure
```
"""
function plot_multiple_codon_graphs(
    cgd_list::Vector{CodonGraphData{T}};
    fig_title::Union{String,Nothing}=nothing,
    fig_size::Tuple{Int,Int}=(1800, 900)
) where {T <: LongDNA}
    # do not allow empty cgd_list
    isempty(cgd_list) && throw(ArgumentError("cgd_list is empty."))
    # validate cgd objects
    BioBlockcodes._validate_cgd.(cgd_list)

    # get number of columns for grid layout based on amount of graphs
    col_count = _get_col_count(length(cgd_list))
    # einheitliche Titelgröße anhand des längsten Titels schätzen
    max_title_len = maximum(length.(getfield.(cgd_list, :graph_title)))
    title_width = 1800 / col_count
    fontsize_est = title_width / max(max_title_len, 1) / 0.6
    title_size = clamp(fontsize_est, 8, 26)

    # create plot figure with minimal padding
    fig = Figure(size=fig_size, figure_padding=2)
    # set fig_title as label above all graphs if provided
    if fig_title !== nothing && !isempty(fig_title)
        Label(fig[0, 1:col_count], fig_title; fontsize=24)
    end

    # add each graph to figure
    for (idx, cgd) in enumerate(cgd_list)
        quot, rem = divrem(idx - 1, col_count)
        row = quot + 1
        column = rem + 1
        ax = Axis(
            fig[row, column];
            xgridvisible=false,
            ygridvisible=false,
            xticksvisible=false,
            yticksvisible=false,
            xticklabelsvisible=false,
            yticklabelsvisible=false,
        )
        ax.titlesize = title_size
        ax.title = cgd.graph_title
        graphplot!(
            ax,
            cgd.graph;
            layout=NetworkLayout.Spring(C=50.0),
            nlabels=cgd.vert_labels,
            nlabels_color=:black,
            nlabels_size=28,
            nlabels_offset=Point2f(0, 0),
            nlabels_align=(:center, :center),
            node_color=:lightgrey,
            node_size=50,
            arrow_shift=:end,
            arrow_size=15,
            edge_width=2,
            edge_curvature=0.9
        )
    end

    return fig
end
