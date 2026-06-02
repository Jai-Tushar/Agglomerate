# MAT export utilities for agglomerated meshes.
#
# Storage principle:
#
#   Avoid MATLAB cell arrays for large variable-length data.
#
#   A MATLAB cell array such as
#
#       n4e{K} = [z1,z2,z3,...]
#
#   is convenient, but when written through MAT v7.3/HDF5 it can create many
#   tiny HDF5 objects. This can make the file much larger than the actual
#   numerical data.
#
#   Therefore all variable-length integer lists are stored as compressed
#   ragged arrays:
#
#       name_data
#       name_ptr
#
#   with one-based pointer convention:
#
#       item i = name_data[name_ptr[i] : name_ptr[i+1]-1]
#
#   In MATLAB:
#
#       item_i = name_data(name_ptr(i):name_ptr(i+1)-1);
#
#   For example:
#
#       n4e_data = [1,2,3,  3,4,5,6,  6,7,8]
#       n4e_ptr  = [1,4,8,11]
#
#   gives:
#
#       n4e{1} = n4e_data(1:3)
#       n4e{2} = n4e_data(4:7)
#       n4e{3} = n4e_data(8:10)
#
# Parent/fine mesh file:
#
#       c4n
#       n4e_data
#       n4e_ptr
#
# Per-H agglomerated file:
#
#       agglomerated_model
#       macroSkeleton
#
# No metadata is written.
# No patch models are written.
# No expanded Gridap parent topology is written.
# No Gridap parent-edge numbering is written.
#
# In MATLAB, reconstruct parent topology using, for example,
#
#       n4e = ragged_to_cell(n4e_data,n4e_ptr);
#       Trian = Triangulation(c4n,n4e);
#
# and recover parent edges from consecutive parent-node pairs.

# --------------------------------------------------------------------------
# Storage conventions
# --------------------------------------------------------------------------

const _MAT_ID_T = Int32
const _MAT_ORIENTATION_T = Int8


# --------------------------------------------------------------------------
# Public writers
# --------------------------------------------------------------------------

"""
    write_parent_model(filename, model; compress=true)

Write the parent/fine mesh in compact ragged format.

The MAT file contains exactly:

    c4n
    n4e_data
    n4e_ptr

where:

    c4n
        Node-coordinate matrix.

    n4e_data, n4e_ptr
        Compressed ragged representation of the cell-to-node connectivity.

The nodes of parent cell K are recovered in MATLAB by:

    nodes_K = n4e_data(n4e_ptr(K):n4e_ptr(K+1)-1);

To reconstruct the usual MATLAB cell array:

    n4e = ragged_to_cell(n4e_data,n4e_ptr);
"""
function write_parent_model(
    filename::AbstractString,
    model::PolytopalDiscreteModel;
    compress::Bool = true,
)
    matwrite(
        filename,
        _compact_model_to_mat(model);
        compress = compress,
    )

    return filename
end


"""
    write_mesh(filename, agglom, skel; compress=true, include_parent_model=false)

Write the agglomerated model and macro skeleton.

The MAT file contains exactly:

    agglomerated_model
    macroSkeleton

By default, the parent mesh is not included. If `include_parent_model=true`,
the fields

    parent_c4n
    parent_n4e_data
    parent_n4e_ptr

are included inside `agglomerated_model`.

All variable-length lists are stored as compressed ragged arrays.
"""
function write_mesh(
    filename::AbstractString,
    agglom::AgglomerationOutput,
    skel::MacroSkeleton;
    compress::Bool = true,
    include_parent_model::Bool = false,
)
    matwrite(
        filename,
        Dict{String,Any}(
            "agglomerated_model" =>
                _agglomerated_model_to_mat(
                    agglom;
                    include_parent_model = include_parent_model,
                ),
            "macroSkeleton" => _macro_skeleton_to_mat(skel, agglom),
        );
        compress = compress,
    )

    return filename
end


"""
    write_mesh(filename, agglom; kwargs...)

Build the `MacroSkeleton` from `agglom.coarse_model` and write the MAT file.

Keyword arguments:

    boundary_clip::Bool = true
    boundary_clip_factor::Real = 1.0
    compress::Bool = true
    include_parent_model::Bool = false
"""
function write_mesh(
    filename::AbstractString,
    agglom::AgglomerationOutput;
    boundary_clip::Bool = true,
    boundary_clip_factor::Real = 1.0,
    compress::Bool = true,
    include_parent_model::Bool = false,
)
    skel = build_macro_skeleton(
        agglom.coarse_model;
        boundary_clip = boundary_clip,
        boundary_clip_factor = boundary_clip_factor,
    )

    return write_mesh(
        filename,
        agglom,
        skel;
        compress = compress,
        include_parent_model = include_parent_model,
    )
end


"""
    write_mesh_files(outdir, prefix, agglom, skel; compress=true)

Write separate MAT files for the agglomerated model and macro skeleton.

The first file contains:

    agglomerated_model

The second file contains:

    macroSkeleton
"""
function write_mesh_files(
    outdir::AbstractString,
    prefix::AbstractString,
    agglom::AgglomerationOutput,
    skel::MacroSkeleton;
    compress::Bool = true,
    include_parent_model::Bool = false,
)
    mkpath(outdir)

    mainfile = joinpath(outdir, prefix * "_agglomerated_model.mat")
    skelfile = joinpath(outdir, prefix * "_macroSkeleton.mat")

    matwrite(
        mainfile,
        Dict{String,Any}(
            "agglomerated_model" =>
                _agglomerated_model_to_mat(
                    agglom;
                    include_parent_model = include_parent_model,
                ),
        );
        compress = compress,
    )

    matwrite(
        skelfile,
        Dict{String,Any}(
            "macroSkeleton" => _macro_skeleton_to_mat(skel, agglom),
        );
        compress = compress,
    )

    return (
        mainfile = mainfile,
        skelfile = skelfile,
    )
end


# --------------------------------------------------------------------------
# Agglomerated model and global maps
# --------------------------------------------------------------------------

"""
    _agglomerated_model_to_mat(agglom; include_parent_model=false)

Convert an `AgglomerationOutput` to a lightweight MATLAB dictionary.

Stored fields:

    coarse_c4n
    coarse_n4e_data
    coarse_n4e_ptr

    coarse_cell_to_parent_cells_data
    coarse_cell_to_parent_cells_ptr

    parent_cell_to_coarse_cell

    coarse_node_to_parent_node
    parent_node_to_coarse_node

    coarse_elem_parent_nodes_data
    coarse_elem_parent_nodes_ptr

If `include_parent_model=true`, also store:

    parent_c4n
    parent_n4e_data
    parent_n4e_ptr
"""
function _agglomerated_model_to_mat(
    agglom::AgglomerationOutput;
    include_parent_model::Bool = false,
)
    parent_model = agglom.parent_model
    coarse_model = agglom.coarse_model

    nparent_cells = num_cells(parent_model)
    nparent_nodes = _num_vertices(parent_model)

    coarse_node_to_parent_node = _coarse_node_to_parent_node(agglom)

    parent_node_to_coarse_node =
        _inverse_vector_map(coarse_node_to_parent_node, nparent_nodes)

    coarse_compact = _compact_model_to_mat(coarse_model)

    partition_data, partition_ptr =
        _vector_of_vectors_to_ragged(agglom.partition)

    coarse_elem_parent_nodes_data, coarse_elem_parent_nodes_ptr =
        _coarse_elem_parent_nodes_ragged(agglom)

    out = Dict{String,Any}(
        # Compact coarse mesh.
        "coarse_c4n" => coarse_compact["c4n"],
        "coarse_n4e_data" => coarse_compact["n4e_data"],
        "coarse_n4e_ptr" => coarse_compact["n4e_ptr"],

        # Coarse/fine cell maps.
        "coarse_cell_to_parent_cells_data" => partition_data,
        "coarse_cell_to_parent_cells_ptr" => partition_ptr,

        "parent_cell_to_coarse_cell" =>
            _parent_cell_to_coarse_cell(agglom.partition, nparent_cells),

        # Coarse/fine node maps.
        "coarse_node_to_parent_node" => coarse_node_to_parent_node,
        "parent_node_to_coarse_node" => parent_node_to_coarse_node,

        # Ordered boundary loop of each coarse cell in parent/fine node ids.
        "coarse_elem_parent_nodes_data" => coarse_elem_parent_nodes_data,
        "coarse_elem_parent_nodes_ptr" => coarse_elem_parent_nodes_ptr,
    )

    if include_parent_model
        parent_compact = _compact_model_to_mat(parent_model)

        out["parent_c4n"] = parent_compact["c4n"]
        out["parent_n4e_data"] = parent_compact["n4e_data"]
        out["parent_n4e_ptr"] = parent_compact["n4e_ptr"]
    end

    return out
end


"""
    _parent_cell_to_coarse_cell(partition, nparent_cells)

Build the inverse cell map:

    parent_cell_to_coarse_cell[k] = D

where fine cell `k` belongs to coarse cell `D`.

The output is a dense `Vector{Int32}` because every parent cell should belong
to exactly one coarse cell.
"""
function _parent_cell_to_coarse_cell(
    partition::Vector{Vector{Int}},
    nparent_cells::Integer,
)
    map = zeros(_MAT_ID_T, nparent_cells)

    for (I, cells) in enumerate(partition)
        for c in cells
            map[Int(c)] = _MAT_ID_T(I)
        end
    end

    return map
end


"""
    _coarse_elem_parent_nodes_ragged(agglom)

Return a compressed ragged representation of the ordered parent-node boundary
loop of each coarse cell.

The logical object is:

    coarse_elem_parent_nodes[D] = parent node ids on boundary of coarse cell D

The stored representation is:

    coarse_elem_parent_nodes_data
    coarse_elem_parent_nodes_ptr

In MATLAB:

    bd_nodes_D =
        coarse_elem_parent_nodes_data(
            coarse_elem_parent_nodes_ptr(D):
            coarse_elem_parent_nodes_ptr(D+1)-1
        );
"""
function _coarse_elem_parent_nodes_ragged(agglom::AgglomerationOutput)
    loops = Vector{Vector{_MAT_ID_T}}(undef, length(agglom.partition))

    for I in eachindex(agglom.partition)
        loops[I] = _MAT_ID_T.(
            get_patch_boundary_loop(
                agglom.parent_model,
                agglom.partition[I],
            ),
        )
    end

    return _vector_of_vectors_to_ragged(loops; T = _MAT_ID_T)
end


"""
    _coarse_node_to_parent_node(agglom)

Build the coarse-node to parent-node map:

    coarse_node_to_parent_node[zH] = zh

where coarse node `zH` corresponds to parent node `zh`.

The coarse nodes are obtained by collecting all parent boundary nodes appearing
on the agglomerated patch boundaries, sorting them, and removing duplicates.
This matches the coarse model construction convention.
"""
function _coarse_node_to_parent_node(agglom::AgglomerationOutput)
    used_parent_nodes = Int[]

    for cluster in agglom.partition
        append!(
            used_parent_nodes,
            get_patch_boundary_loop(agglom.parent_model, cluster),
        )
    end

    sort!(used_parent_nodes)
    unique!(used_parent_nodes)

    return _MAT_ID_T.(used_parent_nodes)
end


# --------------------------------------------------------------------------
# Macro skeleton
# --------------------------------------------------------------------------

"""
    _macro_skeleton_to_mat(skel, agglom)

Convert a `MacroSkeleton` to a lightweight MATLAB dictionary.

Stored fields:

    macro_edge_table

    macro_edge_coarse_nodes_data
    macro_edge_coarse_nodes_ptr

    macro_edge_parent_nodes_data
    macro_edge_parent_nodes_ptr

    macro_edge_vertices_data
    macro_edge_vertices_ptr

    macro_vertices
    macro_vertex_parent_nodes
    macro_vertex_coordinates

    macro_edge_measure

    cell_to_macro_edges_data
    cell_to_macro_edges_ptr

    cell_to_macro_vertices_data
    cell_to_macro_vertices_ptr

    cell_to_orientations_data
    cell_to_orientations_ptr

No Gridap parent-edge ids are exported. MATLAB should reconstruct parent-edge
ids from consecutive parent-node pairs using its own `Triangulation(c4n,n4e)`.
"""
function _macro_skeleton_to_mat(
    skel::MacroSkeleton,
    agglom::AgglomerationOutput,
)
    coarse_model = agglom.coarse_model
    coarse_topo = get_grid_topology(coarse_model)

    coarse_edge_to_vertices = get_faces(coarse_topo, 1, 0)
    coarse_node_to_parent_node = _coarse_node_to_parent_node(agglom)

    macro_vertices = _macro_vertices(skel)

    macro_edge_coarse_nodes_data, macro_edge_coarse_nodes_ptr =
        _macro_edge_coarse_nodes_ragged(skel, coarse_edge_to_vertices)

    macro_edge_parent_nodes_data, macro_edge_parent_nodes_ptr =
        _macro_edge_parent_nodes_ragged(
            skel,
            coarse_edge_to_vertices,
            coarse_node_to_parent_node,
        )

    macro_edge_vertices_data, macro_edge_vertices_ptr =
        _macro_edge_vertices_ragged(skel)

    cell_to_macro_edges_data, cell_to_macro_edges_ptr =
        _vector_of_vectors_to_ragged(skel.cell_to_macro_edges)

    cell_to_macro_vertices_data, cell_to_macro_vertices_ptr =
        _vector_of_vectors_to_ragged(skel.cell_to_macro_vertices)

    cell_to_orientations_data, cell_to_orientations_ptr =
        _vector_of_vectors_to_ragged(
            skel.cell_to_orientations;
            T = _MAT_ORIENTATION_T,
        )

    return Dict{String,Any}(
        "macro_edge_table" => _macro_edge_table(skel),

        "macro_edge_coarse_nodes_data" => macro_edge_coarse_nodes_data,
        "macro_edge_coarse_nodes_ptr" => macro_edge_coarse_nodes_ptr,

        "macro_edge_parent_nodes_data" => macro_edge_parent_nodes_data,
        "macro_edge_parent_nodes_ptr" => macro_edge_parent_nodes_ptr,

        "macro_edge_vertices_data" => macro_edge_vertices_data,
        "macro_edge_vertices_ptr" => macro_edge_vertices_ptr,

        "macro_vertices" => macro_vertices,

        "macro_vertex_parent_nodes" =>
            _MAT_ID_T[coarse_node_to_parent_node[Int(z)] for z in macro_vertices],

        "macro_vertex_coordinates" =>
            _node_submatrix(coarse_model, macro_vertices),

        "macro_edge_measure" =>
            _macro_edge_measure(skel, coarse_model),

        "cell_to_macro_edges_data" => cell_to_macro_edges_data,
        "cell_to_macro_edges_ptr" => cell_to_macro_edges_ptr,

        "cell_to_macro_vertices_data" => cell_to_macro_vertices_data,
        "cell_to_macro_vertices_ptr" => cell_to_macro_vertices_ptr,

        "cell_to_orientations_data" => cell_to_orientations_data,
        "cell_to_orientations_ptr" => cell_to_orientations_ptr,
    )
end


"""
    _macro_edge_table(skel)

Build an `nmacro_edges`-by-7 integer table.

Columns:

    1. macro edge id
    2. kind id: 1 = interior, 2 = boundary, 0 = other
    3. left coarse cell
    4. right coarse cell, or 0 for boundary
    5. entity id
    6. first macro vertex in coarse-node numbering
    7. second macro vertex in coarse-node numbering
"""
function _macro_edge_table(skel::MacroSkeleton)
    T = zeros(_MAT_ID_T, length(skel.macro_edges), 7)

    for (i, edge) in enumerate(skel.macro_edges)
        I, J = edge.cells
        z1, z2 = edge.macro_vertices

        T[i, 1] = _MAT_ID_T(edge.id)

        T[i, 2] =
            edge.kind == :interior ? _MAT_ID_T(1) :
            edge.kind == :boundary ? _MAT_ID_T(2) :
            _MAT_ID_T(0)

        T[i, 3] = _MAT_ID_T(I)
        T[i, 4] = _MAT_ID_T(J)
        T[i, 5] = _MAT_ID_T(edge.entity)
        T[i, 6] = _MAT_ID_T(z1)
        T[i, 7] = _MAT_ID_T(z2)
    end

    return T
end


"""
    _macro_edge_vertices_ragged(skel)

Return compressed ragged representation of `edge.vertices` for all macro edges.

Logical object:

    macro_edge_vertices[m] = vertices associated with macro edge m

Stored object:

    macro_edge_vertices_data
    macro_edge_vertices_ptr
"""
function _macro_edge_vertices_ragged(skel::MacroSkeleton)
    vv = Vector{Vector{_MAT_ID_T}}(undef, length(skel.macro_edges))

    for (i, edge) in enumerate(skel.macro_edges)
        vv[i] = _MAT_ID_T.(edge.vertices)
    end

    return _vector_of_vectors_to_ragged(vv; T = _MAT_ID_T)
end


"""
    _macro_edge_coarse_nodes_ragged(skel, coarse_edge_to_vertices)

Return compressed ragged representation of ordered coarse-node chains along
each macro edge.

Logical object:

    macro_edge_coarse_nodes[m] = ordered coarse nodes on macro edge m
"""
function _macro_edge_coarse_nodes_ragged(
    skel::MacroSkeleton,
    coarse_edge_to_vertices,
)
    vv = Vector{Vector{_MAT_ID_T}}(undef, length(skel.macro_edges))

    for (i, edge) in enumerate(skel.macro_edges)
        vv[i] = _facet_chain_vertices(edge.faces, coarse_edge_to_vertices)
    end

    return _vector_of_vectors_to_ragged(vv; T = _MAT_ID_T)
end


"""
    _macro_edge_parent_nodes_ragged(skel, coarse_edge_to_vertices, coarse_node_to_parent_node)

Return compressed ragged representation of ordered parent-node chains along
each macro edge.

Logical object:

    macro_edge_parent_nodes[m] = ordered parent nodes on macro edge m

This is the main data MATLAB should use to reconstruct parent fine edges along
a macro edge.
"""
function _macro_edge_parent_nodes_ragged(
    skel::MacroSkeleton,
    coarse_edge_to_vertices,
    coarse_node_to_parent_node,
)
    vv = Vector{Vector{_MAT_ID_T}}(undef, length(skel.macro_edges))

    for (i, edge) in enumerate(skel.macro_edges)
        coarse_nodes = _facet_chain_vertices(edge.faces, coarse_edge_to_vertices)

        vv[i] = _MAT_ID_T[
            coarse_node_to_parent_node[Int(zH)]
            for zH in coarse_nodes
        ]
    end

    return _vector_of_vectors_to_ragged(vv; T = _MAT_ID_T)
end


"""
    _macro_edge_measure(skel, coarse_model)

Compute the geometric length of every macro edge.

The measure is computed by summing the lengths of the coarse facets contained
in each macro edge.
"""
function _macro_edge_measure(
    skel::MacroSkeleton,
    coarse_model::PolytopalDiscreteModel,
)
    topo = get_grid_topology(coarse_model)
    edge_to_vertices = get_faces(topo, 1, 0)
    coords = get_vertex_coordinates(topo)
    dim = num_dims(coarse_model)

    measures = zeros(Float64, length(skel.macro_edges))

    for (i, edge) in enumerate(skel.macro_edges)
        measures[i] = _facet_chain_length(
            edge.faces,
            edge_to_vertices,
            coords,
            dim,
        )
    end

    return measures
end


"""
    _macro_vertices(skel)

Return the sorted unique macro vertices.

Convention:

    macro vertex id = coarse node id.
"""
function _macro_vertices(skel::MacroSkeleton)
    vertices = _MAT_ID_T[]

    for cell_vertices in skel.cell_to_macro_vertices
        append!(vertices, _MAT_ID_T.(cell_vertices))
    end

    sort!(vertices)
    unique!(vertices)

    return vertices
end


# --------------------------------------------------------------------------
# Compact model export
# --------------------------------------------------------------------------

"""
    _compact_model_to_mat(model)

Convert a `PolytopalDiscreteModel` to the compact MATLAB mesh dictionary:

    c4n
    n4e_data
    n4e_ptr

No cell arrays are written.
"""
function _compact_model_to_mat(model::PolytopalDiscreteModel)
    n4e_data, n4e_ptr = _cell_node_ids_to_ragged(model)

    return Dict{String,Any}(
        "c4n" => _node_matrix(model),
        "n4e_data" => n4e_data,
        "n4e_ptr" => n4e_ptr,
    )
end


"""
    _node_matrix(model)

Return node coordinates as a dense Float64 matrix.

Output:

    c4n[i,d] = coordinate d of node i
"""
function _node_matrix(model::PolytopalDiscreteModel)
    dim = num_dims(model)
    coords = model.grid.node_coordinates

    node = zeros(Float64, length(coords), dim)

    for i in eachindex(coords)
        for d in 1:dim
            node[i, d] = Float64(coords[i][d])
        end
    end

    return node
end


"""
    _node_submatrix(model, ids)

Return coordinates of selected nodes.

Input:

    ids[j] = node id

Output:

    X[j,d] = coordinate d of node ids[j]
"""
function _node_submatrix(
    model::PolytopalDiscreteModel,
    ids::AbstractVector{<:Integer},
)
    dim = num_dims(model)
    coords = model.grid.node_coordinates

    X = zeros(Float64, length(ids), dim)

    for (i, id) in enumerate(ids)
        x = coords[Int(id)]

        for d in 1:dim
            X[i, d] = Float64(x[d])
        end
    end

    return X
end


"""
    _cell_node_ids_to_ragged(model)

Convert `model.grid.cell_node_ids` to compressed ragged format.

Logical object:

    n4e[K] = node ids of cell K

Stored object:

    n4e_data
    n4e_ptr

In MATLAB:

    nodes_K = n4e_data(n4e_ptr(K):n4e_ptr(K+1)-1);
"""
function _cell_node_ids_to_ragged(model::PolytopalDiscreteModel)
    return _table_to_ragged(model.grid.cell_node_ids; T = _MAT_ID_T)
end


# --------------------------------------------------------------------------
# Low-level helpers
# --------------------------------------------------------------------------

"""
    _num_vertices(model)

Return number of Gridap nodes.
"""
_num_vertices(model::PolytopalDiscreteModel) =
    length(model.grid.node_coordinates)


"""
    _inverse_vector_map(local_to_parent, nparent)

Given

    local_to_parent[local_id] = parent_id

return

    parent_to_local[parent_id] = local_id

with zero for parent ids not present in the local map.

This is used for maps such as

    parent_node_to_coarse_node

where zero means that the parent node is not a coarse node.
"""
function _inverse_vector_map(
    local_to_parent::AbstractVector{<:Integer},
    nparent::Integer,
)
    parent_to_local = zeros(_MAT_ID_T, nparent)

    for (local_id, parent_id) in enumerate(local_to_parent)
        parent_to_local[Int(parent_id)] = _MAT_ID_T(local_id)
    end

    return parent_to_local
end


"""
    _facet_chain_vertices(faces, facet_to_vertices)

Recover the ordered vertex chain associated with an ordered chain of facets.

Input:

    faces
        Ordered facet ids.

    facet_to_vertices
        Gridap table mapping each facet to its endpoint vertices.

Output:

    Vector{Int32}
        Ordered vertex ids along the facet chain.

For one facet, the output is just its two endpoint vertices. For multiple
facets, the function walks through consecutive facets by matching the shared
vertex.
"""
function _facet_chain_vertices(faces, facet_to_vertices)
    isempty(faces) && return _MAT_ID_T[]

    if length(faces) == 1
        return _MAT_ID_T.(collect(view(facet_to_vertices, Int(only(faces)))))
    end

    v1 = collect(view(facet_to_vertices, Int(faces[1])))
    v2 = collect(view(facet_to_vertices, Int(faces[2])))

    start = setdiff(v1, v2)
    shared = intersect(v1, v2)

    length(start) == 1 ||
        error("Could not determine start vertex of face chain.")

    length(shared) == 1 ||
        error("Consecutive faces do not share exactly one vertex.")

    chain = _MAT_ID_T[
        _MAT_ID_T(only(start)),
        _MAT_ID_T(only(shared)),
    ]

    prev = Int(only(shared))

    for f in faces[2:end]
        verts = collect(view(facet_to_vertices, Int(f)))

        if Int(verts[1]) == prev
            nxt = Int(verts[2])
        elseif Int(verts[2]) == prev
            nxt = Int(verts[1])
        else
            error("Face chain is not connected at face $f.")
        end

        push!(chain, _MAT_ID_T(nxt))
        prev = nxt
    end

    return chain
end


"""
    _facet_chain_length(faces, facet_to_vertices, vertex_coordinates, dim)

Compute the total Euclidean length of a chain of facets.
"""
function _facet_chain_length(
    faces,
    facet_to_vertices,
    vertex_coordinates,
    dim::Integer,
)
    L = 0.0

    for f in faces
        v1, v2 = view(facet_to_vertices, Int(f))

        x1 = vertex_coordinates[Int(v1)]
        x2 = vertex_coordinates[Int(v2)]

        s = 0.0
        for d in 1:dim
            s += (Float64(x2[d]) - Float64(x1[d]))^2
        end

        L += sqrt(s)
    end

    return L
end


"""
    _table_to_ragged(tab; T=_MAT_ID_T)

Convert a Gridap table-like object to compressed ragged format.

Input:

    tab
        Object supporting `length(tab)` and `view(tab,i)`.

Output:

    data::Vector{T}
    ptr::Vector{Int32}

The logical item `i` is

    data[ptr[i] : ptr[i+1]-1]

The pointer array is one-based so that it can be used directly in MATLAB.
"""
function _table_to_ragged(tab; T = _MAT_ID_T)
    nitems = length(tab)

    ptr = Vector{_MAT_ID_T}(undef, nitems + 1)
    ptr[1] = _MAT_ID_T(1)

    total = 0

    for i in 1:nitems
        item = view(tab, i)
        total += length(item)
        ptr[i + 1] = _MAT_ID_T(total + 1)
    end

    data = Vector{T}(undef, total)

    p = 1
    for i in 1:nitems
        item = view(tab, i)

        for x in item
            data[p] = T(x)
            p += 1
        end
    end

    return data, ptr
end


"""
    _vector_of_vectors_to_ragged(vv; T=_MAT_ID_T)

Convert a Julia vector of vectors to compressed ragged format.

Input:

    vv[i]
        Integer vector associated with item i.

Output:

    data::Vector{T}
    ptr::Vector{Int32}

The logical item i is

    data[ptr[i] : ptr[i+1]-1]

Use `T = Int32` for ids and maps.
Use `T = Int8` only for orientation signs.
"""
function _vector_of_vectors_to_ragged(vv; T = _MAT_ID_T)
    nitems = length(vv)

    ptr = Vector{_MAT_ID_T}(undef, nitems + 1)
    ptr[1] = _MAT_ID_T(1)

    total = 0

    for i in 1:nitems
        total += length(vv[i])
        ptr[i + 1] = _MAT_ID_T(total + 1)
    end

    data = Vector{T}(undef, total)

    p = 1
    for i in 1:nitems
        for x in vv[i]
            data[p] = T(x)
            p += 1
        end
    end

    return data, ptr
end