# MAT export utilities for agglomerated meshes.
#
# The MAT file intentionally stores redundant maps. This avoids depending on
# Gridap internals from MATLAB and keeps the output useful for VEM, BDDC, and
# LOD/multiscale workflows.
#
# -----------------------------------------------------------------------------
# MAT FILE SCHEMA
# -----------------------------------------------------------------------------
#
# Calling
#
#     write_mesh("mesh.mat", agglom, skel)
#
# creates a MAT file with four top-level variables:
#
#     agglomerated_model :: struct
#     patch_models       :: ncoarse-by-1 cell array of structs
#     macroSkeleton      :: struct
#     meta               :: struct
#
# All indices are one-based, so the exported ids can be used directly in MATLAB.
# A zero entry is only used as a sentinel in inverse maps, meaning that the
# corresponding parent/fine object does not belong to the local/coarse object.
#
# -----------------------------------------------------------------------------
# COMMON MODEL STRUCTURE
# -----------------------------------------------------------------------------
#
# The fields `parent_model`, `coarse_model`, `gridap_restricted_mesh`, and every
# canonical `patch.mesh` use the following mesh convention as much as possible:
#
#     node          : nnode-by-dim coordinate matrix.
#     elem          : ncell-by-1 cell array, elem{K} = ordered node ids of cell K.
#     edge          : nedge-by-1 cell array, edge{e} = two endpoint node ids.
#     cell_to_edges : ncell-by-1 cell array, cell_to_edges{K} = ordered edge ids.
#     edge_to_cells : nedge-by-1 cell array, edge_to_cells{e} = adjacent cell ids.
#     edge_entity   : nedge-vector of Gridap FaceLabeling entity ids on 1-faces.
#     boundary_entities : vector of entity ids tagged "boundary".
#     interior_entities : vector of entity ids tagged "interior".
#     dim, num_nodes, num_cells, num_edges : size metadata.
#
# For canonical patch meshes, labels are inherited from the parent/fine model:
#
#     edge_entity_parent
#     boundary_entities_parent
#     interior_entities_parent
#
# -----------------------------------------------------------------------------
# agglomerated_model STRUCTURE
# -----------------------------------------------------------------------------
#
#     parent_model : original fine/parent model in the common model format.
#     coarse_model : agglomerated model in the common model format.
#
#     coarse_cell_to_parent_cells : ncoarse-by-1 cell array.
#         coarse_cell_to_parent_cells{D} gives the parent/fine cells contained
#         in coarse cell D.
#
#     parent_cell_to_coarse_cell : nparent_cells-vector.
#         parent_cell_to_coarse_cell(k) = D if fine cell k belongs to coarse
#         cell D.
#
#     coarse_node_to_parent_node : ncoarse_nodes-vector.
#         coarse_node_to_parent_node(zH) = zh, where zH is a coarse node id and
#         zh is the corresponding parent/fine node id.
#
#     parent_node_to_coarse_node : nparent_nodes-vector.
#         parent_node_to_coarse_node(zh) = zH if parent node zh is used by the
#         coarse model, and 0 otherwise.
#
#     coarse_edge_to_parent_edge : ncoarse_edges-vector.
#         coarse_edge_to_parent_edge(EH) = eh, where EH is a coarse-model
#         1-face and eh is the identical parent/fine 1-face. This works because
#         the coarse model is built from parent boundary nodes.
#
#     parent_edge_to_coarse_edge : nparent_edges-vector.
#         parent_edge_to_coarse_edge(eh) = EH if parent edge eh is used by the
#         coarse model, and 0 otherwise.
#
#     coarse_elem_parent_nodes : ncoarse-by-1 cell array.
#         coarse_elem_parent_nodes{D} is the boundary loop of coarse cell D in
#         parent/fine node ids. This is often the most convenient polygon input
#         for a MATLAB VEM code.
#
#     coarse_cell_to_parent_edges : ncoarse-by-1 cell array.
#         coarse_cell_to_parent_edges{D} is the boundary edge loop of coarse
#         cell D in parent/fine edge ids.
#
# -----------------------------------------------------------------------------
# patch_models CELL ARRAY
# -----------------------------------------------------------------------------
#
#     patch_models{D} corresponds to coarse cell / agglomerate D.
#
# Each patch struct contains:
#
#     id : coarse cell / patch id D.
#
#     mesh : canonical local patch mesh constructed from the parent model and
#         equipped with explicit local-to-parent maps. This is the recommended
#         object for MATLAB local assembly.
#
#     gridap_restricted_mesh : direct export of Gridap's restrict(model, cluster).
#         This is stored for debugging/cross-checking only; do not rely on it for
#         parent/local numbering unless you explicitly compare the maps.
#
#     local_cell_to_parent_cell : nlocal_cells-vector.
#         local_cell_to_parent_cell(i) = parent cell id of local patch cell i.
#
#     parent_cell_to_local_cell : nlocal_cells-by-2 matrix of pairs.
#         Each row is [parent_cell, local_cell]. This sparse pair form avoids
#         allocating a full parent-sized inverse map in every patch.
#
#     local_node_to_parent_node : nlocal_nodes-vector.
#         local_node_to_parent_node(i) = parent node id of local patch node i.
#
#     parent_node_to_local_node : nlocal_nodes-by-2 matrix of pairs.
#         Each row is [parent_node, local_node].
#
#     local_edge_to_parent_edge : nlocal_edges-vector.
#         local_edge_to_parent_edge(i) = parent edge id of local patch edge i.
#
#     parent_edge_to_local_edge : nlocal_edges-by-2 matrix of pairs.
#         Each row is [parent_edge, local_edge].
#
#     boundary_edges_parent / boundary_edges_local : patch boundary edges in
#         parent and patch-local numbering.
#
#     boundary_nodes_parent / boundary_nodes_local : patch boundary nodes in
#         parent and patch-local numbering.
#
#     boundary_loop_parent / boundary_loop_local : ordered patch boundary node
#         loop in parent and patch-local numbering.
#
#     physical_boundary_edges_parent / physical_boundary_edges_local : subset of
#         patch boundary edges on the boundary of the original parent domain.
#
#     interface_boundary_edges_parent / interface_boundary_edges_local : subset
#         of patch boundary edges that separate this patch from another patch.
#         These are the substructuring / BDDC / LOD interface edges.
#
#     diameter : patch diameter computed from the parent model.
#
# -----------------------------------------------------------------------------
# macroSkeleton STRUCTURE
# -----------------------------------------------------------------------------
#
#     macro_edge_table : nmacro_edges-by-7 Int32 matrix.
#         Columns are:
#             1 id
#             2 kind_id, where 1 = interior and 2 = boundary
#             3 left coarse cell I
#             4 right coarse cell J, or 0 for boundary macro-edges
#             5 Gridap entity id
#             6 first macro vertex
#             7 second macro vertex
#
#     macro_edge_faces / macro_edge_coarse_edges : nmacro_edges-by-1 cell array.
#         macro_edge_coarse_edges{m} is the ordered chain of coarse-model 1-face
#         ids making macro-edge m.
#
#     macro_edge_parent_edges : nmacro_edges-by-1 cell array.
#         macro_edge_parent_edges{m} is the same chain in parent/fine edge ids.
#
#     macro_edge_coarse_nodes : nmacro_edges-by-1 cell array.
#         Ordered node chain of macro-edge m in coarse node ids.
#
#     macro_edge_parent_nodes : nmacro_edges-by-1 cell array.
#         Ordered node chain of macro-edge m in parent/fine node ids.
#
#     macro_edge_vertices : currently mirrors MacroEdge.vertices from Julia;
#         this field is retained for future vertex-chain reconstruction.
#
#     macro_edge_measure : nmacro_edges-vector of macro-edge lengths.
#
#     coarse_edge_to_parent_edge / parent_edge_to_coarse_edge : edge maps also
#         repeated here for convenience when working only with macroSkeleton.
#
#     face_to_macro_edge / coarse_edge_to_macro_edge : ncoarse_edges-vector.
#         Maps each coarse 1-face to the macro-edge containing it.
#
#     cell_to_macro_edges : ncoarse-by-1 cell array.
#         Ordered macro-edge ids on each coarse-cell boundary.
#
#     cell_to_macro_vertices : ncoarse-by-1 cell array.
#         Ordered macro-vertex ids on each coarse-cell boundary.
#
#     cell_to_orientations : ncoarse-by-1 cell array.
#         Orientation of each entry of cell_to_macro_edges relative to the
#         corresponding coarse cell; entries are +1 or -1.
#
#     macro_vertices : vector of all macro-vertex ids. Convention: macro vertex
#         id equals coarse-model vertex id.
#
#     macro_vertex_parent_nodes : macro_vertices mapped to parent/fine node ids.
#
#     macro_vertex_coordinates : coordinates of macro_vertices.
#
# -----------------------------------------------------------------------------

"""
    write_mesh(filename, agglom::AgglomerationOutput, skel::MacroSkeleton; compress=true)

Write `agglom` and `skel` to a MATLAB `.mat` file.

Top-level MAT variables:
  - `agglomerated_model`
  - `patch_models`
  - `macroSkeleton`
  - `meta`

All ids are one-based. Zero is used only as a sentinel in inverse maps.
"""
function write_mesh(
    filename::AbstractString,
    agglom::AgglomerationOutput,
    skel::MacroSkeleton;
    compress::Bool = true,
)
    matwrite(
        filename,
        Dict{String,Any}(
            "agglomerated_model" => _agglomerated_model_to_mat(agglom),
            "patch_models" => _patch_models_to_mat(agglom),
            "macroSkeleton" => _macro_skeleton_to_mat(skel, agglom),
            "meta" => _export_meta(),
        );
        compress = compress,
    )
    return filename
end

"""
    write_mesh(filename, agglom::AgglomerationOutput; kwargs...)

Build `MacroSkeleton` from `agglom.coarse_model` and write the MAT file.
"""
function write_mesh(
    filename::AbstractString,
    agglom::AgglomerationOutput;
    boundary_clip::Bool = true,
    boundary_clip_factor::Real = 1.0,
    compress::Bool = true,
)
    skel = build_macro_skeleton(
        agglom.coarse_model;
        boundary_clip = boundary_clip,
        boundary_clip_factor = boundary_clip_factor,
    )
    return write_mesh(filename, agglom, skel; compress = compress)
end

"""
    write_mesh_files(outdir, prefix, agglom, skel; compress=true)

Write separate files for the agglomerated model, patch models, and macro skeleton.
"""
function write_mesh_files(
    outdir::AbstractString,
    prefix::AbstractString,
    agglom::AgglomerationOutput,
    skel::MacroSkeleton;
    compress::Bool = true,
)
    mkpath(outdir)

    mainfile = joinpath(outdir, prefix * "_agglomerated_model.mat")
    patchfile = joinpath(outdir, prefix * "_patch_models.mat")
    skelfile = joinpath(outdir, prefix * "_macroSkeleton.mat")

    matwrite(mainfile, Dict{String,Any}(
        "agglomerated_model" => _agglomerated_model_to_mat(agglom),
        "meta" => _export_meta(),
    ); compress = compress)

    matwrite(patchfile, Dict{String,Any}(
        "patch_models" => _patch_models_to_mat(agglom),
        "meta" => _export_meta(),
    ); compress = compress)

    matwrite(skelfile, Dict{String,Any}(
        "macroSkeleton" => _macro_skeleton_to_mat(skel, agglom),
        "meta" => _export_meta(),
    ); compress = compress)

    return (mainfile = mainfile, patchfile = patchfile, skelfile = skelfile)
end

function _export_meta()
    return Dict{String,Any}(
        "description" => "Agglomerated mesh exported from Jai-Tushar/Agglomerate",
        "indexing" => "one-based ids; zero means absent in inverse maps",
        "format" => "MATLAB structs, numeric arrays, and n-by-1 cell arrays",
    )
end

# --------------------------------------------------------------------------
# Agglomerated model and global maps
# --------------------------------------------------------------------------

function _agglomerated_model_to_mat(agglom::AgglomerationOutput)
    parent_model = agglom.parent_model
    coarse_model = agglom.coarse_model

    nparent_cells = num_cells(parent_model)
    nparent_nodes = _num_vertices(parent_model)
    nparent_edges = _num_edges(parent_model)

    coarse_node_to_parent_node = _coarse_node_to_parent_node(agglom)
    parent_node_to_coarse_node = _inverse_vector_map(coarse_node_to_parent_node, nparent_nodes)

    coarse_edge_to_parent_edge = _coarse_edge_to_parent_edge(agglom, coarse_node_to_parent_node)
    parent_edge_to_coarse_edge = _inverse_vector_map(coarse_edge_to_parent_edge, nparent_edges)

    return Dict{String,Any}(
        "parent_model" => _model_to_mat(parent_model),
        "coarse_model" => _model_to_mat(coarse_model),

        "coarse_cell_to_parent_cells" => _vector_of_vectors_to_cellarray(agglom.partition),
        "parent_cell_to_coarse_cell" => _parent_cell_to_coarse_cell(agglom.partition, nparent_cells),

        "coarse_node_to_parent_node" => coarse_node_to_parent_node,
        "parent_node_to_coarse_node" => parent_node_to_coarse_node,

        "coarse_edge_to_parent_edge" => coarse_edge_to_parent_edge,
        "parent_edge_to_coarse_edge" => parent_edge_to_coarse_edge,

        "coarse_elem_parent_nodes" => _coarse_elem_parent_nodes(agglom),
        "coarse_cell_to_parent_edges" => _coarse_cell_to_parent_edges(coarse_model, coarse_edge_to_parent_edge),

        "num_parent_cells" => Int32(nparent_cells),
        "num_parent_nodes" => Int32(nparent_nodes),
        "num_parent_edges" => Int32(nparent_edges),
        "num_coarse_cells" => Int32(length(agglom.partition)),
        "num_coarse_nodes" => Int32(length(coarse_node_to_parent_node)),
        "num_coarse_edges" => Int32(length(coarse_edge_to_parent_edge)),
    )
end

function _parent_cell_to_coarse_cell(partition::Vector{Vector{Int}}, nparent_cells::Integer)
    map = zeros(Int32, nparent_cells)
    for (I, cells) in enumerate(partition)
        for c in cells
            map[Int(c)] = Int32(I)
        end
    end
    return map
end

function _coarse_elem_parent_nodes(agglom::AgglomerationOutput)
    C = Matrix{Any}(undef, length(agglom.partition), 1)
    for I in eachindex(agglom.partition)
        C[I, 1] = Int32.(get_patch_boundary_loop(agglom.parent_model, agglom.partition[I]))
    end
    return C
end

function _coarse_node_to_parent_node(agglom::AgglomerationOutput)
    used_parent_nodes = Int[]
    for cluster in agglom.partition
        append!(used_parent_nodes, get_patch_boundary_loop(agglom.parent_model, cluster))
    end
    sort!(used_parent_nodes)
    unique!(used_parent_nodes)
    return Int32.(used_parent_nodes)
end

function _coarse_edge_to_parent_edge(
    agglom::AgglomerationOutput,
    coarse_node_to_parent_node::AbstractVector{<:Integer},
)
    coarse_topo = get_grid_topology(agglom.coarse_model)
    coarse_edge_to_vertices = get_faces(coarse_topo, 1, 0)
    parent_edge_lookup = _edge_endpoint_lookup(agglom.parent_model)
    map = zeros(Int32, length(coarse_edge_to_vertices))

    for eH in 1:length(coarse_edge_to_vertices)
        zH1, zH2 = view(coarse_edge_to_vertices, eH)
        zh1 = Int(coarse_node_to_parent_node[Int(zH1)])
        zh2 = Int(coarse_node_to_parent_node[Int(zH2)])
        eh = get(parent_edge_lookup, _edge_key(zh1, zh2), 0)
        eh == 0 && error("Could not map coarse edge $eH to parent edge with endpoints ($zh1, $zh2).")
        map[eH] = Int32(eh)
    end

    return map
end

function _coarse_cell_to_parent_edges(
    coarse_model::PolytopalDiscreteModel,
    coarse_edge_to_parent_edge::AbstractVector{<:Integer},
)
    dim = num_dims(coarse_model)
    cell_to_edges = get_faces(get_grid_topology(coarse_model), dim, 1)
    C = Matrix{Any}(undef, length(cell_to_edges), 1)

    for cell in 1:length(cell_to_edges)
        edgesH = collect(view(cell_to_edges, cell))
        C[cell, 1] = Int32[coarse_edge_to_parent_edge[Int(eH)] for eH in edgesH]
    end

    return C
end

# --------------------------------------------------------------------------
# Patch models with complete local-to-parent maps
# --------------------------------------------------------------------------

function _patch_models_to_mat(agglom::AgglomerationOutput)
    patches = Matrix{Any}(undef, length(agglom.partition), 1)
    for I in eachindex(agglom.partition)
        patches[I, 1] = _patch_model_to_mat(agglom, I)
    end
    return patches
end

function _patch_model_to_mat(agglom::AgglomerationOutput, I::Integer)
    cluster = agglom.partition[I]
    patch_mesh = _parent_patch_to_mat(agglom.parent_model, cluster)

    bd = get_patch_boundary(agglom.parent_model, cluster)
    boundary_loop_parent = Int32.(get_patch_boundary_loop(agglom.parent_model, cluster))

    parent_node_to_local_node = _pairs_to_dict(patch_mesh["parent_node_to_local_node"])
    parent_edge_to_local_edge = _pairs_to_dict(patch_mesh["parent_edge_to_local_edge"])

    boundary_edges_parent = Int32.(bd.facets)
    boundary_edges_local = Int32[parent_edge_to_local_edge[Int(e)] for e in boundary_edges_parent]
    boundary_nodes_parent = Int32.(bd.nodes)
    boundary_nodes_local = Int32[parent_node_to_local_node[Int(z)] for z in boundary_nodes_parent]
    boundary_loop_local = Int32[parent_node_to_local_node[Int(z)] for z in boundary_loop_parent]

    physical_parent, interface_parent = _split_patch_boundary_edges(agglom.parent_model, cluster, boundary_edges_parent)
    physical_local = Int32[parent_edge_to_local_edge[Int(e)] for e in physical_parent]
    interface_local = Int32[parent_edge_to_local_edge[Int(e)] for e in interface_parent]

    return Dict{String,Any}(
        "id" => Int32(I),
        "mesh" => patch_mesh,
        "gridap_restricted_mesh" => _model_to_mat(agglom.patch_models[I]),

        "local_cell_to_parent_cell" => patch_mesh["local_cell_to_parent_cell"],
        "parent_cell_to_local_cell" => patch_mesh["parent_cell_to_local_cell"],
        "local_node_to_parent_node" => patch_mesh["local_node_to_parent_node"],
        "parent_node_to_local_node" => patch_mesh["parent_node_to_local_node"],
        "local_edge_to_parent_edge" => patch_mesh["local_edge_to_parent_edge"],
        "parent_edge_to_local_edge" => patch_mesh["parent_edge_to_local_edge"],

        "boundary_edges_parent" => boundary_edges_parent,
        "boundary_edges_local" => boundary_edges_local,
        "boundary_nodes_parent" => boundary_nodes_parent,
        "boundary_nodes_local" => boundary_nodes_local,
        "boundary_loop_parent" => boundary_loop_parent,
        "boundary_loop_local" => boundary_loop_local,

        "physical_boundary_edges_parent" => physical_parent,
        "physical_boundary_edges_local" => physical_local,
        "interface_boundary_edges_parent" => interface_parent,
        "interface_boundary_edges_local" => interface_local,

        "diameter" => Float64(get_patch_diameter(agglom.parent_model, cluster)),
    )
end

function _parent_patch_to_mat(parent_model::PolytopalDiscreteModel, parent_cells::Vector{Int})
    dim = num_dims(parent_model)
    topo = get_grid_topology(parent_model)
    labels = get_face_labeling(parent_model)

    parent_coords = get_vertex_coordinates(topo)
    parent_cell_to_nodes = get_faces(topo, dim, 0)
    parent_cell_to_edges = get_faces(topo, dim, 1)
    parent_edge_to_nodes = get_faces(topo, 1, 0)
    parent_edge_to_cells = get_faces(topo, 1, dim)
    parent_edge_entity = get_face_entity(labels, 1)

    used_parent_nodes = Int[]
    used_parent_edges = Int[]
    for ch in parent_cells
        append!(used_parent_nodes, collect(view(parent_cell_to_nodes, Int(ch))))
        append!(used_parent_edges, collect(view(parent_cell_to_edges, Int(ch))))
    end
    sort!(used_parent_nodes); unique!(used_parent_nodes)
    sort!(used_parent_edges); unique!(used_parent_edges)

    parent_node_to_local = Dict(node => i for (i, node) in enumerate(used_parent_nodes))
    parent_edge_to_local = Dict(edge => i for (i, edge) in enumerate(used_parent_edges))
    parent_cell_to_local = Dict(cell => i for (i, cell) in enumerate(parent_cells))

    node = zeros(Float64, length(used_parent_nodes), dim)
    for (i, zh) in enumerate(used_parent_nodes)
        x = parent_coords[zh]
        for d in 1:dim
            node[i, d] = Float64(x[d])
        end
    end

    elem = Matrix{Any}(undef, length(parent_cells), 1)
    cell_to_edges = Matrix{Any}(undef, length(parent_cells), 1)
    for (i, ch) in enumerate(parent_cells)
        elem[i, 1] = Int32[parent_node_to_local[Int(z)] for z in view(parent_cell_to_nodes, Int(ch))]
        cell_to_edges[i, 1] = Int32[parent_edge_to_local[Int(e)] for e in view(parent_cell_to_edges, Int(ch))]
    end

    edge = Matrix{Any}(undef, length(used_parent_edges), 1)
    edge_to_cells = Matrix{Any}(undef, length(used_parent_edges), 1)
    edge_entity_parent = zeros(Int32, length(used_parent_edges))
    edge_is_patch_boundary = falses(length(used_parent_edges))
    edge_patch_kind = zeros(Int32, length(used_parent_edges)) # 1 patch interior, 2 patch boundary

    for (i, eh) in enumerate(used_parent_edges)
        edge[i, 1] = Int32[parent_node_to_local[Int(z)] for z in view(parent_edge_to_nodes, eh)]
        local_cells = Int32[]
        for ch in view(parent_edge_to_cells, eh)
            lc = get(parent_cell_to_local, Int(ch), 0)
            lc != 0 && push!(local_cells, Int32(lc))
        end
        edge_to_cells[i, 1] = local_cells
        edge_entity_parent[i] = Int32(parent_edge_entity[eh])
        edge_is_patch_boundary[i] = length(local_cells) == 1
        edge_patch_kind[i] = edge_is_patch_boundary[i] ? Int32(2) : Int32(1)
    end

    return Dict{String,Any}(
        "node" => node,
        "elem" => elem,
        "edge" => edge,
        "cell_to_edges" => cell_to_edges,
        "edge_to_cells" => edge_to_cells,

        "local_cell_to_parent_cell" => Int32.(parent_cells),
        "parent_cell_to_local_cell" => _mapping_pairs(parent_cells),
        "local_node_to_parent_node" => Int32.(used_parent_nodes),
        "parent_node_to_local_node" => _mapping_pairs(used_parent_nodes),
        "local_edge_to_parent_edge" => Int32.(used_parent_edges),
        "parent_edge_to_local_edge" => _mapping_pairs(used_parent_edges),

        "edge_entity_parent" => edge_entity_parent,
        "edge_is_patch_boundary" => edge_is_patch_boundary,
        "edge_patch_kind" => edge_patch_kind,
        "boundary_entities_parent" => Int32.(get_tag_entities(labels, "boundary")),
        "interior_entities_parent" => Int32.(get_tag_entities(labels, "interior")),

        "dim" => Int32(dim),
        "num_nodes" => Int32(length(used_parent_nodes)),
        "num_cells" => Int32(length(parent_cells)),
        "num_edges" => Int32(length(used_parent_edges)),
    )
end

function _split_patch_boundary_edges(parent_model::PolytopalDiscreteModel, cluster::Vector{Int}, boundary_edges_parent)
    dim = num_dims(parent_model)
    edge_to_cells = get_faces(get_grid_topology(parent_model), 1, dim)
    cluster_set = Set(Int.(cluster))
    physical = Int32[]
    interface = Int32[]

    for eh in boundary_edges_parent
        adjacent = collect(view(edge_to_cells, Int(eh)))
        if length(adjacent) == 1
            push!(physical, Int32(eh))
        elseif any(c -> !(Int(c) in cluster_set), adjacent)
            push!(interface, Int32(eh))
        end
    end

    return physical, interface
end

# --------------------------------------------------------------------------
# Macro skeleton
# --------------------------------------------------------------------------

function _macro_skeleton_to_mat(skel::MacroSkeleton, agglom::AgglomerationOutput)
    coarse_model = agglom.coarse_model
    coarse_topo = get_grid_topology(coarse_model)
    coarse_edge_to_vertices = get_faces(coarse_topo, 1, 0)
    coarse_node_to_parent_node = _coarse_node_to_parent_node(agglom)
    coarse_edge_to_parent_edge = _coarse_edge_to_parent_edge(agglom, coarse_node_to_parent_node)

    macro_vertices = _macro_vertices(skel)

    return Dict{String,Any}(
        "macro_edge_table" => _macro_edge_table(skel),
        "macro_edge_faces" => _macro_edge_faces(skel),
        "macro_edge_coarse_edges" => _macro_edge_faces(skel),
        "macro_edge_parent_edges" => _macro_edge_parent_edges(skel, coarse_edge_to_parent_edge),
        "macro_edge_coarse_nodes" => _macro_edge_coarse_nodes(skel, coarse_edge_to_vertices),
        "macro_edge_parent_nodes" => _macro_edge_parent_nodes(skel, coarse_edge_to_vertices, coarse_node_to_parent_node),
        "macro_edge_vertices" => _macro_edge_vertices(skel),
        "macro_edge_measure" => _macro_edge_measure(skel, coarse_model),

        "coarse_edge_to_parent_edge" => coarse_edge_to_parent_edge,
        "parent_edge_to_coarse_edge" => _inverse_vector_map(coarse_edge_to_parent_edge, _num_edges(agglom.parent_model)),
        "face_to_macro_edge" => Int32.(skel.face_to_macro_edge),
        "coarse_edge_to_macro_edge" => Int32.(skel.face_to_macro_edge),

        "cell_to_macro_edges" => _vector_of_vectors_to_cellarray(skel.cell_to_macro_edges),
        "cell_to_macro_vertices" => _vector_of_vectors_to_cellarray(skel.cell_to_macro_vertices),
        "cell_to_orientations" => _vector_of_vectors_to_cellarray(skel.cell_to_orientations),

        "macro_vertices" => macro_vertices,
        "macro_vertex_parent_nodes" => Int32[coarse_node_to_parent_node[Int(z)] for z in macro_vertices],
        "macro_vertex_coordinates" => _node_submatrix(coarse_model, macro_vertices),
        "num_macro_edges" => Int32(length(skel.macro_edges)),
        "num_macro_vertices" => Int32(length(macro_vertices)),
    )
end

function _macro_edge_table(skel::MacroSkeleton)
    T = zeros(Int32, length(skel.macro_edges), 7)
    for (i, edge) in enumerate(skel.macro_edges)
        I, J = edge.cells
        z1, z2 = edge.macro_vertices
        T[i, 1] = Int32(edge.id)
        T[i, 2] = edge.kind == :interior ? Int32(1) : edge.kind == :boundary ? Int32(2) : Int32(0)
        T[i, 3] = Int32(I)
        T[i, 4] = Int32(J)
        T[i, 5] = Int32(edge.entity)
        T[i, 6] = Int32(z1)
        T[i, 7] = Int32(z2)
    end
    return T
end

function _macro_edge_faces(skel::MacroSkeleton)
    C = Matrix{Any}(undef, length(skel.macro_edges), 1)
    for (i, edge) in enumerate(skel.macro_edges)
        C[i, 1] = Int32.(edge.faces)
    end
    return C
end

function _macro_edge_parent_edges(skel::MacroSkeleton, coarse_edge_to_parent_edge::AbstractVector{<:Integer})
    C = Matrix{Any}(undef, length(skel.macro_edges), 1)
    for (i, edge) in enumerate(skel.macro_edges)
        C[i, 1] = Int32[coarse_edge_to_parent_edge[Int(eH)] for eH in edge.faces]
    end
    return C
end

function _macro_edge_vertices(skel::MacroSkeleton)
    C = Matrix{Any}(undef, length(skel.macro_edges), 1)
    for (i, edge) in enumerate(skel.macro_edges)
        C[i, 1] = Int32.(edge.vertices)
    end
    return C
end

function _macro_edge_coarse_nodes(skel::MacroSkeleton, coarse_edge_to_vertices)
    C = Matrix{Any}(undef, length(skel.macro_edges), 1)
    for (i, edge) in enumerate(skel.macro_edges)
        C[i, 1] = _facet_chain_vertices(edge.faces, coarse_edge_to_vertices)
    end
    return C
end

function _macro_edge_parent_nodes(skel::MacroSkeleton, coarse_edge_to_vertices, coarse_node_to_parent_node)
    C = Matrix{Any}(undef, length(skel.macro_edges), 1)
    for (i, edge) in enumerate(skel.macro_edges)
        coarse_nodes = _facet_chain_vertices(edge.faces, coarse_edge_to_vertices)
        C[i, 1] = Int32[coarse_node_to_parent_node[Int(zH)] for zH in coarse_nodes]
    end
    return C
end

function _macro_edge_measure(skel::MacroSkeleton, coarse_model::PolytopalDiscreteModel)
    topo = get_grid_topology(coarse_model)
    edge_to_vertices = get_faces(topo, 1, 0)
    coords = get_vertex_coordinates(topo)
    dim = num_dims(coarse_model)
    measures = zeros(Float64, length(skel.macro_edges))
    for (i, edge) in enumerate(skel.macro_edges)
        measures[i] = _facet_chain_length(edge.faces, edge_to_vertices, coords, dim)
    end
    return measures
end

function _macro_vertices(skel::MacroSkeleton)
    vertices = Int32[]
    for cell_vertices in skel.cell_to_macro_vertices
        append!(vertices, cell_vertices)
    end
    sort!(vertices); unique!(vertices)
    return vertices
end

# --------------------------------------------------------------------------
# Generic model export
# --------------------------------------------------------------------------

function _model_to_mat(model::PolytopalDiscreteModel)
    dim = num_dims(model)
    topo = get_grid_topology(model)
    labels = get_face_labeling(model)

    out = Dict{String,Any}()
    out["node"] = _node_matrix(model)
    out["elem"] = _table_to_cellarray(get_faces(topo, dim, 0))
    out["edge"] = _table_to_cellarray(get_faces(topo, 1, 0))
    out["cell_to_edges"] = _table_to_cellarray(get_faces(topo, dim, 1))
    out["edge_to_cells"] = _table_to_cellarray(get_faces(topo, 1, dim))
    out["edge_entity"] = Int32.(get_face_entity(labels, 1))
    out["boundary_entities"] = Int32.(get_tag_entities(labels, "boundary"))
    out["interior_entities"] = Int32.(get_tag_entities(labels, "interior"))
    out["dim"] = Int32(dim)
    out["num_nodes"] = Int32(size(out["node"], 1))
    out["num_cells"] = Int32(num_cells(model))
    out["num_edges"] = Int32(length(get_faces(topo, 1, 0)))
    return out
end

function _node_matrix(model::PolytopalDiscreteModel)
    dim = num_dims(model)
    coords = get_vertex_coordinates(get_grid_topology(model))
    node = zeros(Float64, length(coords), dim)
    for i in eachindex(coords)
        for d in 1:dim
            node[i, d] = Float64(coords[i][d])
        end
    end
    return node
end

function _node_submatrix(model::PolytopalDiscreteModel, ids::AbstractVector{<:Integer})
    dim = num_dims(model)
    coords = get_vertex_coordinates(get_grid_topology(model))
    X = zeros(Float64, length(ids), dim)
    for (i, id) in enumerate(ids)
        x = coords[Int(id)]
        for d in 1:dim
            X[i, d] = Float64(x[d])
        end
    end
    return X
end

# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

_num_vertices(model::PolytopalDiscreteModel) = length(get_vertex_coordinates(get_grid_topology(model)))
_num_edges(model::PolytopalDiscreteModel) = length(get_faces(get_grid_topology(model), 1, 0))

function _edge_key(a::Integer, b::Integer)
    ia = Int(a); ib = Int(b)
    return ia < ib ? (ia, ib) : (ib, ia)
end

function _edge_endpoint_lookup(model::PolytopalDiscreteModel)
    edge_to_vertices = get_faces(get_grid_topology(model), 1, 0)
    lookup = Dict{Tuple{Int,Int},Int}()
    for e in 1:length(edge_to_vertices)
        z1, z2 = view(edge_to_vertices, e)
        lookup[_edge_key(Int(z1), Int(z2))] = e
    end
    return lookup
end

function _inverse_vector_map(local_to_parent::AbstractVector{<:Integer}, nparent::Integer)
    parent_to_local = zeros(Int32, nparent)
    for (local_id, parent_id) in enumerate(local_to_parent)
        parent_to_local[Int(parent_id)] = Int32(local_id)
    end
    return parent_to_local
end

function _mapping_pairs(local_to_parent::AbstractVector{<:Integer})
    pairs = zeros(Int32, length(local_to_parent), 2)
    for (local_id, parent_id) in enumerate(local_to_parent)
        pairs[local_id, 1] = Int32(parent_id)
        pairs[local_id, 2] = Int32(local_id)
    end
    return pairs
end

function _pairs_to_dict(pairs)
    d = Dict{Int,Int}()
    for i in axes(pairs, 1)
        d[Int(pairs[i, 1])] = Int(pairs[i, 2])
    end
    return d
end

function _facet_chain_vertices(faces, facet_to_vertices)
    isempty(faces) && return Int32[]
    if length(faces) == 1
        return Int32.(collect(view(facet_to_vertices, Int(only(faces)))))
    end

    v1 = collect(view(facet_to_vertices, Int(faces[1])))
    v2 = collect(view(facet_to_vertices, Int(faces[2])))
    start = setdiff(v1, v2)
    shared = intersect(v1, v2)
    length(start) == 1 || error("Could not determine start vertex of face chain.")
    length(shared) == 1 || error("Consecutive faces do not share exactly one vertex.")

    chain = Int32[Int32(only(start)), Int32(only(shared))]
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
        push!(chain, Int32(nxt))
        prev = nxt
    end

    return chain
end

function _facet_chain_length(faces, facet_to_vertices, vertex_coordinates, dim::Integer)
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

function _table_to_cellarray(tab)
    C = Matrix{Any}(undef, length(tab), 1)
    for i in 1:length(tab)
        C[i, 1] = Int32.(collect(view(tab, i)))
    end
    return C
end

function _vector_of_vectors_to_cellarray(vv)
    C = Matrix{Any}(undef, length(vv), 1)
    for i in eachindex(vv)
        C[i, 1] = Int32.(vv[i])
    end
    return C
end
