struct MacroEdge
    id::Int32
    kind::Symbol                # :boundary, :interior
    cells::NTuple{2, Int32}     # (I, J) for interior, (I, 0) for boundary
    entity::Int32               # boundary/interior entity from FaceLabeling
    macro_vertices::NTuple{2, Int32}  # endpoint macro-vertex ids
    faces::Vector{Int32}        # ordered 1-faces of coarse_model; source of truth
    vertices::Vector{Int32}     # currently not used; kept for future vertex-chain reconstruction
end

struct MacroSkeleton
    macro_edges::Vector{MacroEdge}
    face_to_macro_edge::Vector{Int32}           # mapping from 1-face id to macro-edge id
    cell_to_macro_edges::Vector{Vector{Int32}}  # ordered macro-edge ids on each cell boundary
    cell_to_macro_vertices::Vector{Vector{Int32}} # ordered macro-vertex ids on each cell boundary
    cell_to_orientations::Vector{Vector{Int8}}  # same shape as cell_to_macro_edges; entries in {-1, 1}
end

function build_macro_skeleton(coarse_model::PolytopalDiscreteModel; boundary_clip = true, boundary_clip_factor = 0.75)
    # topology and labels
    topo = get_grid_topology(coarse_model)
    labels = get_face_labeling(coarse_model)

    cell_to_facets    = get_faces(topo, 2, 1)
    facet_to_cells    = get_faces(topo, 1, 2)
    facet_to_vertices = get_faces(topo, 1, 0)
    cell_to_vertices   = get_faces(topo, 2, 0)

    facet_to_entity = get_face_entity(labels, 1)

    interior_entities = get_tag_entities(labels, "interior")
    boundary_entities = get_tag_entities(labels, "boundary")

    # group 1-faces by macro interface key
    groups = group_fine_faces_by_adjacent_macro_cells(
        cell_to_facets,
        facet_to_cells,
        facet_to_entity,
        interior_entities,
        boundary_entities,
    )

    # order each connected component by restricting the already ordered boundary of its owner macro-cell
    ordered_components = groups_to_ordered_components(groups, facet_to_vertices)


    # split long boundary components; components remain face chains
    processed_components = split_boundary_components(
        ordered_components,
        coarse_model,
        topo,
        facet_to_vertices;
        boundary_clip = boundary_clip,
        boundary_clip_factor = boundary_clip_factor,
    )

    # create MacroEdge objects and face_to_macro_edge mapping
    macro_edges, facet_to_macro_edge = build_macro_edges(processed_components, facet_to_cells, facet_to_vertices)

    # create cell_to_macro_edges mapping and cell_to_orientations
    cell_to_macro_edges, cell_to_orientations = build_cell_to_macro_edges(
        macro_edges,
        facet_to_macro_edge,
        cell_to_facets,
    )

    num_vertices = length(get_vertex_coordinates(topo))

    # create cell_to_macro_vertices mapping by collecting macro-vertices from the cell boundary
    cell_to_macro_vertices = build_cell_to_macro_vertices(
        macro_edges,
        cell_to_vertices,
        num_vertices,
    )

    return MacroSkeleton(macro_edges, facet_to_macro_edge, cell_to_macro_edges, cell_to_macro_vertices, cell_to_orientations)
end

"""
Collect ordered macro-edge face chains directly from the coarse-model
cell-boundary ordering.

The important point is that we loop over `cell_to_facets[cell_id]`,
not over global facet ids. Therefore, faces are inserted in the order
inherited from the owner macro-cell.

Assumption:
    For each macro-interface key, the corresponding faces form one
    connected ordered chain in the owner-cell ordering.
"""
function group_fine_faces_by_adjacent_macro_cells(
    cell_to_facets,
    facet_to_cells,
    facet_to_entity,
    interior_entities,
    boundary_entities,
)
    groups = Dict{Tuple,Vector{Int}}()
    num_cells = length(cell_to_facets)

    for cell_id in 1:num_cells

        for facet_id in cell_to_facets[cell_id]

            entity = facet_to_entity[facet_id]
            cells = facet_to_cells[facet_id]

            if entity in interior_entities

                length(cells) == 2 ||
                    error("Interior facet $facet_id does not have exactly 2 adjacent cells.")

                I, J = cells

                owner = min(I, J)

                # Insert the interior facet only from the chosen owner cell.
                # This avoids adding the same facet twice.
                cell_id == owner || continue

                key = (:interior, min(I, J), max(I, J), entity)

            elseif entity in boundary_entities

                length(cells) == 1 ||
                    error("Boundary facet $facet_id does not have exactly 1 adjacent cell.")

                I = only(cells)

                # Boundary facet is inserted from its unique adjacent cell.
                cell_id == I || continue

                key = (:boundary, I, 0, entity)

            else

                error("Facet $facet_id has unrecognized entity $entity.")

            end

            push!(get!(groups, key, Int[]), Int(facet_id))
        end
    end

    return groups
end


"""
While creating MacroEdge objects, we also fill face_to_macro_edge,
which is the inverse map from each 1-face of coarse_model to the
compressed macro-edge containing it.

Thus: macro_edges[m].faces gives the 1-faces of coarse_model contained
in macro-edge m, while face_to_macro_edge[F] gives the macro-edge
containing the 1-face F.
"""
function build_macro_edges(ordered_components, facet_to_cells, facet_to_vertices)
    num_faces = length(facet_to_cells)
    macro_edges = MacroEdge[]
    face_to_macro_edge = zeros(Int32, num_faces)

    for (key, comps) in ordered_components
        kind = key[1]
        I = Int32(key[2])
        J = Int32(key[3])
        ent = Int32(key[4])

        for ordered_faces in comps
            macro_edge_id = Int32(length(macro_edges) + 1)

            facets = Int32.(ordered_faces)
            macro_vertices = macro_vertices_from_facets(facets, facet_to_vertices)

            # The face chain is the source of truth. 
            vertices = Int32[]

            # edge = MacroEdge(macro_edge_id, kind, (I, J), ent, macro_vertices, facets, vertices)
            edge = MacroEdge(macro_edge_id, kind, (I, J), ent, macro_vertices, facets, vertices)
            push!(macro_edges, edge)

            # Every 1-face of coarse_model should belong to exactly one macro-edge.
            if any(face_to_macro_edge[ordered_faces] .!= 0)
                error("Some faces are already assigned to a macro-edge.")
            end

            face_to_macro_edge[ordered_faces] .= macro_edge_id
        end
    end

    return macro_edges, face_to_macro_edge
end

function get_measure(ordered_facets, facet_to_vertices, vertex_coordinates)
    return sum(ordered_facets) do f
        v1, v2 = facet_to_vertices[f]
        norm(vertex_coordinates[v2] - vertex_coordinates[v1])
    end
end

"""
Walk along the ordered chain of boundary faces, keeping track of the
cumulative length. Whenever adding the next face exceeds the prescribed
threshold, cut and start a new piece. This prevents boundary macro-edges
from becoming very long.

The input and output are face chains only. This keeps boundary splitting
independent of any vertex-chain reconstruction.
"""
function split_boundary_components(
    ordered_components,
    coarse_model,
    topo,
    facet_to_vertices;
    boundary_clip::Bool = true,
    boundary_clip_factor::Real = 1.0,
)
    vertex_coordinates = get_vertex_coordinates(topo)
    polys = get_polytopes(coarse_model)
    cell_diameters = map(get_diameter, polys)

    processed_components = Dict{Tuple,Vector{Vector{Int}}}()

    for (key, comps) in ordered_components
        kind = key[1]
        I = key[2]

        processed_components[key] = Vector{Int}[]

        for ordered_facets in comps
            if kind == :boundary && boundary_clip
                H = cell_diameters[I]
                pieces = _split_boundary_component(
                    ordered_facets,
                    H,
                    facet_to_vertices,
                    vertex_coordinates;
                    boundary_clip_factor = boundary_clip_factor,
                )
                append!(processed_components[key], pieces)
            else
                push!(processed_components[key], ordered_facets)
            end
        end
    end

    return processed_components
end

function _split_boundary_component(
    ordered_facets,
    H::Real,
    facet_to_vertices,
    vertex_coordinates;
    boundary_clip_factor::Real = 1.0,
)
    isempty(ordered_facets) && return Vector{Int}[]

    Lmax = boundary_clip_factor * H
    Lmax <= 0 && return [ordered_facets]

    L = get_measure(ordered_facets, facet_to_vertices, vertex_coordinates)
    L <= Lmax && return [ordered_facets]

    cuts = Int[1]
    current_length = 0.0

    for (k, f) in enumerate(ordered_facets)
        v1, v2 = facet_to_vertices[f]
        edge_length = norm(vertex_coordinates[v2] - vertex_coordinates[v1])

        # If adding this face exceeds the maximum allowed length, cut here
        # and start a new piece.
        if current_length > 0 && current_length + edge_length > Lmax
            push!(cuts, k)
            current_length = 0.0
        end

        current_length += edge_length
    end

    push!(cuts, length(ordered_facets) + 1)

    pieces = Vector{Int}[]

    for r in 1:(length(cuts)-1)
        i = cuts[r]
        j = cuts[r+1] - 1
        push!(pieces, ordered_facets[i:j])
    end

    return pieces
end

"""
Assumption used while compressing edge_ids:

For a valid macro-skeleton, each macro-edge should appear as one connected
block along the boundary of a given macro-cell, possibly split only by the
artificial start/end of the cyclic cell ordering. Therefore `unique` should
preserve the correct macro-edge boundary order.

If the same macro-edge id appears in two genuinely separated places on the
same cell boundary, then `unique` would hide a topological issue in the
macro-edge construction or in the cell-boundary ordering.
"""
function build_cell_to_macro_edges(macro_edges::Vector{MacroEdge}, facet_to_macro_edge::Vector{Int32}, cell_to_facets)
    num_cells = length(cell_to_facets)
    cell_to_macro_edges = [Int32[] for _ in 1:num_cells]
    cell_to_orientations = [Int8[] for _ in 1:num_cells]

    for cell_id in 1:num_cells
        ordered_cell_facets = view(cell_to_facets, cell_id)

        # Replace each 1-face on the cell boundary by the macro-edge containing it.
        edge_ids = collect(lazy_map(Reindex(facet_to_macro_edge), ordered_cell_facets))

        # Collapse repeated entries coming from several consecutive 1-faces
        # belonging to the same macro-edge.
        compressed_edge_ids = unique(edge_ids)

        orientations = Int8[]

        for edge_id in compressed_edge_ids
            edge = macro_edges[Int(edge_id)]
            orientation = macro_edge_orientation_in_cell(edge, cell_id)
            push!(orientations, orientation)
        end

        cell_to_macro_edges[cell_id] = compressed_edge_ids
        cell_to_orientations[cell_id] = orientations
    end

    return cell_to_macro_edges, cell_to_orientations
end

function macro_edge_orientation_in_cell(edge::MacroEdge, cell_id::Integer)
    I, J = edge.cells

    if cell_id == I
        return Int8(1)
    elseif edge.kind == :interior && cell_id == J
        return Int8(-1)
    else
        error("Macro-edge $(edge.id) is not incident to cell $cell_id.")
    end
end

"""
Return endpoint macro-vertex ids of an ordered macro-edge face chain.

Convention:
    macro-vertex id == coarse_model vertex id.

For a one-face macro-edge, both endpoints of that face are the
macro-vertices. For a longer chain, the start macro-vertex is the
endpoint of the first face not shared with the second face, and the end
macro-vertex is the endpoint of the last face not shared with the
previous face.
"""
function macro_vertices_from_facets(facets, facet_to_vertices)
    selected_faces = length(facets) == 1 ? facets : facets[[1, 2, end-1, end]]

    selected_vertices = map(f -> collect(Int32, facet_to_vertices[Int(f)]), selected_faces)

    if length(selected_vertices) == 1
        v = only(selected_vertices)
        return (v[1], v[2])
    end

    z_start = only(setdiff(selected_vertices[1], selected_vertices[2]))
    z_end   = only(setdiff(selected_vertices[end], selected_vertices[end-1]))

    return (z_start, z_end)
end


"""
Return true if two coarse-model 1-faces share a coarse-model vertex.

This is used only as a local consistency check for an ordered face chain:
two consecutive faces in a valid macro-edge chain should share exactly
one endpoint.
"""
function share_vertex(f1, f2, facet_to_vertices)
    v1 = facet_to_vertices[Int(f1)]
    v2 = facet_to_vertices[Int(f2)]

    return !isempty(intersect(v1, v2))
end

"""
Repair the linear ordering of a macro-edge face chain if it crosses the
artificial start/end of the owner cell's cyclic boundary ordering.

Background:
    The coarse model stores the boundary facets of a cell as a linear list,

        cell_to_facets[I] = [f1, f2, ..., f11, f12]

    but geometrically this is a cyclic boundary:

        f1 -> f2 -> ... -> f12 -> f1.

    Suppose one macro-edge is the connected chain

        f10 -> f11 -> f12 -> f1 -> f2.

    If we collect this chain by walking the linear list, we may obtain

        [f1, f2, f10, f11, f12].

    This list has one artificial break: f2 and f10 do not share a vertex.
    The correct linear representation is obtained by rotating after that
    break:

        [f10, f11, f12, f1, f2].

Assumption:
    The input `faces` already comes from the owner-cell boundary ordering.
    Therefore, if the chain is valid, it has either no break or exactly one
    artificial cyclic break. More than one break indicates that the group is
    not a single ordered macro-edge chain.
"""
function rotate_group_if_needed(faces, facet_to_vertices)
    length(faces) <= 2 && return faces

    breaks = findall(1:(length(faces)-1)) do i
        !share_vertex(faces[i], faces[i+1], facet_to_vertices)
    end

    isempty(breaks) && return faces

    length(breaks) == 1 ||
        error("Face group has more than one break; cannot repair by cyclic rotation.")

    i = only(breaks)

    return vcat(faces[i+1:end], faces[1:i])
end

"""
Convert grouped face chains into ordered macro-edge components.

The grouping step already inserts faces by walking `cell_to_facets[cell_id]`,
so each group inherits the owner cell's boundary ordering. However, the
cell boundary is cyclic while `cell_to_facets[cell_id]` is stored as a
linear array. Therefore, a connected macro-edge may cross the artificial
start/end of this array.

Example:
    Stored owner-cell boundary:

        [f1, f2, f3, ..., f10, f11, f12]

    True macro-edge chain:

        f10 -> f11 -> f12 -> f1 -> f2

    Linear collection may give:

        [f1, f2, f10, f11, f12]

    Since f2 and f10 do not share a vertex, `rotate_group_if_needed`
    rotates the list to:

        [f10, f11, f12, f1, f2].

The output has the same shape expected by the later routines:

    ordered_components[key] = [ordered_face_chain]

where each ordered face chain is a vector of coarse-model 1-face ids.
"""
function groups_to_ordered_components(groups, facet_to_vertices)
    ordered_components = Dict{Tuple,Vector{Vector{Int}}}()

    for (key, faces) in groups
        ordered_faces = rotate_group_if_needed(faces, facet_to_vertices)
        ordered_components[key] = [ordered_faces]
    end

    return ordered_components
end


"""
Build the ordered macro-vertex connectivity of each macro-cell.
"""
function build_cell_to_macro_vertices(macro_edges::Vector{MacroEdge}, cell_to_vertices, num_vertices::Int)
    is_macro_vertex = falses(num_vertices)

    for edge in macro_edges
        z1, z2 = edge.macro_vertices
        is_macro_vertex[Int(z1)] = true
        is_macro_vertex[Int(z2)] = true
    end

    cell_to_macro_vertices = [Int32[] for _ in 1:length(cell_to_vertices)]

    for cell_id in 1:length(cell_to_vertices)
        ordered_cell_vertices = view(cell_to_vertices, cell_id)

        cell_to_macro_vertices[cell_id] =
            Int32[v for v in ordered_cell_vertices if is_macro_vertex[Int(v)]]
    end

    return cell_to_macro_vertices
end