struct MacroEdge
    id::Int32
    kind::Symbol                # :boundary, :interior
    cells::NTuple{2, Int32}     # (I, J) for interior, (I, 0) for boundary
    entity::Int32               # boundary/interior entity from FaceLabeling
    faces::Vector{Int32}        # order 1-faces of coarse_model
    vertices::Vector{Int32}     # ordered 0-faces of coarse_model
end

struct MacroSkeleton
    macro_edges::Vector{MacroEdge}
    face_to_macro_edge::Vector{Int32} # mapping from 1-face id to macro edge id
    cell_to_macro_edge::Vector{Vector{Int32}} # mapping from cell id to macro edge id (ordered)
    cell_to_orientations::Vector{Vector{Int8}} # Same shape as cell_to_macro_edge, with entries in {-1, 1} for orientation. +1 if the order of the macro edge's vertices matches that of the cell's faces, -1 otherwise.
end

function build_macro_skeleton(coarse_model::PolytopalDiscreteModel; boundary_clip = true, boundary_clip_factor = 1.0)
    
    # topology and labels
    topo = get_grid_topology(coarse_model)
    labels = get_face_labeling(coarse_model)

    cell_to_facets     = get_faces(topo, 2, 1)
    facet_to_cells     = get_faces(topo, 1, 2)
    facet_to_vertices  = get_faces(topo, 1, 0)

    facet_to_entity = get_face_entity(labels, 1)

    interior_entities = get_tag_entities(labels, "interior")
    boundary_entities = get_tag_entities(labels, "boundary")

    # group 1-faces by macro interface key (e.g. all faces separating macro-cells I and J are placed in the same group)
    groups = group_fine_faces_by_adjacent_macro_cells(facet_to_cells, facet_to_entity, interior_entities, boundary_entities) # key -> all 1-faces with same macro-interface key

    # connected components of each group give the distinct chains of 1-faces that form macro-edges.
    components = get_connected_face_components(groups, topo)  # key -> connected components of those 1-faces

    # order components using owner-cell ordering
    ordered_components = order_components_using_owner_cell(components, cell_to_facets, facet_to_cells, facet_to_vertices)

    # split long boundary components
    processed_components = split_boundary_components(ordered_components, coarse_model, topo, facet_to_vertices; boundary_clip = boundary_clip, boundary_clip_factor = boundary_clip_factor) # split long boundary chains into shorter pieces to prevent very long macro-edges
   
    # create MacroEdge objects and face_to_macro_edge mapping
    macro_edges, facet_to_macro_edge = build_macro_edges(processed_components, facet_to_cells) # build MacroEdge structs and mapping from 1-face id to macro edge id

    # create cell_to_macro_edge mapping and cell_to_orientations
    cell_to_macro_edges, cell_to_orientations = build_cell_to_macro_edges(macro_edges, facet_to_macro_edge, cell_to_facets, cell_to_vertices)

    # return MacroSkeleton
    return MacroSkeleton(macro_edges, facet_to_macro_edge, cell_to_macro_edges, cell_to_orientations)
end

"""
 Groups collects all 1-faces with the same macro-interface key.
 For example, all faces separating macro-cells I and J are placed
 in the same group.
"""
function group_fine_faces_by_adjacent_macro_cells(facet_to_cells, facet_to_entity, interior_entities, boundary_entities)
    groups = Dict{Tuple,Vector{Int}}()

    for (facet_id, cells) in enumerate(facet_to_cells)
        
        entity = facet_to_entity[facet_id]

        if entity in interior_entities

            # Interior 1-face in 2D should be shared by two coarse-cells
            length(cells) == 2 || error("Interior facet $facet_id does not have exactly 2 adjacent cells.")

            I,J = cells
            # Use min/max so that the interface (I,J) and (J,I) get the same key
            key = (:interior, min(I,J), max(I,J), entity)

        elseif entity in boundary_entities

            # Boundary 1-face in 2D should be shared by exactly one coarse-cell
            length(cells) == 1 || error("Boundary facet $facet_id does not have exactly 1 adjacent cell.")

            I = only(cells)
            key = (:boundary, I, 0, entity)

        else
            error("Facet $facet_id has unrecognized entity $entity.")
        end

        push!(get!(groups, key, Int[]), facet_id)
    end

    return groups
end




"""
 A single group may contain multiple disconnected chains.
 Example: if a macro-cell touches both the outer boundary and the
 boundary of a hole, and both are tagged simply as "boundary", then all
 those 1-faces have the same key (:boundary, I, 0, entity). The group
 contains both pieces, but they are not connected. Taking connected
 components separates them into distinct macro-edges.
"""    
function get_connected_face_components(groups, topo)

    facet_graph = compute_graph(topo, 1, 0; self_loops=false) # rows = faces, cols = vertices, nonzero entries indicate face-vertex adjacency

    # For each group of 1-faces with the same macro-interface key, restrict
    # the global face adjacency graph to only those faces. The connected
    # components of this restricted graph are precisely the connected chains
    # of 1-faces belonging to that macro-interface.
    group_components = Dict{Tuple,Vector{Vector{Int}}}()

    for (key, facets) in groups
        local_graph = SimpleGraph(facet_graph[facets, facets]) # restrict global facet adjacency graph to facets in this group
        # connected_components returns components in local numbering.
        # For example, a component [1,3,4] means faces[1], faces[3], faces[4]
        # form one connected chain.
        comps_local = connected_components(local_graph) 
        group_components[key] = [facets[comp] for comp in comps_local] # Convert local component indices back to global coarse-model 1-face ids
    end
    return group_components
end

function order_components_using_owner_cell(components, cell_to_facets, facet_to_cells, facet_to_vertices)
    
    ordered_components = Dict{Tuple,Vector{Tuple{Vector{Int},Vector{Int}}}}()
    for (key, comps) in components
        owner_cell = key[2] # the coarse cell that owns this macro edge (true for both boundary and interior entities, however for interior entities orientation might not be correct, which will be fixed later on)
        ordered_components[key] = Tuple{Vector{Int},Vector{Int}}[]

        for comp_faces in comps
            ordered_facets, ordered_vertices = _order_components_using_owner_cell(comp_faces, owner_cell, cell_to_facets, facet_to_vertices, length(facet_to_cells))
            push!(ordered_components[key], (ordered_facets, ordered_vertices))
        end
    end
    return ordered_components
end

function _order_components_using_owner_cell(comp_faces, owner_cell, cell_to_facets, facet_to_vertices, num_facets)

    ordered_cell_facets = view(cell_to_facets, owner_cell)

    in_component = falses(num_facets)
    in_component[comp_faces] .= true

    mask = lazy_map(Reindex(in_component), ordered_cell_facets) # mask tells us which of the owner cell's facets belong to this component
    local_positions = findall(collect(mask))

    length(local_positions) == length(comp_faces) ||
        error("Could not locate all component faces on owner cell $owner_cell.")

    # Restrict the ordered cell boundary to this component.
    ordered_faces = collect(view(ordered_cell_facets, local_positions))    

    # The following is needed because is Gridap the logic
    # ordered_cell_facets[p] connects ordered_cell_vertices[p] -> ordered_cell_vertices[p+1]
    # is not true (atleast in our case)
    ordered_vertices = ordered_vertices_from_ordered_faces(ordered_faces, facet_to_vertices)  

    return ordered_faces, ordered_vertices
end

function ordered_vertices_from_ordered_faces(ordered_faces::Vector{Int}, facet_to_vertices)
    isempty(ordered_faces) && return Int[]

    # One-face macro-edge: just use the two vertices of that face.
    if length(ordered_faces) == 1
        return collect(Int, facet_to_vertices[only(ordered_faces)])
    end

    f1 = ordered_faces[1]
    f2 = ordered_faces[2]

    a, b = facet_to_vertices[f1]
    c, d = facet_to_vertices[f2]

    # Orient the first face so that its second vertex is the vertex
    # shared with the second face.
    if a == c || a == d
        vertices = Int[b, a]
    elseif b == c || b == d
        vertices = Int[a, b]
    else
        error("First two faces $f1 and $f2 are not connected.")
    end

    # Append one new vertex for each subsequent face.
    for f in ordered_faces[2:end]
        p, q = facet_to_vertices[f]

        if vertices[end] == p
            push!(vertices, q)
        elseif vertices[end] == q
            push!(vertices, p)
        else
            error("Face $f does not continue the ordered chain.")
        end
    end

    return vertices
end


"""
 While creating MacroEdge objects, we also fill face_to_macro_edge,
 which is the inverse map from each 1-face of coarse_model to the
 compressed macro-edge containing it.

 Thus: macro_edges[m].faces
       gives the 1-faces of coarse_model contained in macro-edge m, while
       face_to_macro_edge[F]
       gives the macro-edge containing the 1-face F.
"""

function build_macro_edges(ordered_components, facet_to_cells)

    num_faces =length(facet_to_cells)
    macro_edges = MacroEdge[]
    face_to_macro_edge = zeros(Int32, num_faces)

    for (key, ordered_components) in ordered_components

        kind = key[1]       # :boundary or :interior
        I = Int32(key[2])
        J = Int32(key[3])
        ent = Int32(key[4])

        for (ordered_faces, ordered_vertices) in ordered_components

            macro_edge_id = Int32(length(macro_edges) + 1)

            facets   = Int32.(ordered_faces)
            vertices = Int32.(ordered_vertices) 

            edge = MacroEdge(macro_edge_id, kind, (I,J), ent, facets, vertices)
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

function get_measure(ordered_facets::Vector{Int}, facet_to_vertices, vertex_coordinates)
    return sum(ordered_facets) do f
        v1, v2 = facet_to_vertices[f]
        norm(vertex_coordinates[v2] - vertex_coordinates[v1])
    end
end

"""
 Walk along the ordered chain of boundary faces, keeping track of the cumulative length. 
 Whenever the cumulative length exceeds H, we cut and start a new piece. 
 This prevents macro-edges from having very long boundary chains.
"""
function split_boundary_components(ordered_components, coarse_model, topo, facet_to_vertices; boundary_clip::Bool = true, boundary_clip_factor::Real = 1.0)

    vertex_coordinates = get_vertex_coordinates(topo)
    polys = get_polytopes(coarse_model)
    cell_diamters = map(get_diameter, polys)

    processed_components = Dict{Tuple,Vector{Tuple{Vector{Int},Vector{Int}}}}()

    for (key, comps) in ordered_components
        kind = key[1]
        I    = key[2]
        
        processed_components[key] = Tuple{Vector{Int},Vector{Int}}[]

        for (ordered_facets, ordered_vertices) in comps
            if kind == :boundary && boundary_clip
                H = cell_diamters[I]
                pieces = _split_boundary_component(ordered_facets, ordered_vertices, H, vertex_coordinates; boundary_clip_factor = boundary_clip_factor)
                append!(processed_components[key], pieces)           
            else
                push!(processed_components[key], (ordered_facets, ordered_vertices))
            end
        end
    end

    return processed_components
end


function _split_boundary_component(ordered_facets::Vector{Int}, ordered_vertices::Vector{Int}, H::Real, vertex_coordinates::Vector{VectorValue{2,Float64}}; boundary_clip_factor::Real = 1.0)

    piece = Tuple{Vector{Int},Vector{Int}}

    isempty(ordered_facets) && return Tuple{Vector{Int},Vector{Int}}[]
    
    Lmax = boundary_clip_factor * H
    Lmax <= 0 && return[(ordered_facets, ordered_vertices)]

    L = get_measure(ordered_facets, facet_to_vertices, vertex_coordinates)
    L <= Lmax && return [(ordered_facets, ordered_vertices)]

    cuts = Int[1]
    current_length = 0.0

    for (k, (v1, v2)) in enumerate(zip(ordered_vertices, Iterators.drop(ordered_vertices,1))) # [v1, v2, v3, v4] -> (v1,v2), (v2,v3), (v3,v4), ... w/o allocating new array

        edge_length = norm(vertex_coordinates[v2] - vertex_coordinates[v1])

        # If adding this edge exceeds the maximum allowed length, we cut here and start a new piece.
        if current_length > 0 && current_length + edge_length > Lmax
            push!(cuts, k)
            current_length = 0
        end

        current_length += edge_length
    end

    push!(cuts, length(ordered_facets) + 1)
    return piece[(ordered_facets[cuts[r] : cuts[r+1]-1],ordered_vertices[cuts[r] : cuts[r+1]]) for r in 1:length(cuts)-1] # 
end

"""
 
 Assumption we use while compressing edge_ids:-
  For a valid macro-skeleton, each macro-edge should appear as one
 connected block along the boundary of a given macro-cell, possibly split
  only by the artificial start/end of the cyclic cell ordering. Therefore
 `unique` should preserve the correct macro-edge boundary order.

  If the same macro-edge id appears in two genuinely separated places on
  the same cell boundary, then `unique` would hide a topological issue in
  the macro-edge construction or in the cell-boundary ordering. 
  But currently i resist incoroporating this (Ostrich Algorithm)  

"""
function build_cell_to_macro_edges(macro_edges::Vector{MacroEdge}, facet_to_macro_edge::Vector{Int32}, cell_to_facets, cell_to_vertices)

    num_cells = length(cell_to_facets)
    cell_to_macro_edges = [Int32[] for _ in 1:num_cells]
    cell_to_orientations = [Int8[] for _ in 1:num_cells]

    for cell_id in 1:num_cells

        ordered_cell_facets = view(cell_to_facets, cell_id)
        ordered_cell_vertices = view(cell_to_vertices, cell_id)

        # Replace each 1-face on the cell boundary by the macro-edge containing it
        edge_ids = collect(lazy_map(Reindex(facet_to_macro_edge), ordered_cell_facets))

        # Collapse repeated entries coming from several consecutive 1-faces belonging to the same macro-edge
        compressed_edge_ids = unique(edge_ids)

        orientations = Int8[]

        for edge_id in compressed_edge_ids

            edge = macro_edges[Int(edge_id)]
            orientation = macro_edge_orientation_in_cell(edge, cell_id)
            push!(orientations, orientation)
        end

        cell_to_macro_edges[cell_id]  = compressed_edge_ids
        cell_to_orientations[cell_id] = orientations
    end

    return cell_to_macro_edges, cell_to_orientations
end

function macro_edge_orientation_in_cell(edge::MacroEdge, cell_id::Int)
    I, J = edge.cells

    if cell_id == I
        return Int8(1)
    elseif edge.kind == :interior && cell_id == J
        return Int8(-1)
    else
        error("Macro-edge $(edge.id) is not incident to cell $cell_id.")
    end
end