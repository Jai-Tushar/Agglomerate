using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

path  = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())



H = 1
agglomerated_model = agglomerate(model, H)

coarse_model = agglomerated_model.coarse_model
patch_models = agglomerated_model.patch_models

pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_agg")
writevtk(coarse_model,pathfig)

using Gridap.Geometry: get_grid_topology, get_faces, get_face_labeling, get_face_entity, get_tag_entities

topo = get_grid_topology(coarse_model)
labels = get_face_labeling(coarse_model)

cell_to_facets    = get_faces(topo, 2, 1)
facet_to_cells    = get_faces(topo, 1, 2)
facet_to_vertices = get_faces(topo, 1, 0)
cell_to_vertices  = get_faces(topo, 2, 0)

facet_to_entity = get_face_entity(labels, 1)

interior_entities = get_tag_entities(labels, "interior")
boundary_entities = get_tag_entities(labels, "boundary")

groups = group_fine_faces_by_adjacent_macro_cells(facet_to_cells, facet_to_entity, interior_entities, boundary_entities)
components = get_connected_face_components(groups, topo)
ordered_components = order_components_using_owner_cell(components, cell_to_facets, facet_to_cells, facet_to_vertices)

function build_macro_skeleton(coarse_model::PolytopalDiscreteModel)
    
    topo = get_grid_topology(coarse_model)
    labels = get_face_labeling(coarse_model)

    cell_to_facets    = get_faces(topo, 2, 1)
    facet_to_cells    = get_faces(topo, 1, 2)
    facet_to_vertices = get_faces(topo, 1, 0)

    facet_to_entity = get_face_entity(labels, 1)

    interior_entities = get_tag_entities(labels, "interior")
    boundary_entities = get_tag_entities(labels, "boundary")

    groups = group_fine_faces_by_adjacent_macro_cells(facet_to_cells, facet_to_entity, interior_entities, boundary_entities) # key -> all 1-faces with same macro-interface key
    components = get_connected_face_components(groups, topo)  # key -> connected components of those 1-faces
    ordered_components = order_components_using_owner_cell(components, cell_to_facets, facet_to_cells, facet_to_vertices) # key -> [ordered faces, ordered vertices] for each component

end 

# groups collects all 1-faces with the same macro-interface key.
# For example, all faces separating macro-cells I and J are placed
# in the same group.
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



using Graphs
using Graphs: SimpleGraph, connected_components
using Gridap.Geometry: compute_graph

# A single group may contain multiple disconnected chains.
# Example: if a macro-cell touches both the outer boundary and the
# boundary of a hole, and both are tagged simply as "boundary", then all
# those 1-faces have the same key (:boundary, I, 0, entity). The group
# contains both pieces, but they are not connected. Taking connected
# components separates them into distinct macro-edges.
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


using Gridap.Arrays: lazy_map, Reindex, view


function order_components_using_owner_cell(components, cell_to_facets, facet_to_cells, facet_to_vertices)
    
    ordered_components = Dict{Tuple,Vector{Tuple{Vector{Int},Vector{Int}}}}()
    for (key, comps) in components
        owner_cell = key[2] # the coarse cell that owns this macro edge (true for both boundary and interior entities, however for interior entities orientation might not be correct, which will be fixed later on)
        ordered_components[key] = Tuple{Vector{Int},Vector{Int}}[]

        for comp_faces in comps
            ordered_facets, ordered_vertices = _order_components_using_owner_cell(comp_faces, owner_cell, cell_to_facets, cell_to_vertices, length(facet_to_cells))
            push!(ordered_components[key], (ordered_facets, ordered_vertices))
        end
    end
    return ordered_components
end

function _order_components_using_owner_cell(comp_faces, owner_cell, cell_to_facets, cell_to_vertices, num_facets)

    ordered_cell_facets = view(cell_to_facets, owner_cell)
    ordered_cell_vertices = view(cell_to_vertices, owner_cell)

    in_component = falses(num_facets)
    in_component[comp_faces] .= true

    mask = lazy_map(Reindex(in_component), ordered_cell_facets) # mask tells us which of the owner cell's facets belong to this component
    local_positions = findall(collect(mask))

    length(local_positions) == length(comp_faces) ||
        error("Could not locate all component faces on owner cell $owner_cell.")

    # Restrict the ordered cell boundary to this component.
    ordered_faces = collect(view(ordered_cell_facets, local_positions))    

    ordered_vertices = Int[]  
    if !isempty(local_positions)
        n = length(ordered_cell_facets)

        # First vertex of the first selected local face
        first_position = first(local_positions)
        first_vertex = collect(lazy_map(Reindex(ordered_cell_vertices), [first_position]))
        # End vertices of each selected local face
        next_positions = mod1.(local_positions .+ 1, n)

        next_vertices = collect(lazy_map(Reindex(ordered_cell_vertices), next_positions))
        ordered_vertices = vcat(first_vertex, next_vertices)
    end
    return ordered_faces, ordered_vertices
end