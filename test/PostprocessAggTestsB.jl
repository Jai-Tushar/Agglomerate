using DrWatson
using Agglomerate
using Gridap
using Gridap.Geometry: get_grid_topology, get_faces, get_vertex_coordinates, restrict, Polygon
using Gridap.Geometry: Reindex, compute_graph, orient_nodes_positive, PolytopalDiscreteModel
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling, Point
using Graphs: SimpleGraph, rem_edge!, connected_components, neighbors
using Gridap.Arrays: Table, lazy_map, Broadcasting



"""
    pathfinder(agg_model, mSkel; short_edge_factor = 0.25)

    Build centroid-to-centroid paths using the pathfinder algorithm.
    THh algorithm is a manual BFS (Breadth-First Search) which satisfies certain constraints.

    For each accepted interior macro edge between coarse cells D_i and D_j:
    1. Use seed_cells[i] and seed_cells[j] as source and target.
    2. Work on the full patch partition[i] U partition[j]
    3. Use projection guided path choices
    4. Forbid ureuse of of old path cells, except at current source/target cells.
    5. At source/target cells, forbid reuse of the same facet    
"""
function pathfinder(agg_model::Agglomerate.AgglomerationOutput, mSkel::MacroSkeleton; short_edge_factor = 0.25)

    parent_model = agg_model.parent_model
    coarse_model = agg_model.coarse_model
    partition    = agg_model.partition

    cell_centroids = get_centroid(parent_model, 2)
    seed_cells     = choose_center_cells(agg_model, cell_centroids)

    coarse_topo = get_grid_topology(coarse_model)
    coarse_facet_to_nodes = get_faces(coarse_topo, 1, 0)
    coarse_node_coordinates = get_vertex_coordinates(coarse_topo)

    patch_diameters = [get_patch_diameter(parent_model, partition[i]) for i in eachindex(partition)]

    active_macro_edges = Int32[]
    path_cells = Vector{Vector{Int32}}()
    used_seed_cell_facets = Dict{Int32,Set{Int32}}()
    used_parent_cells = Set{Int32}()

    for k in eachindex(mSkel.macro_edges)

        macro_edge = mSkel.macro_edges[k]
        
        macro_edge.kind == :interior || continue
        i,j = macro_edge.cells
        edge_length = get_measure(macro_edge.faces, coarse_facet_to_nodes, coarse_node_coordinates)
        local_H = min(patch_diameters[i], patch_diameters[j])
        edge_length < short_edge_factor * local_H && continue

        full_patch = Int.(vcat(partition[i], partition[j]))

        path_data = _pathfinder(parent_model, seed_cells[i], seed_cells[j], full_patch, 
                                used_parent_cells, used_seed_cell_facets, cell_centroids)

        path_k = path_data.cells

        union!(used_parent_cells, path_k)
        push!(get!(used_seed_cell_facets, seed_cells[i], Set{Int32}()), path_data.source_facet)
        push!(get!(used_seed_cell_facets, seed_cells[j], Set{Int32}()), path_data.target_facet)
        push!(active_macro_edges, k)
        push!(path_cells, path_k)
    end

    return (active_macro_edges, path_cells)

end

"""
    _pathfinder(parent_model::PolytopalDiscreteModel, source_cell, target_cell, patch, used_parent_cells, used_seed_cell_facets, cell_centroids)

    Find a path from `source_cell` to `target_cell` within the `patch` of parent cells.   
    
    Rules:
    1. A previously used primal cell cannot be used again
    2. Exception to 1, is that current source and target cells may be reused, but not through the same facet as before.
    3. Candidate neighbors are ordered using projection onto the straight segment joining the source and target centroids.

"""
function _pathfinder(parent_model::PolytopalDiscreteModel, source_cell, target_cell, patch, used_parent_cells, used_seed_cell_facets, cell_centroids)
        
    parent_topo = get_grid_topology(parent_model)
    local_topo, d_to_dface_to_parent_dface = restrict(parent_topo, patch)

    local_cell_to_parent_cell   = d_to_dface_to_parent_dface[3]
    local_facet_to_parent_facet = d_to_dface_to_parent_dface[2]

    local_source_cell = findfirst(isequal(source_cell), local_cell_to_parent_cell)
    local_target_cell = findfirst(isequal(target_cell), local_cell_to_parent_cell)

    graph = SimpleGraph(compute_graph(local_topo, 2, 1; self_loops = false))

    local_cell_to_facets = get_faces(local_topo, 2, 1)
    local_facet_to_cells = get_faces(local_topo, 1, 2)

    A = cell_centroids[source_cell]
    B = cell_centroids[target_cell]

#     explain_source_exits(
#     graph,
#     local_source_cell,
#     source_cell,
#     target_cell,
#     used_parent_cells,
#     used_seed_cell_facets,
#     local_cell_to_parent_cell,
#     local_cell_to_facets,
#     local_facet_to_cells,
#     local_facet_to_parent_facet,
#     cell_centroids,
#     A,
#     B,
# )

    nlocal_cells   = length(local_cell_to_parent_cell) 
    visited  = falses(nlocal_cells)
    previous = zeros(Int, nlocal_cells)

    # Initialize the queue with the local source cell.
    path_queue    = Int[local_source_cell]
    
    visited[local_source_cell] = true
    head = 1

    while head <= length(path_queue)

        local_current = path_queue[head]
        head += 1

        local_current == local_target_cell && break

        candidate_neighbors = collect(neighbors(graph, local_current))
        
        # Sort candidate neighbors by the neighbor score. Julia sorts in ascending order, so lower scores are preferred.
        sort!(candidate_neighbors; by = local_next -> neighbor_score(local_current, local_next, local_cell_to_parent_cell, cell_centroids, A, B))

        for local_next in candidate_neighbors

            visited[local_next] && continue

            is_transition_allowed(local_current, local_next, source_cell, target_cell, used_parent_cells, used_seed_cell_facets, local_cell_to_parent_cell, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet) || continue

            visited[local_next]  = true
            previous[local_next] = local_current

            push!(path_queue, local_next)
        end
    end

    visited[local_target_cell] || error("No path found from source cell $source_cell to target cell $target_cell")

    local_path  = reconstruct_local_path(previous,local_source_cell,local_target_cell)

    explain_path_choices(
    local_path,
    graph,
    source_cell,
    target_cell,
    used_parent_cells,
    used_seed_cell_facets,
    local_cell_to_parent_cell,
    local_cell_to_facets,
    local_facet_to_cells,
    local_facet_to_parent_facet,
    cell_centroids,
    A,
    B,
)

    parent_path = _parent_path(local_path, local_cell_to_parent_cell)

    path_endpoint_facets = _endpoint_facets(local_path, local_cell_to_facets,     local_facet_to_cells, local_facet_to_parent_facet)

    return (
        cells = parent_path,
        source_facet = path_endpoint_facets.source_facet,
        target_facet = path_endpoint_facets.target_facet,
    )
end


"""
    reconstruct_local_path(previous, local_source, local_target)

    Reconstruct the path from `local_source` to `local_target` using the `previous` array.
    The function starts from the target_cell and walks backwards using previous until it reaches the source cell. THe resulting path is then reversed, so the ouptput is ordered from source to target.

"""
function reconstruct_local_path(previous, local_source, local_target)

    local_path = Int[]

    local_current = local_target

    while local_current != 0

        push!(local_path, local_current)

        local_current == local_source && break

        local_current = previous[local_current]
    end

    reverse!(local_path)

    first(local_path) == local_source || error("Path reconstruction failed: first cell is not the source cell")
    last(local_path) == local_target || error("Path reconstruction failed: last cell is not the target cell")

    return local_path
end


"""
    _parent_path(local_path, local_cell_to_parent_cell)

    Convert a path written in local cell indices to a path written in parent cell indices.

    The pathfinder works on a restricted local topology, therefore the the cells in the patch are renumbered locally. We recover the original parent cell indices using the `local_cell_to_parent_cell` mapping.
"""
function _parent_path(local_path, local_cell_to_parent_cell)

    return [local_cell_to_parent_cell[local_cell] for local_cell in local_path]
end


"""
    _endpoint_facets(local_path, local_cell_to_facets,       local_facet_to_cells, local_facet_to_parent_facet)

    Find the parent facets associated with the endpoint of a path
"""
function _endpoint_facets(local_path, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    source_facet = shared_parent_facet(local_path[1], local_path[2], local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    target_facet = shared_parent_facet(local_path[end-1], local_path[end], local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    return (
        source_facet = source_facet,
        target_facet = target_facet
    )
end


"""
    Given two neighboring local cells in the topology, return the corresponding parent facet id shared by them.
"""
function shared_parent_facet(local_cell_a, local_cell_b,  local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    for local_facet in view(local_cell_to_facets, local_cell_a)

        cells_around_facet = view(local_facet_to_cells, local_facet)

        for c in cells_around_facet

            if c == local_cell_b
                return local_facet_to_parent_facet[local_facet]
            end
        end
    end

    error("No shared facet found between local cells $local_cell_a and $local_cell_b")

end

"""
    is_transition_allowed(...)

    Decide whether the pathfinder is allowed to move from local cell `local_current` to local cell `local_next`

    Rules:
    1. A previously used parent cell cannot be used again
    2. Exceptoion: the current source cell and current target cell may be reused.
    3. If the move leaves the current source cell, then the source facet used for this move must not have been used before.
    4. If the move enters the current target cell, then the target facet used for this move must not havebeen used before
"""
function is_transition_allowed(local_current, local_next, source_cell, target_cell, used_parent_cells, used_seed_cell_facets, local_cell_to_parent_cell, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    parent_current = local_cell_to_parent_cell[local_current]
    parent_next    = local_cell_to_parent_cell[local_next]

    # Rule 1 and 2:
    if parent_next in used_parent_cells &&
       parent_next != source_cell && parent_next != target_cell
        return false
    end

    # Rule 3:
    if parent_current == source_cell

        parent_facet = shared_parent_facet(local_current, local_next, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)  

        # Check if this parent facet has been used before for the source cell.
        used_facets = get(used_seed_cell_facets, source_cell, Set{Int32}())

        parent_facet in used_facets && return false
    end

    # Rule 4:
    if parent_next == target_cell

        parent_facet = shared_parent_facet(local_current, local_next, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)  

        # Check if this parent facet has been used before for the target cell.
        used_facets = get(used_seed_cell_facets, target_cell, Set{Int32}())

        parent_facet in used_facets && return false
    end

    return true


end


"""
    neighbor_score(...)

    Return a score for the candidate moce local_current -> local_next.
    THe score is used to order the neighbors in the pathfinder search.
    he pathfinder prefers neighbors that;
    1. move forward along the line from source centroid A to target centroid B
    2. stay close to the segment [A,B]
    3. Are close to the target centroid B
"""
function neighbor_score(local_current, local_next, local_cell_to_parent_cell, cell_centroids, A, B)

    parent_current = local_cell_to_parent_cell[local_current]
    parent_next    = local_cell_to_parent_cell[local_next]

    P_current = cell_centroids[parent_current]
    P_next    = cell_centroids[parent_next]

    proj_current = project(P_current, A, B)
    proj_next    = project(P_next, A, B)

    # if proj_next.t < proj_current.t, then move goes backwards
    # along the source-target directon
    backward_penalty = max(0, proj_current.t - proj_next.t)

    # Prefer centroids close to the straight segment [A,B]
    distance_from_segment = proj_next.distance

    # Prefer centroids close to the target centroid B
    distance_to_target = _distance(P_next, B)

    return (distance_from_segment, backward_penalty, distance_to_target)
end






function get_centroid(model::PolytopalDiscreteModel, D::Int)

    topo = get_grid_topology(model) 
    dcell_to_vertices = get_faces(topo, D, 0)
    node_coords = get_vertex_coordinates(topo)

    return map(mean, lazy_map(Broadcasting(Reindex(node_coords)), dcell_to_vertices))

end


function _distance(p, q)
    dx = p[1] - q[1]
    dy = p[2] - q[2]

    return sqrt(dx * dx + dy * dy)
end


"""
    choose_center_cells(agg_model::Agglomerate.AgglomerationModel, cell_centroids)

    For each old agglomerate D_i, choose one parent cell (fine) near the the center of D_i.
    Return seed_cells[i] = parent cells chosed as the seed for D_i.
"""
function choose_center_cells(agg_model::Agglomerate.AgglomerationOutput, cell_centroids = get_centroid(agg_model.parent_model, 2))
    
    partition  = agg_model.partition
    seed_cells = Vector{Int32}(undef, length(partition))

    for i in eachindex(partition)

        cells_i = partition[i]
        centroid_i = mean(cell_centroids[cells_i])

        best_cell = cells_i[1]
        best_dist = Inf

        for cell in cells_i

            dist = _distance(cell_centroids[cell], centroid_i)

            if dist < best_dist
                best_cell = cell
                best_dist = dist
            end
        end

        seed_cells[i] = best_cell

    end

    return seed_cells

end

"""
    edge_key(a,b)

Return an orientation agnostic key for the edge with endpoints `a` and `b`.
Thus edge `(a,b)` and edge `(b,a)` get the same key.
"""
edge_key(a,b) = Int32(a) < Int32(b) ? (Int32(a), Int32(b)) : (Int32(b), Int32(a))

"""
    project(p, a, b)

Project point `p` onto the segment direction from `a` to `b`.

Returns a named tuple:

    t        = raw projection parameter on the infinite line
    s        = clamped parameter on the finite segment [a,b]
    distance = distance from p to the finite segment [a,b]
"""
function project(p, a, b)

    # b-a vector
    vx = b[1] - a[1]
    vy = b[2] - a[2]

    # p-a vector
    wx = p[1] - a[1]
    wy = p[2] - a[2]

    vv = vx * vx + vy * vy

    if vv == 0.0
        return (t = 0.0, s = 0.0, distance = _distance(p, a))
    end

    # Raw projection parameter on the infinite line.
    t = (wx * vx + wy * vy) / vv

    # Clamped projection parameter on the finite segment [a,b].
    s = max(0.0, min(1.0, t))

    dx = wx - s * vx
    dy = wy - s * vy

    return (t = t, s = s, distance = sqrt(dx * dx + dy * dy))
end




















function build_dual_parent_model(model::PolytopalDiscreteModel)

    topo = get_grid_topology(model)

    n2c = get_faces(topo, 0, 2)
    n2e = get_faces(topo, 0, 1)
    c2n = get_faces(topo, 2, 0)
    e2n = get_faces(topo, 1, 0)

    node_coords = get_vertex_coordinates(topo)

    is_bnode = Gridap.Geometry.get_isboundary_face(topo, 0)
    is_bedge = Gridap.Geometry.get_isboundary_face(topo, 1)

    cell_centroids = get_centroid(model, 2)
    edge_centroids = get_centroid(model, 1)

    # ------------------------------------------------------------
    # New nodes of the dual mesh.
    #
    # Type 1: all old cell centroids.
    # Type 2: boundary edge centroids.
    # Type 3: boundary old vertices.
    # ------------------------------------------------------------

    point_type = typeof(first(node_coords))
    new_node_coords = point_type[]

    primal_cell_to_dual_node  = Dict{Int32,Int32}()
    primal_bedge_to_dual_node = Dict{Int32,Int32}()
    primal_bnode_to_dual_node = Dict{Int32,Int32}()

    for K in eachindex(c2n)

        cK = cell_centroids[K]

        push!(new_node_coords, Point(cK[1], cK[2]))

        primal_cell_to_dual_node[K] = length(new_node_coords)
    end

    for e in eachindex(e2n)

        is_bedge[e] || continue

        ce = edge_centroids[e]

        push!(new_node_coords, Point(ce[1], ce[2]))

        primal_bedge_to_dual_node[e] = length(new_node_coords)
    end

    for n in eachindex(node_coords)

        is_bnode[n] || continue

        xn = node_coords[n]

        push!(new_node_coords, Point(xn[1], xn[2]))

        primal_bnode_to_dual_node[n] =length(new_node_coords)
    end

    # ------------------------------------------------------------
    # New cells of the dual mesh.
    # ------------------------------------------------------------

    new_cells = Vector{Vector{Int32}}()

    primal_node_to_dual_cell = Dict{Int32,Int32}()

    dual_cell_to_primal_node = Int32[]

    for n in eachindex(n2c)

        connectivity = Int32[]

        # Case 1 and 2 both use neighboring cell centroids.
        for K in view(n2c, n)

            push!(connectivity, primal_cell_to_dual_node[Int32(K)])
        end

        if is_bnode[n]

            # Boundary node case:
            # add neighboring boundary edge centroids.
            for e in view(n2e, n)

                e = Int32(e)

                if haskey(primal_bedge_to_dual_node, e)
                    push!(connectivity, primal_bedge_to_dual_node[e])
                end
            end

            # Add the original boundary node itself.
            push!(connectivity,primal_bnode_to_dual_node[Int32(n)],
            )
        end

        length(connectivity) >= 3 || continue

        # Order polygon vertices counter-clockwise.
        new_coords = view(new_node_coords, connectivity)
        perm = orient_nodes_positive(new_coords)
        elem = connectivity[perm]

        push!(new_cells, elem)

        primal_node_to_dual_cell[Int32(n)] =
            Int32(length(new_cells))

        push!(dual_cell_to_primal_node, Int32(n))
    end

    new_c2n = Table(new_cells)

    polytopes = [Polygon(new_node_coords[e]) for e in new_cells]

    new_topo = PolytopalGridTopology(new_node_coords, new_c2n, polytopes)
    new_grid = PolytopalGrid(new_node_coords,new_c2n,polytopes)

    new_labels = FaceLabeling(new_topo)

    dual_parent_model = PolytopalDiscreteModel(new_grid,new_topo,new_labels)

    return (
        dual_parent_model,
        primal_cell_to_dual_node,
        primal_bedge_to_dual_node,
        primal_bnode_to_dual_node,
        primal_node_to_dual_cell,
        dual_cell_to_primal_node
    )
end

"""
    build_dual_partition(dual_parent_data, path_data)

Build the partition of the dual parent mesh using 'path_data' which is obtained from primal agglomerated mesh and primal macro skeleton.

Input
-----
`dual_parent_data[1]` The dual parent model.
`dual_parent_data[2]` Map from primal cell id to dual node id.
`path_data[2]` Centroid paths written in primal cell ids.

Algorithm
---------
1. Each primal cell path

       [K1, K2, K3, ...]

   is converted into a dual-node path

       [n1, n2, n3, ...]

   using `primal_cell_to_dual_node`.

2. Consecutive dual nodes define skeleton edges:

       (n1,n2), (n2,n3), ...

3. Build the full adjacency graph of dual cells.

4. Remove adjacency across skeleton edges, i.e., ff two dual cells share an edge that belongs to the skeleton, then we do not allow those two dual cells to be in the same partition component.

5. The connected components of the remaining graph are `dual_partition`.
"""
function build_dual_partition(dual_parent_data, path_data)

    dual_parent_model = dual_parent_data[1]
    primal_cell_to_dual_node = dual_parent_data[2]
    path_cells = path_data[2]

   
    # Identify skeleton edges in the dual parent mesh.
    dual_skeleton_edges = Set{Tuple{Int32,Int32}}()

    for path in path_cells
        for i in 1:(length(path) - 1)

            K1 = path[i]
            K2 = path[i + 1]
            
            n1 = primal_cell_to_dual_node[K1]
            n2 = primal_cell_to_dual_node[K2]

            push!(dual_skeleton_edges, edge_key(n1, n2))
        end
    end

    # Step 2: build the full dual-cell adjacency graph.

    dual_topo = get_grid_topology(dual_parent_model)

    dual_cell_graph = SimpleGraph(compute_graph(dual_topo,2,1;self_loops = false,))

    dual_edge_to_nodes = get_faces(dual_topo, 1, 0)
    dual_edge_to_cells = get_faces(dual_topo, 1, 2)


    # Remove adjacency across skeleton edges , i.e., ff two dual cells share an edge that belongs to the skeleton, then we do not allow those two dual cells to be in the same partition component.
    for e in eachindex(dual_edge_to_nodes)

        nodes_e = dual_edge_to_nodes[e]

        key = edge_key(nodes_e[1], nodes_e[2])
``
        key in dual_skeleton_edges || continue

        cells_e = dual_edge_to_cells[e]

        length(cells_e) == 2 || continue

        rem_edge!(dual_cell_graph,Int(cells_e[1]),Int(cells_e[2]))
    end

    # connected components give the dual partition.
    dual_partition = [ Int.(component) for component in connected_components(dual_cell_graph)]

    return dual_partition
end


# function explain_source_exits(
#     graph,
#     local_source_cell,
#     source_cell,
#     target_cell,
#     used_parent_cells,
#     used_seed_cell_facets,
#     local_cell_to_parent_cell,
#     local_cell_to_facets,
#     local_facet_to_cells,
#     local_facet_to_parent_facet,
#     cell_centroids,
#     A,
#     B,
# )

#     println()
#     println("Source cell = ", source_cell)
#     println("Target cell = ", target_cell)

#     used_source_facets =
#         get(used_seed_cell_facets, Int32(source_cell), Set{Int32}())

#     println("Used source facets = ", used_source_facets)

#     source_neighbors =
#         collect(neighbors(graph, local_source_cell))

#     sort!(
#         source_neighbors;
#         by = local_next -> neighbor_score(
#             local_source_cell,
#             local_next,
#             local_cell_to_parent_cell,
#             cell_centroids,
#             A,
#             B,
#         ),
#     )

#     println("Candidate exits from source:")

#     for local_next in source_neighbors

#         parent_next =
#             Int32(local_cell_to_parent_cell[local_next])

#         parent_facet =
#             shared_parent_facet(
#                 local_source_cell,
#                 local_next,
#                 local_cell_to_facets,
#                 local_facet_to_cells,
#                 local_facet_to_parent_facet,
#             )

#         facet_is_used =
#             parent_facet in used_source_facets

#         cell_is_used =
#             parent_next in used_parent_cells

#         allowed =
#             is_transition_allowed(
#                 local_source_cell,
#                 local_next,
#                 source_cell,
#                 target_cell,
#                 used_parent_cells,
#                 used_seed_cell_facets,
#                 local_cell_to_parent_cell,
#                 local_cell_to_facets,
#                 local_facet_to_cells,
#                 local_facet_to_parent_facet,
#             )

#         println(
#             "  local_next = ", local_next,
#             ", parent_next = ", parent_next,
#             ", parent_facet = ", parent_facet,
#             ", facet_is_used = ", facet_is_used,
#             ", cell_is_used = ", cell_is_used,
#             ", allowed = ", allowed,
#             ", score = ", neighbor_score(
#                 local_source_cell,
#                 local_next,
#                 local_cell_to_parent_cell,
#                 cell_centroids,
#                 A,
#                 B,
#             ),
#         )
#     end

#     println()
# end

function explain_path_choices(
    local_path,
    graph,
    source_cell,
    target_cell,
    used_parent_cells,
    used_seed_cell_facets,
    local_cell_to_parent_cell,
    local_cell_to_facets,
    local_facet_to_cells,
    local_facet_to_parent_facet,
    cell_centroids,
    A,
    B,
)

    println()
    println("Explaining chosen path:")

    for r in 1:(length(local_path)-1)

        local_current = local_path[r]
        chosen_next = local_path[r+1]

        println()
        println("current local cell = ", local_current)
        println("chosen next local cell = ", chosen_next)

        candidate_neighbors = collect(neighbors(graph, local_current))

        sort!(
            candidate_neighbors;
            by = local_next -> neighbor_score(
                local_current,
                local_next,
                local_cell_to_parent_cell,
                cell_centroids,
                A,
                B,
            ),
        )

        for local_next in candidate_neighbors

            parent_next = local_cell_to_parent_cell[local_next]
            score = neighbor_score(
                local_current,
                local_next,
                local_cell_to_parent_cell,
                cell_centroids,
                A,
                B,
            )

            allowed =
                is_transition_allowed(
                    local_current,
                    local_next,
                    source_cell,
                    target_cell,
                    used_parent_cells,
                    used_seed_cell_facets,
                    local_cell_to_parent_cell,
                    local_cell_to_facets,
                    local_facet_to_cells,
                    local_facet_to_parent_facet,
                )

            marker = local_next == chosen_next ? "  <-- chosen" : ""

            println(
                "  next = ", local_next,
                ", parent_next = ", parent_next,
                ", allowed = ", allowed,
                ", score = ", score,
                marker,
            )
        end
    end

    println()
end

path  = projectdir("data", "meshdata", "hLloyd_5.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

H = 0.5
agg_model = agglomerate(model, H)
mSkel = build_macro_skeleton(agg_model.coarse_model; boundary_clip = true, boundary_clip_factor = 1.0)

pathfig = projectdir("data", "figures", "hLloyd_5_agg")
Gridap.Visualization.writevtk(agg_model.coarse_model,pathfig)
pathfine = projectdir("data", "figures", "hLloyd_5_fine")
Gridap.Visualization.writevtk(agg_model.parent_model,pathfine)

seedCells = choose_center_cells(agg_model, get_centroid(agg_model.parent_model, 2))
center_model = restrict(agg_model.parent_model, seedCells)
Gridap.Visualization.writevtk(center_model, projectdir("data", "figures", "hLloyd_5_center_cells"))

path_data = pathfinder(agg_model, mSkel; short_edge_factor = 0.25)
all_path_cells = unique(Int.(reduce(vcat, path_data[2]; init = Int32[])))
path_model = restrict(agg_model.parent_model,all_path_cells)
Gridap.Visualization.writevtk(path_model, projectdir("data", "figures", "hLloyd_5_all_path_cells"))


dual_parent_data = build_dual_parent_model(agg_model.parent_model)
pathfig = projectdir("data", "figures", "hLloyd_5_dual_parent_model")
Gridap.Visualization.writevtk(dual_parent_data[1],pathfig)

dual_partition = build_dual_partition(dual_parent_data, path_data)
dual_patch_models = [restrict(dual_parent_data[1], cluster) for cluster in dual_partition]
dual_coarse_model = Agglomerate.build_coarse_model(dual_parent_data[1], dual_partition)
pathfig = projectdir("data", "figures", "hLloyd_5_dual_agg")
Gridap.Visualization.writevtk(dual_coarse_model,pathfig)
mkpath(projectdir("data", "figures", "hLloyd_5_dual_patch_models"))
for (i, dual_patch_model) in enumerate(dual_patch_models)
    pathpatch = projectdir("data", "figures", "hLloyd_5_dual_patch_models", "patch_model_$i")
    Gridap.Visualization.writevtk(dual_patch_model, pathpatch)
end



