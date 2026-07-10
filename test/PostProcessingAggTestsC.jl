using DrWatson
using Agglomerate
using Gridap
using Gridap.Geometry: get_grid_topology, get_faces, get_vertex_coordinates, restrict, Polygon
using Gridap.Geometry: Reindex, compute_graph, orient_nodes_positive, PolytopalDiscreteModel
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling, Point
using Graphs: SimpleGraph, rem_edge!, connected_components, neighbors
using Gridap.Arrays: Table, lazy_map, Broadcasting



"""
    pathfinder_greedy(agg_model, mSkel; short_edge_factor = 0.25)

Build centroid-to-centroid paths using a greedy pathfinder with backtracking.
This function is the outer driver. It loops over the admissible interior macro
edges of the agglomerated mesh and constructs one path for each accepted macro
edge.

For an interior macro edge between coarse cells `D_i` and `D_j`, the path joins

    seed_cells[i]  --->  seed_cells[j]

inside the full two-subdomain patch

    partition[i] u partition[j].

Algorithm
---------
For each macro edge:

1. Skip the edge if it is not an interior macro edge.

2. Skip the edge if its length is too small compared with the local coarse
   diameter. This is controlled by `short_edge_factor`.

3. Define the source and target fine cells:

       source_cell = seed_cells[i]
       target_cell = seed_cells[j]

4. Define the search patch:

       full_patch = partition[i] U partition[j]

5. Call `_greedy_pathfinder`.

   The inner greedy pathfinder uses the following idea:

       from the current cell, try the best admissible neighbor first;
       then move to that neighbor immediately;
       if this route gets stuck, backtrack and try the next-best neighbor.

   The neighbor ranking is based on `neighbor_score`, which prefers cells close
   to the straight segment joining the source and target centroids.

6. Once a path is accepted, mark its cells as used.

7. Also mark the source and target facets used by this path, so that later paths
   may reuse the same seed cell but not through the same facet.

Returns
-------
A pair

    (active_macro_edges, path_cells)

where

    active_macro_edges[k]  is the id of an accepted macro edge,
    path_cells[k]          is the corresponding path written in parent cell ids.

Note:  A greedy algorithm is an algorithmic paradigm that solves an optimization problem by making the locally optimal choice at each step with the hope of finding the global optimum. But as we will see later on `_greedy_pathfinder` is not purely grteedy, it has backtracking contigencies built into it.
"""
function greedy_pathfinder(agg_model::Agglomerate.AgglomerationOutput,mSkel::MacroSkeleton;short_edge_factor = 0.25,)
    
    parent_model = agg_model.parent_model
    coarse_model = agg_model.coarse_model
    partition    = agg_model.partition

    cell_centroids = get_centroid(parent_model, 2)
    seed_cells     = choose_center_cells(agg_model, cell_centroids)

    coarse_topo = get_grid_topology(coarse_model)

    coarse_facet_to_nodes   = get_faces(coarse_topo, 1, 0)
    coarse_node_coordinates = get_vertex_coordinates(coarse_topo)

    patch_diameters = [ get_patch_diameter(parent_model, partition[i]) for i in eachindex(partition)]

    active_macro_edges    = Int32[]
    path_cells            = Vector{Vector{Int32}}()
    used_parent_cells     = Set{Int32}()
    used_seed_cell_facets = Dict{Int32,Set{Int32}}()

    for k in eachindex(mSkel.macro_edges)

        macro_edge = mSkel.macro_edges[k]

        macro_edge.kind == :interior || continue

        i, j = macro_edge.cells

        edge_length = get_measure(macro_edge.faces,coarse_facet_to_nodes,coarse_node_coordinates)
        local_H     = min(patch_diameters[i], patch_diameters[j])
        edge_length < short_edge_factor * local_H && continue

        source_cell = seed_cells[i]
        target_cell = seed_cells[j]

        full_patch = Int.(vcat(partition[i], partition[j]))
        path_data  = _greedy_pathfinder(parent_model,source_cell,target_cell,full_patch,used_parent_cells,used_seed_cell_facets,cell_centroids)

        path_k = path_data.cells
        union!(used_parent_cells, path_k)
        push!(get!(used_seed_cell_facets, source_cell, Set{Int32}()),path_data.source_facet)
        push!(get!(used_seed_cell_facets, target_cell, Set{Int32}()),path_data.target_facet)
        push!(active_macro_edges, Int32(k))
        push!(path_cells, path_k)
    end

    return (active_macro_edges,path_cells)
end

"""
    _greedy_pathfinder(parent_model, source_cell, target_cell, patch, used_parent_cells, used_seed_cell_facets, cell_centroids)

    Find a path from `source_cell` to `target_cell` inside the `patch` using a greedy pathfinder with backtracking.
    The source and target cell ids are parent cell ids. The search itself is carried
    out on the restricted local topology associated with `patch`.

    Rules
    -----
    1. A parent cell already used by an older path cannot be used again.
    2. Exception: The current source cell and current target cell may be reused
    3. If the path leaves the current source cell, the source facet used for this move must not have been used before
    4. If the path enters the current target_cell, the target facet used for this move must not have been used before

    Greedy-backtracking algorithm
    ---------------------------------
    At the current cell:
    1. Collect all facet-neighboring local cells,
    2. Sort them using `neighbor_score` which prefers, in order,
       (i)  distance from the straight segment [A,B]
       (ii) backward motion along [A,B]
       (iii)distance to the target B
    3. Try the best admissible neighbor
    4. If the neighbor leads to the target, accept the path
    5. If the branch later gets stuck, backtrack and try the next-best neighbor
    
    Returns
    -------
    A named tuple

    (
        cells = parent_path,
        source_facet = source_facet,
        target_facet = target_facet
    )
    
    where, parent_path is the path written in parent-cell ids.
"""
function _greedy_pathfinder(parent_model::DiscreteModel, source_cell, target_cell, patch, used_parent_cells, used_seed_cell_facets, cell_centroids)
    
    parent_topo = get_grid_topology(parent_model)
    local_topo, d_to_dface_to_parent_dface = restrict(parent_topo, patch)

    local_cell_to_parent_cell   = d_to_dface_to_parent_dface[3]
    local_facet_to_parent_facet = d_to_dface_to_parent_dface[2]

    local_target_cell = findfirst(isequal(target_cell), local_cell_to_parent_cell)
    local_source_cell = findfirst(isequal(source_cell), local_cell_to_parent_cell)

    graph = SimpleGraph(compute_graph(local_topo,2,1; self_loops = false))

    local_cell_to_facets = get_faces(local_topo, 2, 1)
    local_facet_to_cells = get_faces(local_topo, 1, 2)

    A = cell_centroids[source_cell]
    B = cell_centroids[target_cell]

    local_path = greedy_backtracking_local_path(graph, local_source_cell, local_target_cell, source_cell, target_cell, used_parent_cells, used_seed_cell_facets, local_cell_to_parent_cell, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet, cell_centroids, A, B)

    parent_path = [local_cell_to_parent_cell[local_cell] for local_cell in local_path]

    path_endpoint_facets = _endpoint_facets(local_path, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet)

    return (
        cells = parent_path,
        source_facet = path_endpoint_facets.source_facet,
        target_facet = path_endpoint_facets.target_facet
    )
end

"""
    greed_backtracking_local_path(...)
    Construct a local cell path from local_soure_cell to local_target_cell using a greedy path following strategy with backtracking

    THis function works entirely with local cell ids. The source and target cells are also passed in parent cell numbering becasue the admissibility rules are written in terms of parent cells and parent facets.

    Algorithm
    ---------
    The algo builds one candidate path directly
    Start with path = [local_source_cell]
    At the current cell
    1. Collect all facet-neighboring cells of the current cell.
    2. SOrt these neighbors using `neighbor_score`
    3. Try the sorted neighbors one by one
    4. A candidate neighbor is rejected if 
        (i) it is already in the current path
        (ii) is_transition_allowed returns false
    5. THe first admissible candidate is immediately appended to the path
    6. If the current cell has no admissible untried neighbor the algorithm backtracks: it removes the current cell from the path and returns to the previous cell.
    7. If the target cel is reached, the current path is returned
    8. If the algo backtracks all the way past the source, no admissible path exists under the constraints    

"""
function greedy_backtracking_local_path(graph, local_source_cell, local_target_cell, source_cell, target_cell, used_parent_cells, used_seed_cell_facets, local_cell_to_parent_cell, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet, cell_centroids, A, B)
    
    # Current candidate path
    path = Int[local_source_cell]

    # Cells currently in the candidate path
    on_path = Set{Int}()
    push!(on_path, local_source_cell)

    # For each cell in the current path, we store:
    # neighbor_stack[r]   = sorted neighbor list for path[r]
    # next_index_stack[r] = next neighbor index to try
    # THese two stacks make backtracking possible
    
    neighbor_stack   = Vector{Vector{Int}}()
    next_index_stack = Int[]

    source_neighbors = collect(neighbors(graph, local_source_cell))

    sort!(source_neighbors; by = local_next -> neighbor_score(local_source_cell, local_next, local_cell_to_parent_cell, cell_centroids, A, B))

    push!(neighbor_stack, source_neighbors)
    push!(next_index_stack, 1)

    # Main greedy-backtracking loop

    while !isempty(path)

        local_current = last(path)

        # Success.
        if local_current == local_target_cell
            return copy(path)
        end

        candidate_neighbors = last(neighbor_stack)
        next_index = last(next_index_stack)

        advanced = false

        # Try nneighbors in sorted order until one admissible neighbor is found.
        while next_index <= length(candidate_neighbors)

            local_next = candidate_neighbors[next_index]

            # Mark this neighbor as tried for the current cell
            next_index_stack[end] = next_index + 1
            next_index += 1

            # Do not create a loop in the current path
            local_next in on_path && continue

            # Apply the global path constraints
            is_transition_allowed(local_current, local_next, source_cell, target_cell, used_parent_cells, used_seed_cell_facets, local_cell_to_parent_cell, local_cell_to_facets, local_facet_to_cells, local_facet_to_parent_facet) || continue

            # Accept this neighbor immediately
            push!(path, local_next)
            push!(on_path, local_next)

            # Prepare the sorted neighbor list of the new current cell
            next_neighbors = collect(neighbors(graph, local_next))
            sort!(next_neighbors; by = candidate -> neighbor_score(local_next, candidate, local_cell_to_parent_cell, cell_centroids, A, B))

            push!(neighbor_stack, next_neighbors)
            push!(next_index_stack, 1)

            advanced = true
            break
        end
        # If no admissible neighbor was found, backtrack to the previous cell
        if !advanced
            
            dead_cell = pop!(path)
            delete!(on_path, dead_cell) 

            pop!(neighbor_stack)
            pop!(next_index_stack)
        end
    end

    error("No greedy-backtracking path found from source cell $source_cell to target cell $target_cell")
end


"""
    _endpoint_facets(local_path, local_cell_to_facets,  local_facet_to_cells, local_facet_to_parent_facet)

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

    # return (distance_from_segment, backward_penalty, distance_to_target)
    return ( backward_penalty, distance_from_segment, distance_to_target)
end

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
    build_dual_parent_model(model::PolytopalDiscreteModel)

Construct the dual parent mesh associated with a given two-dimensional primal
polytopal mesh.

The input `model` is the primal fine mesh. The output is a new polytopal model
whose cells are built around the vertices of the primal mesh.

Geometric idea
--------------
Each primal vertex gives rise to one dual cell.

For an interior primal vertex `n`, the corresponding dual cell is formed by
joining the centroids of all primal cells touching `n`.

For a boundary primal vertex `n`, the corresponding dual cell is formed by
joining

    1. the centroids of all primal cells touching `n`,
    2. the centroids of all boundary primal edges touching `n`,
    3. the original boundary vertex `n` itself.

This extra boundary construction closes the dual cells along the boundary.

New dual nodes
--------------
The nodes of the dual mesh are of three types:

    Type 1: centroid of each primal cell,
    Type 2: centroid of each boundary primal edge,
    Type 3: each boundary primal vertex.

The function also stores maps from primal entities to the corresponding dual
nodes.
"""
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
    edge_key(a,b)

Return an orientation agnostic key for the edge with endpoints `a` and `b`.
Thus edge `(a,b)` and edge `(b,a)` get the same key.
"""
edge_key(a,b) = Int32(a) < Int32(b) ? (Int32(a), Int32(b)) : (Int32(b), Int32(a))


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

path_data = greedy_pathfinder(agg_model, mSkel; short_edge_factor = 0.25)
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