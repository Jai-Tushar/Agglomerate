function dualize(model::PolytopalDiscreteModel)
    return build_dual_parent_model(model)
end

function dualize(agg_model::Agglomerate.AgglomerationOutput, mSkel::MacroSkeleton; short_edge_factor = 0.4, boundary_short_edge_factor = 0.75, center_cell_method = :max_facets_near_center, center_search_layers = 2)
    
    dual_parent_data = build_dual_parent_model(agg_model.parent_model)
    
    dual_path_data = astar_pathfinder(
        agg_model,
        mSkel;
        short_edge_factor = short_edge_factor,
        boundary_short_edge_factor = boundary_short_edge_factor,
        center_cell_method = center_cell_method,
        center_search_layers = center_search_layers,
    )

    dual_partition = build_dual_partition(dual_parent_data, dual_path_data)
    dual_patch_models = [restrict(dual_parent_data[1], cluster) for cluster in dual_partition]
    dual_coarse_model = build_coarse_model(dual_parent_data[1], dual_partition)

    return AgglomerationOutput(dual_parent_data[1], dual_partition, dual_patch_models, dual_coarse_model)
end


"""
    astar_pathfinder(
        agg_model,
        mSkel;
        short_edge_factor = 0.25,
        boundary_short_edge_factor = 0.5,
        center_cell_method = :closest_to_center,
        center_search_layers = 2,
        atol = 1e-12,
    )

Construct the interior and boundary paths that define the coarse skeleton of
the dual agglomerated mesh.

The construction has three stages.

Stage 1: interior paths
-----------------------
For each admissible interior macro edge separating coarse cells `D_i` and
`D_j`, find an A* path

    seed_cells[i] ----> seed_cells[j]

inside `partition[i] U partition[j]`.

The macro edge is admissible when

    length(macro_edge) >= short_edge_factor * min(H_i, H_j),

where `H_i` and `H_j` are the diameters of the two coarse patches.

Previously used parent cells cannot be reused as intermediate path cells.
The source and target seed cells may be reused, but a previously used source
or target facet cannot be reused.

Stage 2: boundary paths
-----------------------
For every distinct boundary macro vertex belonging to a boundary coarse cell,
find an A* path from that coarse cell's seed to a fine cell touching the macro
vertex. The path is completed later by the dual edge from the target-cell
centroid to the selected physical-boundary-facet centroid.

Stage 3: boundary postprocessing
--------------------------------
When two neighboring boundary coarse cells create a short boundary coarse
edge near the same macro vertex, remove one of the two boundary paths.

Returns
-------
A named tuple

    (
        active_macro_edges,
        path_cells,
        boundary_path_data,
    )
"""
function astar_pathfinder(
    agg_model::Agglomerate.AgglomerationOutput,
    mSkel::MacroSkeleton;
    short_edge_factor = 0.25,
    boundary_short_edge_factor = 0.5,
    center_cell_method = :closest_to_center,
    center_search_layers = 2,
    atol = 1e-12,
)

    parent_model = agg_model.parent_model
    coarse_model = agg_model.coarse_model
    partition = agg_model.partition

    cell_centroids = get_centroid(parent_model, 2)

    seed_cells = choose_center_cells(
        agg_model,
        cell_centroids;
        method = center_cell_method,
        search_layers = center_search_layers,
    )

    coarse_topo = get_grid_topology(coarse_model)
    parent_topo = get_grid_topology(parent_model)

    coarse_facet_to_nodes = get_faces(coarse_topo, 1, 0)
    coarse_node_coordinates = get_vertex_coordinates(coarse_topo)
    parent_node_coordinates = get_vertex_coordinates(parent_topo)

    patch_diameters = [
        get_patch_diameter(parent_model, partition[i])
        for i in eachindex(partition)
    ]

    active_macro_edges = Int32[]
    path_cells = Vector{Vector{Int32}}()
    boundary_path_data = NamedTuple[]

    used_parent_cells = Set{Int32}()
    used_seed_cell_facets = Dict{Int32,Set{Int32}}()

    # ------------------------------------------------------------------
    # Stage 1: connect seed cells across admissible interior macro edges.
    # ------------------------------------------------------------------

    for k in eachindex(mSkel.macro_edges)

        macro_edge = mSkel.macro_edges[k]
        macro_edge.kind == :interior || continue

        i, j = macro_edge.cells

        edge_length = get_measure(
            macro_edge.faces,
            coarse_facet_to_nodes,
            coarse_node_coordinates,
        )

        local_H = min(
            patch_diameters[i],
            patch_diameters[j],
        )

        edge_length < short_edge_factor * local_H && continue

        source_cell = seed_cells[i]
        target_cell = seed_cells[j]

        full_patch = Int.(vcat(
            partition[i],
            partition[j],
        ))

        path_data = nothing

        try
            path_data = _astar_pathfinder(
                parent_model,
                source_cell,
                target_cell,
                full_patch,
                used_parent_cells,
                used_seed_cell_facets,
                cell_centroids,
            )
        catch err
            println(
                "Skipping interior macro edge k = ", k,
                " with coarse cells = ", (i, j),
                ". No admissible A* path found from source cell ",
                source_cell,
                " to target cell ",
                target_cell,
                ". Error: ",
                err,
            )
            flush(stdout)
            continue
        end

        path_k = path_data.cells

        union!(used_parent_cells, path_k)

        push!(
            get!(
                used_seed_cell_facets,
                source_cell,
                Set{Int32}(),
            ),
            path_data.source_facet,
        )

        push!(
            get!(
                used_seed_cell_facets,
                target_cell,
                Set{Int32}(),
            ),
            path_data.target_facet,
        )

        push!(active_macro_edges, Int32(k))
        push!(path_cells, path_k)
    end

    # ------------------------------------------------------------------
    # Stage 2: connect boundary coarse-cell seeds to boundary macro
    # vertices.
    # ------------------------------------------------------------------

    seen_boundary_targets = Set{Tuple{Int32,Int32}}()

    for k in eachindex(mSkel.macro_edges)

        macro_edge = mSkel.macro_edges[k]
        macro_edge.kind == :boundary || continue

        i, _ = macro_edge.cells
        source_cell = seed_cells[i]
        patch_i = Int.(partition[Int(i)])

        for V in macro_edge.macro_vertices

            key = (Int32(i), Int32(V))
            key in seen_boundary_targets && continue
            push!(seen_boundary_targets, key)

            try
                xV = coarse_node_coordinates[V]

                parent_node = parent_node_from_coordinate(
                    parent_node_coordinates,
                    xV;
                    atol = atol,
                )

                target_data = find_boundary_target_cell_and_facet(
                    parent_model,
                    patch_i,
                    parent_node,
                )

                target_cell = target_data.target_cell
                boundary_facet = target_data.boundary_facet

                # No graph search is needed when the seed cell already
                # touches the requested boundary macro vertex.
                if source_cell == target_cell

                    path_k = Int32[source_cell]

                    push!(
                        get!(
                            used_seed_cell_facets,
                            source_cell,
                            Set{Int32}(),
                        ),
                        Int32(boundary_facet),
                    )

                else

                    local_path_data = _astar_pathfinder(
                        parent_model,
                        source_cell,
                        target_cell,
                        patch_i,
                        used_parent_cells,
                        used_seed_cell_facets,
                        cell_centroids,
                    )

                    path_k = local_path_data.cells

                    push!(
                        get!(
                            used_seed_cell_facets,
                            source_cell,
                            Set{Int32}(),
                        ),
                        local_path_data.source_facet,
                    )
                end

                union!(used_parent_cells, path_k)

                push!(
                    boundary_path_data,
                    (
                        macro_edge = k,
                        coarse_cell = i,
                        macro_vertex = V,
                        cells = path_k,
                        source_cell = source_cell,
                        target_cell = target_cell,
                        boundary_facet = boundary_facet,
                    ),
                )

            catch err
                println(
                    "Skipping boundary path for macro edge k = ", k,
                    ", coarse cell = ", i,
                    ", macro vertex = ", V,
                    ". No admissible A* boundary path found from source cell ",
                    source_cell,
                    ". Error: ",
                    err,
                )
                flush(stdout)
                continue
            end
        end
    end

    # ------------------------------------------------------------------
    # Stage 3: remove boundary paths that create short boundary macro
    # edges.
    # ------------------------------------------------------------------

    boundary_path_data = filter_boundary_paths(
        boundary_path_data,
        parent_model,
        coarse_node_coordinates,
        patch_diameters;
        boundary_short_edge_factor,
        atol = atol,
    )

    return (
        active_macro_edges = active_macro_edges,
        path_cells = path_cells,
        boundary_path_data = boundary_path_data,
    )
end


"""
    _astar_pathfinder(
        parent_model,
        source_cell,
        target_cell,
        patch,
        used_parent_cells,
        used_seed_cell_facets,
        cell_centroids,
    )

Find an admissible path from `source_cell` to `target_cell` inside `patch`
using `Graphs.a_star`.

The search is performed on the cell-adjacency graph of the restricted patch.
The source and target are given in parent-cell numbering, while
`Graphs.a_star` works in the local numbering of the restricted topology.

The path must obey the following admissibility rules

1. A previously used parent cell cannot be reused as an intermediate cell.
2. The current source and target cells may be reused.
3. A previously used source facet cannot be used again.
4. A previously used target facet cannot be used again.

The A* cost is based on centroid distances:

    g(K) = accumulated centroid-to-centroid path length,
    h(K) = Euclidean distance from centroid(K) to centroid(target).

Because `h` is bounded by the remaining path length through the triangle
inequality, it is an admissible and consistent heuristic. Therefore A* finds
a path whenever an admissible path exists in the restricted graph.

Returns
-------
A named tuple

    (
        cells = parent_path,
        source_facet = source_facet,
        target_facet = target_facet,
    )
"""
function _astar_pathfinder(
    parent_model::DiscreteModel,
    source_cell,
    target_cell,
    patch,
    used_parent_cells,
    used_seed_cell_facets,
    cell_centroids,
)

    parent_topo = get_grid_topology(parent_model)

    local_topo, d_to_dface_to_parent_dface =
        restrict(parent_topo, patch)

    local_cell_to_parent_cell =
        d_to_dface_to_parent_dface[3]

    local_facet_to_parent_facet =
        d_to_dface_to_parent_dface[2]

    local_source_cell =
        findfirst(isequal(source_cell), local_cell_to_parent_cell)

    local_target_cell =
        findfirst(isequal(target_cell), local_cell_to_parent_cell)

    local_source_cell === nothing &&
        error("Source cell $source_cell does not belong to the restricted patch.")

    local_target_cell === nothing &&
        error("Target cell $target_cell does not belong to the restricted patch.")

    graph = SimpleGraph(
        compute_graph(
            local_topo,
            2,
            1;
            self_loops = false,
        ),
    )

    local_cell_to_facets =
        get_faces(local_topo, 2, 1)

    local_facet_to_cells =
        get_faces(local_topo, 1, 2)

    B = cell_centroids[target_cell]

    local_path = astar_local_path(
        graph,
        local_source_cell,
        local_target_cell,
        source_cell,
        target_cell,
        used_parent_cells,
        used_seed_cell_facets,
        local_cell_to_parent_cell,
        local_cell_to_facets,
        local_facet_to_cells,
        local_facet_to_parent_facet,
        cell_centroids,
        B,
    )

    parent_path = Int32[
        local_cell_to_parent_cell[local_cell]
        for local_cell in local_path
    ]

    path_endpoint_facets = _endpoint_facets(
        local_path,
        local_cell_to_facets,
        local_facet_to_cells,
        local_facet_to_parent_facet,
    )

    return (
        cells = parent_path,
        source_facet = path_endpoint_facets.source_facet,
        target_facet = path_endpoint_facets.target_facet,
    )
end


"""
    astar_local_path(...)

Construct the admissible directed cell graph and call `Graphs.a_star`.

The original restricted cell graph contains every facet-neighboring pair of
fine cells in the patch. We retain a directed transition `K -> L` only when
`is_transition_allowed(K, L, ...)` accepts it. This preserves the existing
rules for

1. previously used intermediate cells,
2. reusable source and target cells,
3. used source facets, and
4. used target facets.

Each retained graph edge is weighted by the Euclidean distance between the
two parent-cell centroids. The A* heuristic at a local cell `K` is the
straight-line distance from its centroid to the target centroid.

`Graphs.a_star` returns an ordered vector of graph edges. These edges are
converted into the corresponding ordered vector of local cell ids.
"""
function astar_local_path(
    graph,
    local_source_cell,
    local_target_cell,
    source_cell,
    target_cell,
    used_parent_cells,
    used_seed_cell_facets,
    local_cell_to_parent_cell,
    local_cell_to_facets,
    local_facet_to_cells,
    local_facet_to_parent_facet,
    cell_centroids,
    B,
)

    num_local_cells = length(local_cell_to_parent_cell)

    admissible_graph = SimpleDiGraph(num_local_cells)

    weight_rows = Int[]
    weight_cols = Int[]
    weight_values = Float64[]

    # Build the directed graph of admissible transitions.
    #
    # A directed graph is used because the endpoint-facet restrictions are
    # directional: leaving the source and entering the target are distinct
    # operations.
    for local_current in eachindex(local_cell_to_parent_cell)

        parent_current = local_cell_to_parent_cell[local_current]

        P_current = cell_centroids[parent_current]

        for local_next in neighbors(graph, local_current)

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
            ) || continue

            parent_next = local_cell_to_parent_cell[local_next]

            P_next = cell_centroids[parent_next]

            add_edge!(
                admissible_graph,
                local_current,
                local_next,
            )

            push!(weight_rows, local_current)
            push!(weight_cols, local_next)
            push!(
                weight_values,
                _distance(P_current, P_next),
            )
        end
    end

    distance_matrix = sparse(
        weight_rows,
        weight_cols,
        weight_values,
        num_local_cells,
        num_local_cells,
    )

    heuristic = local_cell -> begin
        parent_cell =
            local_cell_to_parent_cell[local_cell]

        _distance(
            cell_centroids[parent_cell],
            B,
        )
    end

    edge_path = a_star(
        admissible_graph,
        local_source_cell,
        local_target_cell,
        distance_matrix,
        heuristic,
        SimpleEdge,
    )

    isempty(edge_path) &&
        error(
            "No admissible path exists from source cell " *
            "$source_cell to target cell $target_cell " *
            "inside the restricted patch.",
        )

    local_path = Int[src(first(edge_path))]

    for edge in edge_path
        push!(local_path, dst(edge))
    end

    return local_path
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
    choose_center_cells(
        agg_model,
        cell_centroids = get_centroid(agg_model.parent_model, 2);
        method = :closest_to_center,
        search_layers = 2,
    )

For each old agglomerate `D_i`, choose one parent fine cell as its seed.

If `method == :closest_to_center`, choose the fine cell whose centroid is
closest to the mean of the fine-cell centroids in `D_i`.

If `method == :max_facets_near_center`, first find that center cell, then
inspect it and all fine cells within `search_layers` layers of facet adjacency,
restricted to `D_i`. Choose the candidate with the largest number of facets.
Ties are resolved by distance to the subdomain center and then by cell id.
"""
function choose_center_cells(
    agg_model::Agglomerate.AgglomerationOutput,
    cell_centroids = get_centroid(agg_model.parent_model, 2);
    method = :closest_to_center,
    search_layers = 2,
)

    method in (:closest_to_center, :max_facets_near_center) ||
        error("Unknown center-cell method: $method")

    search_layers >= 0 ||
        error("search_layers must be nonnegative")

    parent_topo = get_grid_topology(agg_model.parent_model)
    parent_cell_graph =
        SimpleGraph(compute_graph(parent_topo, 2, 1; self_loops = false))
    parent_cell_to_facets = get_faces(parent_topo, 2, 1)

    partition  = agg_model.partition
    seed_cells = Vector{Int32}(undef, length(partition))

    for i in eachindex(partition)

        cells_i = Int32.(partition[i])
        centroid_i = mean(cell_centroids[cells_i])

        center_cell = cells_i[1]
        center_dist = _distance(cell_centroids[center_cell], centroid_i)

        for cell in cells_i

            dist = _distance(cell_centroids[cell], centroid_i)

            if dist < center_dist || (dist == center_dist && cell < center_cell)
                center_cell = cell
                center_dist = dist
            end
        end

        if method == :closest_to_center
            seed_cells[i] = center_cell
            continue
        end

        cells_i_set = Set(cells_i)
        candidate_cells = Set{Int32}([center_cell])
        current_layer = Set{Int32}([center_cell])

        for _ in 1:search_layers

            next_layer = Set{Int32}()

            for cell in current_layer
                for neighbor_cell in neighbors(parent_cell_graph, Int(cell))

                    neighbor_cell = Int32(neighbor_cell)

                    neighbor_cell in cells_i_set || continue
                    neighbor_cell in candidate_cells && continue

                    push!(candidate_cells, neighbor_cell)
                    push!(next_layer, neighbor_cell)
                end
            end

            current_layer = next_layer
            isempty(current_layer) && break
        end

        best_cell = center_cell
        best_nfacets = length(view(parent_cell_to_facets, best_cell))
        best_dist = _distance(cell_centroids[best_cell], centroid_i)

        for cell in candidate_cells

            nfacets = length(view(parent_cell_to_facets, cell))
            dist = _distance(cell_centroids[cell], centroid_i)

            if nfacets > best_nfacets ||
               (nfacets == best_nfacets && dist < best_dist) ||
               (nfacets == best_nfacets && dist == best_dist && cell < best_cell)

                best_cell = cell
                best_nfacets = nfacets
                best_dist = dist
            end
        end

        seed_cells[i] = best_cell
    end

    return seed_cells
end

"""
    parent_node_from_coordinate(parent_node_coordinates, x; atol = 1e-12)

Find the parent node whose coordinate agrees with `x` up to `atol`.
"""
function parent_node_from_coordinate(parent_node_coordinates, x; atol = 1e-12)

    distances = lazy_map(y -> _distance(x, y), parent_node_coordinates)
    min_dist, min_index = findmin(distances)

    min_dist <= atol ||
        error("No parent node found within tolerance $atol of point $x")

    return min_index
end

"""
    find_boundary_target_cell_and_facet(parent_model, patch, parent_vertex)

Find a parent fine cell in `patch` that touches `parent_vertex`, together with a
physical-boundary fine facet of that cell that also touches `parent_vertex`.
"""
function find_boundary_target_cell_and_facet(
    parent_model::DiscreteModel,
    patch,
    parent_vertex,
)

    topo = get_grid_topology(parent_model)

    node_to_cells = get_faces(topo, 0, 2)
    node_to_facets = get_faces(topo, 0, 1)
    cell_to_facets = get_faces(topo, 2, 1)
    is_boundary_facet = Gridap.Geometry.get_isboundary_face(topo, 1)

    patch_set = Set(patch)

    for cell in view(node_to_cells, parent_vertex)

        cell in patch_set || continue

        for facet in view(node_to_facets, parent_vertex)

            is_boundary_facet[facet] || continue

            if facet in view(cell_to_facets, cell)
                return (
                    target_cell = Int32(cell),
                    boundary_facet = Int32(facet),
                )
            end
        end
    end

    error(
        "No boundary target cell and facet found for vertex " *
        "$parent_vertex in patch $patch",
    )
end


"""
    filter_boundary_paths(...)

Detect short coarse edges on the physical boundary and remove one of the two
seed-to-boundary paths responsible for each such edge.
"""
function filter_boundary_paths(boundary_path_data, parent_model, coarse_node_coordinates, patch_diameters; boundary_short_edge_factor, atol = 1e-12)

    facet_centroids = get_centroid(parent_model, 1)

    # macro_vertex_id => indices of boundary paths that reach this macro vertex
    macro_vertex_to_boundary_paths = Dict{Int32, Vector{Int}}()

    for i in eachindex(boundary_path_data)
        V = boundary_path_data[i].macro_vertex
        push!(get!(macro_vertex_to_boundary_paths, V, Int[]), i)
    end
    
    keep_path = trues(length(boundary_path_data))

    for (V, path_indices) in macro_vertex_to_boundary_paths
        
        # At a corner, or when one path failed during greedy_pathfinder algorithm, only one path may exist
        length(path_indices) == 2 || continue

        i, j = path_indices
        path_i = boundary_path_data[i]
        path_j = boundary_path_data[j]

        b_i = facet_centroids[path_i.boundary_facet]
        b_j = facet_centroids[path_j.boundary_facet]
        x_V = coarse_node_coordinates[V]
        
        boundary_edge_length = _distance(b_i, b_j)

        local_H = min(patch_diameters[path_i.coarse_cell], patch_diameters[path_j.coarse_cell])

        # # Filter only when V lies on [b_i, b_j]. At a corner, this distance is nonzero and the paths are retained.
        # projection = project(x_V, b_i, b_j)

        # projection.distance  <= atol * local_H || continue

        boundary_edge_length < boundary_short_edge_factor * local_H || continue

        if path_i.coarse_cell < path_j.coarse_cell
            keep_path[j] = false
        else
            keep_path[i] = false
        end
    end

    return boundary_path_data[keep_path]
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
        boundary_facet_nodes = Int32[]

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
                    b = primal_bedge_to_dual_node[e]
                    push!(connectivity, b)
                    push!(boundary_facet_nodes, b)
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

        if is_bnode[n] && !is_convex_polygon(view(new_node_coords, elem))

            x_n = primal_bnode_to_dual_node[Int32(n)]

            # Remove x_n and reorder the remaining nodes.
            reduced_connectivity = filter(!=(x_n), connectivity)

            elem = reduced_connectivity[orient_nodes_positive(view(new_node_coords, reduced_connectivity))]

            b1, b2 = boundary_facet_nodes

            i1 = findfirst(==(b1), elem)
            i2 = findfirst(==(b2), elem)

            N = length(elem)

            if mod1(i1 + 1, N) == i2
                # b1 -> b2 becomes b1 -> x_n -> b2
                insert!(elem, i2, x_n)
            elseif mod1(i2 + 1, N) == i1
                # b2 -> b1 becomes b2 -> x_n -> b1
                insert!(elem, i1, x_n)
            else
                error("Boundary-facet centroids are not consecutive for primal vertex $n.")
            end
        end

        push!(new_cells, elem)

        primal_node_to_dual_cell[Int32(n)] = Int32(length(new_cells))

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
    is_convex_polygon(coords; atol = 1e-12)

    Assume `coords` are ordered cyclically. Return `true` when all nonzero turns have the same orientation
"""
function is_convex_polygon(coords; atol = 1e-12)

    N = length(coords)
    orientation = 0

    for i in 1:N

        a = coords[i]
        b = coords[mod1(i + 1, N)]
        c = coords[mod1(i + 2, N)]

        abx = b[1] - a[1]
        aby = b[2] - a[2]
        bcx = c[1] - b[1]
        bcy = c[2] - b[2]

        cross_product = abx * bcy - aby * bcx

        abs(cross_product) <= atol && continue

        current_orientation = sign(cross_product)

        if orientation == 0
            orientation = current_orientation
        elseif current_orientation != orientation
            return false
        end
    end

    return true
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
    primal_bedge_to_dual_node = dual_parent_data[3]

    path_cells = path_data.path_cells
    boundary_path_data = path_data.boundary_path_data

    # Identify skeleton edges in the dual parent mesh.
    dual_skeleton_edges = Set{Tuple{Int32,Int32}}()

    # Interior centroid-to-centroid paths.
    for path in path_cells
        for i in 1:(length(path) - 1)

            K1 = path[i]
            K2 = path[i + 1]

            n1 = primal_cell_to_dual_node[K1]
            n2 = primal_cell_to_dual_node[K2]

            push!(dual_skeleton_edges, edge_key(n1, n2))
        end
    end

    # Boundary paths: first add all centroid-to-centroid edges in the cell
    # path, then add the final edge from the target-cell centroid to the
    # centroid of its physical-boundary fine facet.
    for boundary_path in boundary_path_data

        path = boundary_path.cells

        for i in 1:(length(path) - 1)

            K1 = path[i]
            K2 = path[i + 1]

            n1 = primal_cell_to_dual_node[K1]
            n2 = primal_cell_to_dual_node[K2]

            push!(dual_skeleton_edges, edge_key(n1, n2))
        end

        target_node =
            primal_cell_to_dual_node[boundary_path.target_cell]

        boundary_node =
            primal_bedge_to_dual_node[boundary_path.boundary_facet]

        push!(dual_skeleton_edges, edge_key(target_node, boundary_node))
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
        key in dual_skeleton_edges || continue

        cells_e = dual_edge_to_cells[e]

        length(cells_e) == 2 || continue

        rem_edge!(dual_cell_graph,Int(cells_e[1]),Int(cells_e[2]))
    end

    # connected components give the dual partition.
    dual_partition = [ Int.(component) for component in connected_components(dual_cell_graph)]

    return dual_partition
end