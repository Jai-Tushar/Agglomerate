function get_patch_boundary_coordinates(model::PolytopalDiscreteModel, cluster::Vector{Int})
    topo = get_grid_topology(model)
    cell_to_facets = get_faces(topo, 2, 1)  
    facet_to_cells = get_faces(topo, 1, 2)
    facet_to_vertices = get_faces(topo, 1, 0)
    
    active = falses(length(cell_to_facets))
    active[cluster] .= true

    # only facets touched by the active cluster
    candidate_facets = Int[]
    for cell in cluster
        append!(candidate_facets, cell_to_facets[cell])
    end
    unique!(candidate_facets)

    # boundary nodes of the active cluster
    boundary_nodes = Int[]
    for facet in candidate_facets
        neighboring_cells = facet_to_cells[facet]
        nactive = count(cell -> active[cell], neighboring_cells)

        # only consider facets with exactly one active neighbor (i.e., boundary facets)
        if nactive == 1
            append!(boundary_nodes, facet_to_vertices[facet])
        end
    end
    unique!(boundary_nodes)

    coordinates = get_vertex_coordinates(topo)

    return coordinates[boundary_nodes]
end

function get_patch_diameter(model::PolytopalDiscreteModel, cluster::Vector{Int})
    bd_coordinates = get_patch_boundary_coordinates(model, cluster)
    return get_diameter(bd_coordinates)
end

function agglomerate(
    model::PolytopalDiscreteModel,
    H::Real;
    n_threads::Int = Threads.nthreads(),
    alg = Hamerly(),
    k_init = "k-means++",
    max_iters = 300,
)
    topo = get_grid_topology(model)
    G = compute_graph(topo, 2, 1; self_loops=false)
    centroids = get_barycenter(model, Agglomerate.Centroid())

    ncells = num_cells(model)
    active_cells = collect(1:ncells)

    return _agglomerate(
        model,
        G,
        centroids,
        active_cells,
        H;
        alg = alg,
        n_threads = n_threads,
        k_init = k_init,
        max_iters = max_iters,
    )
end

function _agglomerate(
    model::PolytopalDiscreteModel,
    G::AbstractMatrix,
    centroids::Vector{Vector{Float64}},
    active_cells::Vector{Int},
    H::Real;
    n_threads::Int = Threads.nthreads(),
    alg = Hamerly(),
    k_init = "k-means++",
    max_iters = 300,
)
    if length(active_cells) < 2
        return [active_cells]
    end

    if get_patch_diameter(model, active_cells) <= H
        return [active_cells]
    end

    Gsub = G[active_cells, active_cells]
    csub = centroids[active_cells]

    Br = bisect(Gsub, csub; alg=alg, n_threads=n_threads, k_init=k_init, max_iters=max_iters)

    # Fails if disconnected, e.g., might fail for non-convex domains.
    # To do: A repair if disconnected.
    active_cells1 = active_cells[Br.cells1]
    active_cells2 = active_cells[Br.cells2]

    τ1 = _agglomerate(
        model, G, centroids, active_cells1, H;
        alg = alg, n_threads = n_threads, k_init = k_init, max_iters = max_iters,
    )

    τ2 = _agglomerate(
        model, G, centroids, active_cells2, H;
        alg = alg, n_threads = n_threads, k_init = k_init, max_iters = max_iters,
    )

    return vcat(τ1, τ2)
end