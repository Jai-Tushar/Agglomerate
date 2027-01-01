struct PatchBoundary{C}
    coordinates::C
    facets::Vector{Int}     # not oriented
    nodes::Vector{Int}
end


function get_patch_boundary(model::PolytopalDiscreteModel, cluster::Vector{Int})
    topo = get_grid_topology(model)
    cell_to_facets    = get_faces(topo, 2, 1)
    facet_to_cells    = get_faces(topo, 1, 2)
    facet_to_vertices = get_faces(topo, 1, 0)

    active = falses(length(cell_to_facets))
    active[cluster] .= true

    # facets touched by the active cluster
    candidate_facets = Int[]
    for cell in cluster
        append!(candidate_facets, cell_to_facets[cell])
    end
    unique!(candidate_facets)

    boundary_nodes  = Int[]
    boundary_facets = Int[]
    
    # if nactive == 1: facet is on patch boundary
    # if nactive == 2: facet is inside the patch
    # if nactive == 0: facet does not touch the patch
    for facet in candidate_facets
        neighboring_cells = facet_to_cells[facet]
        nactive = count(cell -> active[cell], neighboring_cells)

        # patch boundary facet = exactly one active neighboring cell
        if nactive == 1
            append!(boundary_nodes, facet_to_vertices[facet])
            append!(boundary_facets, facet)
        end
    end
    unique!(boundary_nodes)

    coordinates = get_vertex_coordinates(topo)

    return PatchBoundary(
        coordinates[boundary_nodes],
        boundary_facets,
        boundary_nodes
    )
end

function get_patch_diameter(model::PolytopalDiscreteModel, cluster::Vector{Int})
    bd = get_patch_boundary(model, cluster)
    return get_diameter(bd.coordinates)
end

function get_patch_diameter(model::PolytopalDiscreteModel)
    cluster = collect(1:num_cells(model))
    bd = Agglomerate.get_patch_boundary(model, cluster)
    return get_diameter(bd.coordinates)
end


"""
    agglomerate(model, H; kwargs...)

Merge the cells of `model` into connected patches of diameter at most `H`, and
return an `AgglomerationOutput` with the partition, the patch models and the
coarse model. The README lists the keyword arguments.

Each patch becomes one polygon of the coarse model, so its boundary must be a
single closed loop. An error is thrown if a patch encloses a hole of the domain
or another patch; in that case, use a smaller `H`. See [`get_patch_boundary_loop`](@ref).
"""
function agglomerate(
    model::PolytopalDiscreteModel,
    H::Real;
    kwargs...
)
    partition = _agglomerate(
        model,
        compute_graph(get_grid_topology(model), 2, 1; self_loops=false),
        get_barycenter(model, Agglomerate.Centroid()),
        collect(1:num_cells(model)),
        H;
        kwargs...
    )

    patch_models = [restrict(model, cluster) for cluster in partition]
    coarse_model = build_coarse_model(model, partition)

    return AgglomerationOutput(model, partition, patch_models, coarse_model)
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
    parallel_recursion::Bool = false,
    min_parallel_cells::Int = 256 # Only create parallel child tasks if the current patch contains at least 256 fine cells.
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

    #-----------------------------------------
    # Recursive threading decision
    #-----------------------------------------
    spawn_child = parallel_recursion && Threads.nthreads() > 1 && n_threads >= 2 && length(active_cells) >= min_parallel_cells

    if spawn_child
        # Split the available thread budget between the two children.
        n_threads_1 = floor(Int, n_threads / 2)
        n_threads_2 = n_threads - n_threads_1

        task1 = Threads.@spawn _agglomerate(
            model, G, centroids, active_cells1, H;
            alg = alg, n_threads = n_threads_1, k_init = k_init, max_iters = max_iters,
            parallel_recursion = parallel_recursion, min_parallel_cells = min_parallel_cells
        )
        # The reason to prefer the one-spawn version is efficiency. The current thread is already sitting there. Instead of spawning both children and then waiting, we spawn one child and let the current thread immediately compute the other child
        τ2 = _agglomerate(
            model, G, centroids, active_cells2, H;
            alg = alg, n_threads = n_threads_2, k_init = k_init, max_iters = max_iters,
            parallel_recursion = parallel_recursion, min_parallel_cells = min_parallel_cells
        )

        τ1 = fetch(task1)

        return vcat(τ1, τ2)
    end
    
    #------------------------------------------ 
    # Serial fallback
    #------------------------------------------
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


struct AgglomerationOutput{M<:PolytopalDiscreteModel,PM<:PolytopalDiscreteModel,CM}
    parent_model::M
    partition::Vector{Vector{Int}}   # fine-cell ids in each agglomerate -> kmeans cluster assignment
    patch_models::Vector{PM}         # contains relationship to parents
    coarse_model::CM                 
end

# To build a coarse model, we need to turn each patch into one ordered coarse polygon. For this we need an ordered cyclic boundary vertex list for each patch

function signed_area(coords)
    n = length(coords)
    n < 3 && return 0.0

    s = 0.0
    for i in 1:n
        p = coords[i]
        q = coords[mod1(i + 1, n)]
        s += p[1] * q[2] - q[1] * p[2]
    end
    return 0.5 * s
end


"""
    get_patch_boundary_loop(model, patch)

Return the boundary of `patch` as one ordered list of vertex ids of `model`, in
counter-clockwise order. `patch` is a vector of cell ids.

The boundary edges of the patch tell us which boundary vertices are connected.
If the boundary is a single closed loop, every boundary vertex has exactly two
neighbours, so the ordered list is found by starting at one vertex and walking
from neighbour to neighbour until we return to the start.

A coarse cell is stored as one polygon, so its boundary must be a single loop.
Two checks enforce this, and each throws an error if it fails:

1. Every boundary vertex has exactly two neighbours. This fails, for example,
   when two parts of the patch touch only at a vertex.
2. The walk visits every boundary vertex. This fails when the patch encloses a
   hole of the domain or another patch. The outer boundary and the inner one are
   then two separate loops. Each of them passes the first check, but the walk
   follows only the loop it starts on. Without the second check, the other loop
   would be dropped and the coarse cell would be wrong without any warning.

If the second check fails, use a smaller `H` in [`agglomerate`](@ref), so that no
patch goes all the way around a hole.
"""
function get_patch_boundary_loop(model::PolytopalDiscreteModel, patch::Vector{Int})
    topo = get_grid_topology(model)
    facet_to_vertices = get_faces(topo, 1, 0)

    bd = get_patch_boundary(model, patch)

    # Build boundary-node adjacency graph
    # adj stores, for each patch boundary node, the list of neighboring nodes on the patch boundary
    adj = Dict{Int,Vector{Int}}()
    for facet in bd.facets
        verts = facet_to_vertices[facet]
        a, b = verts
        push!(get!(adj, a, Int[]), b)
        push!(get!(adj, b, Int[]), a)
    end

    # For a simple polygonal loop, every boundary node has degree 2
    for (node, nbrs) in adj
        length(nbrs) == 2 || error("Patch boundary is not a single simple loop at node $node.")
    end

    start = minimum(bd.nodes) 
    ordered = Int[start]

    prev = 0
    curr = start

    while true
        nbrs = adj[curr]
        nxt = (nbrs[1] == prev) ? nbrs[2] : nbrs[1]

        if nxt == start
            break
        end

        push!(ordered, nxt)
        prev, curr = curr, nxt
    end

    # The walk stays on one loop. If it missed some boundary nodes, the patch has
    # a second boundary loop, i.e. it encloses a hole.
    length(ordered) == length(bd.nodes) || error(
        "Patch boundary has more than one loop: the walk visited $(length(ordered)) of " *
        "$(length(bd.nodes)) boundary nodes, so the patch encloses a hole. Use a smaller H."
    )

    # Enforce CCW orientation
    coords = get_vertex_coordinates(topo)[ordered]
    if signed_area(coords) < 0
        reverse!(ordered)
    end

    return ordered
end

function build_coarse_model(model::PolytopalDiscreteModel, partition::Vector{Vector{Int}},)
    topo = get_grid_topology(model)
    parent_coords = get_vertex_coordinates(topo)

    # Each coarse element as an ordered loop in global fine-node numbering
    coarse_elems_global = [Int32.(get_patch_boundary_loop(model, cluster)) for cluster in partition]

    # Collect used global nodes
    used_global_nodes = Int[]
    for elem in coarse_elems_global
        append!(used_global_nodes, elem)
    end
    sort!(used_global_nodes)
    unique!(used_global_nodes)

    # Global-to-local remap for the coarse model
    # output: the global node x got remapped to y, i.e., x => y. This creates
    # the mapping used_global_nodes[1] => 1 ...
    g2l = Dict(node => Int32(i) for (i, node) in enumerate(used_global_nodes))

    # Local coarse connectivity
    # For each coarse element, we have a list of global node numbers (global connectivity). We use 
    # the g2l mapping to turn this into a list of local node numbers for the coarse model.
    coarse_elems = [Int32[g2l[node] for node in elem] for elem in coarse_elems_global]

    # Coarse coordinates
    coarse_coordinates = [Point(parent_coords[node][1], parent_coords[node][2]) for node in used_global_nodes]

    # Coarse polytopes
    polytopes = [Polygon(coarse_coordinates[elem]) for elem in coarse_elems]

    elems_c   = Table(coarse_elems)
    topo_c    = PolytopalGridTopology(coarse_coordinates, elems_c, polytopes)
    grid_c    = PolytopalGrid(coarse_coordinates, elems_c, polytopes)
    labels_c  = FaceLabeling(topo_c)

    return PolytopalDiscreteModel(grid_c, topo_c, labels_c)
end

