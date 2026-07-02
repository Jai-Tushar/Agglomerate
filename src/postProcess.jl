


"""
    choose_center_vertices(agg_model, mSkel)

    For each agglomerated subdomain D_i, choose one fine vertex near its center.

"""


function choose_center_vertices(agg_model::Agglomerate.AgglomerationOutput, mSkel::MacroSkeleton)
    
    parent_model = agg_model.parent_model
    coarse_model = agg_model.coarse_model
    partition    = agg_model.partition

    parent_topo = get_grid_topology(parent_model)
    parent_cell_to_vertices = get_faces(parent_topo, 2, 0)
    parent_nodes = parent_model.grid.node_coordinates

    coarse_topo = get_grid_topology(coarse_model)
    coarse_nodes = coarse_model.grid.node_coordinates
    mat_view_coarse_nodes = transpose(reshape(reinterpret(Float64, coarse_nodes), 2, :))
    coarse_elems = coarse_model.grid.cell_node_ids

    z_center = Vector{Int}(undef, length(partition))

    for i in eachindex(partition)

        x_i = only(get_centroid(mat_view_coarse_nodes, [collect(coarse_elems[i])], 2))

        # all fine vertices belonging to agglomerate D_i
        fine_vertex_ids = Int[]
        for cell in partition[i]
            append!(fine_vertex_ids, parent_cell_to_vertices[cell])
        end

        unique!(fine_vertex_ids)

        # snap x_i to the nearest fine vertex of D_i
        best_vertex_id = fine_vertex_ids[1]
        best_dist = Inf
        for vertex_id in fine_vertex_ids
            p = parent_nodes[vertex_id]

            dist = _distance(p, x_i)
            if dist < best_dist
                best_vertex_id = vertex_id
                best_dist = dist
            end
        end

        z_center[i] = best_vertex_id
    end

    return z_center

end
        


"""
   build_local_cut_edges(agg_model, mSkel, z_center)

    For each macro edge, compute local fine-edge paths connecting the center vertices of the two agglomerates. 
    
    Interior macro edge:
        D_i -- D_j
        path from z_center[i] to z_center[j] inside D_i U D_j

    Boundary macro edge:
        boundary of D_i
        paths from z_center[i] to the boundary macro vertices of D_i
            
    Returns
    
    local_cut_edges::Vector{Vector{Int}}

    where 'local_cut_edges[k]' contains parent fine-edge ids produced by macro edge 'k'.
"""

function build_local_cut_edges(agg_model::Agglomerate.AgglomerationOutput, mSkel::MacroSkeleton, z_center::Vector{Int})

    parent_model = agg_model.parent_model
    partition    = agg_model.partition

    # coarse_node -> parent_node
    coarse_to_parent_nodes = get_coarse_to_parent_nodes(parent_model, partition)

    cut_edges = Vector{Vector{Int}}(undef, length(mSkel.macro_edges))

    for k in eachindex(mSkel.macro_edges)
        
        macro_edge = mSkel.macro_edges[k]

        if macro_edge.kind == :interior

            i, j = macro_edge.cells
            cut_edges[k] = _astar_cut_edges(parent_model, z_center[i], z_center[j], vcat(partition[i], partition[j]))
        
        elseif macro_edge.kind == :boundary
            
            i, _ = macro_edge.cells
            
            a_coarse, b_coarse = macro_edge.macro_vertices
            a = coarse_to_parent_nodes[Int(a_coarse)]
            b = coarse_to_parent_nodes[Int(b_coarse)]

            path_a = _astar_cut_edges(parent_model, z_center[i], a, partition[i])
            path_b = _astar_cut_edges(parent_model, z_center[i], b, partition[i])

            cut_edges[k] = unique!(vcat(path_a, path_b))
        end
        
    end

    return cut_edges

end

function get_coarse_to_parent_nodes(parent_model::PolytopalDiscreteModel, partition::Vector{Vector{Int}})

    used_parent_nodes = Int[]

    for cluster in partition
        append!(used_parent_nodes, Agglomerate.get_patch_boundary_loop(parent_model, cluster))
    end

    sort!(used_parent_nodes)
    unique!(used_parent_nodes)

    return used_parent_nodes
end


"""
    _astar_cut_edges(parent_model, source_node, target_node, patch)

    Compute a shortest fine-edge path from 'source_node' to 'target_node' inside the agglomerated patch 'patch' using A* search. provided by the Graphs.jl package. 

    *********************NOTE****************************
    The graph is unweighted: every fine edge has cost 1. So the returned path minimizes the number of fine edges, not the physical
    geometric length.
    *****************************************************

    Returns:

        'path_facets::Vector{Int}': Fine facet ids of the A* path connecting 'source_node' to 'target_node' inside the agglomerated patch 'patch'. These returned fine facets are the cut edges produced by this local macro-edge problem.

    Algo:
    1. Start with parent fine mesh
    2. Take only the patch cells: patch = D_i U D_j
    3. Restrict the parent topology to this patch.
    4. In the restricted topology, Gridap renumbers things locally:
    5. Run A* from Graphs.jl locally.
    6. A* returns a path in local node id pairs.
    7. Convert those local path node pairs back to parent fine facet ids.
    8. save the parent parent fine facet ids as the cut edges.    

"""


function _astar_cut_edges(parent_model::PolytopalDiscreteModel, source_node::Int, target_node::Int, patch::Vector{Int})

    parent_topo = get_grid_topology(parent_model)
   
    local_topo, d_to_dface_to_parent_dface = restrict(parent_topo, patch)
    local_node_to_parent_node   = d_to_dface_to_parent_dface[1]
    

    local_source_node = findfirst(==(source_node), local_node_to_parent_node)
    local_target_node = findfirst(==(target_node), local_node_to_parent_node)

    g = SimpleGraph(compute_graph(local_topo, 0, 1; self_loops=false))

    # A* path in local graph edges
    path = a_star(g, local_source_node, local_target_node)

    isempty(path) && error("No A* path found from node $source_node to node $target_node inside the agglomerated patch.")


    # Build a dictionary
    # A* star returns, for eg, edge 1: local vertex 4 -- local vertex 9; edge 2: local vertex 9 -- local vertex 12
    # We want to save fine facet ids corresponding to these vertex pairs. So we build a dictionary mapping (local vertex a, local # vertex b) -> local facet id.
    # we use the min and max functions because the edge is undirected. So (4, 9) and (9, 4) should mean the same fine edge.
    local_facet_to_nodes = get_faces(local_topo, 1, 0)
    

    node_pair_to_local_facet = Dict{Tuple{Int,Int},Int}()

    for local_facet in 1:length(local_facet_to_nodes)
        a, b = local_facet_to_nodes[local_facet]
        a = Int(a)
        b = Int(b)

        node_pair = (min(a, b), max(a, b))

        node_pair_to_local_facet[node_pair] = local_facet
    end
    
    # Convert the A* path from local facet ids to parent fine facet ids.
    path_facets = Int32[]
    local_facet_to_parent_facet = d_to_dface_to_parent_dface[2]

    for edge in path
        a = src(edge) # start vertex of the edge
        b = dst(edge) # end vertex of the edge

        local_facet = node_pair_to_local_facet[(min(a, b), max(a, b))]
        parent_facet = local_facet_to_parent_facet[local_facet]

        push!(path_facets, Int32(parent_facet))
    end

    return path_facets

end


function _distance(p, q)
    dx = p[1] - q[1]
    dy = p[2] - q[2]

    return sqrt(dx * dx + dy * dy)
end
