using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

using Gridap.Geometry: PolytopalDiscreteModel, get_grid_topology, get_faces, get_vertex_coordinates, restrict, compute_graph
using Graphs: a_star, SimpleGraph, src, dst, vertices, neighbors, rem_edge!

using Graphs: SimpleGraph, has_edge, rem_edge!, connected_components
using Gridap.Geometry: Point, Polygon, PolytopalGridTopology, PolytopalGrid, FaceLabeling, PolytopalDiscreteModel, get_grid_topology, get_faces, get_vertex_coordinates, restrict, compute_graph

using Gridap.Arrays: Table
using Gridap.Geometry: orient_nodes_positive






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
    _astar_cell_path(parent_model, source_cell, target_cell, patch)

    Find a path in the parent dine-cell adjacency graph from `source_cell` to `target_cell`, restricted to the `patch`.

    Returns: path_cells = [K_1, ... , K_m].

    Algo:
    1. Start with the parent fine mesh.
    2. Restrict the parent topology to the local patch.
    3. Gridap renumbers nodes and facets locally. So convert the parent source and target node ids to local node ids.
    4. Build the cell adjacency graph on the local patch
    5. Run A* on this graph
    6. Recover the cell wise path from A* output
    7. Convert the local cell ids back to parent cell ids.
"""

function _astar_cell_path(parent_model::PolytopalDiscreteModel, source_cell, target_cell, 
                          patch::Vector{Int}, used_parent_cells::Set{Int32}, reusable_parent_cells::Set{Int32})

    parent_topo = get_grid_topology(parent_model)
    local_topo, d_to_dface_to_parent_dface = restrict(parent_topo, patch)
    local_cell_to_parent_cell   = d_to_dface_to_parent_dface[3]

    local_source_cell = findfirst(isequal(source_cell), local_cell_to_parent_cell)
    local_target_cell = findfirst(isequal(target_cell), local_cell_to_parent_cell)

    graph = SimpleGraph(compute_graph(local_topo, 2, 1; self_loops = false))
    filter_graph!(graph, local_cell_to_parent_cell,used_parent_cells,local_source_cell,local_target_cell,reusable_parent_cells)

    path_edges = a_star(graph, local_source_cell, local_target_cell)

    isempty(path_edges) && error(
    "No centroid cell path found from cell $source_cell to cell $target_cell inside the requested patch.")

    local_path_cells = Int[local_source_cell]
    current = local_source_cell

    for edge in path_edges

        a = src(edge) # start vertex of the edge
        b = dst(edge) # end vertex of the edge

        if a == current
            next_cell = b
        elseif b == current
            next_cell = a
        end

        push!(local_path_cells, next_cell)
        current = next_cell

    end

    path_cells = [local_cell_to_parent_cell[local_cell] for local_cell in local_path_cells]
    return path_cells
end

"""
    filter_graph!(graph, local_cell_to_parent_cell, used_parent_cells, local_source_cell, local_target_cell)
    If a local cell corresponds to a parent cell that is already in
    `used_parent_cells`, then all graph edges incident to that local cell are
    removed. This isolates the cell in the graph, so A* cannot pass through it.

    The source and target cells are never removed, even if they were already used.

    1. Loop over every local cell in the graph.
    2. Convert the local cell id to its parent-cell id.
    3. If the parent cell was not used before, leave it unchanged.
    4. If the parent cell was used before, check whether it is the current
       source or target cell.
    5. If it is source or target, keep it.
    6. Otherwise, remove all edges incident to this local cell.
    7. Return the modified graph.
"""

# function filter_graph!(
#     graph::SimpleGraph,
#     local_cell_to_parent_cell,
#     used_parent_cells::Set{Int32},
#     local_source_cell::Int,
#     local_target_cell::Int
# )

#     for local_cell in vertices(graph)

#         parent_cell = local_cell_to_parent_cell[local_cell]

#         parent_cell in used_parent_cells || continue

#         # Never remove source or target.
#         if local_cell == local_source_cell || local_cell == local_target_cell
#             continue
#         end

#         # Remove all incident edges.
#         for nb in collect(neighbors(graph, local_cell))
#             rem_edge!(graph, local_cell, nb)
#         end
#     end

#     return graph
# end

function filter_graph!(
    graph::SimpleGraph,
    local_cell_to_parent_cell,
    used_parent_cells::Set{Int32},
    local_source_cell::Int,
    local_target_cell::Int,
    reusable_parent_cells::Set{Int32},
)

    for local_cell in vertices(graph)

        parent_cell =
            Int32(local_cell_to_parent_cell[local_cell])

        parent_cell in used_parent_cells || continue

        # Do not block source/target.
        if local_cell == local_source_cell || local_cell == local_target_cell
            continue
        end

        # Do not block cells near coarse centers.
        if parent_cell in reusable_parent_cells
            continue
        end

        for nb in collect(neighbors(graph, local_cell))
            rem_edge!(graph, local_cell, nb)
        end
    end

    return graph
end

function cell_neighborhood(graph::SimpleGraph, seed_cell, layers)

    patch = Set{Int32}([Int32(seed_cell)])

    front = Set{Int32}([Int32(seed_cell)])

    for _ in 1:layers

        new_front = Set{Int32}()

        for cell in front
            for nb in neighbors(graph, Int(cell))

                nb = Int32(nb)

                nb in patch && continue
                push!(patch, nb)
                push!(new_front, nb)
            end
        end

        front = new_front
    end

    return patch
end


function build_centroid_paths(agg_model::Agglomerate.AgglomerationOutput, mSkel::MacroSkeleton; short_edge_factor = 0.2)

    parent_model = agg_model.parent_model
    coarse_model = agg_model.coarse_model
    partition    = agg_model.partition

    cell_centroids = get_centroid(parent_model, 2)
    seed_cells   = choose_center_cells(agg_model, cell_centroids)

    coarse_topo = get_grid_topology(coarse_model)
    coarse_facet_to_nodes = get_faces(coarse_topo, 1, 0)
    coarse_node_coordinates = get_vertex_coordinates(coarse_topo)

    patch_diameters = [get_patch_diameter(parent_model, partition[i]) for i in eachindex(partition)]

    active_macro_edges = Int32[]
    path_cells = Vector{Vector{Int32}}()
    used_parent_cells = Set{Int32}()

    parent_graph = SimpleGraph(compute_graph(get_grid_topology(parent_model),2,1;self_loops = false))

    # reusable_parent_cells = Set{Int32}()

    # for seed in seed_cells
    #     union!(reusable_parent_cells, cell_neighborhood(parent_graph, seed, 1))
    # end

    # Only the center/seed cells are reusable.
    # Their neighboring cells are not reusable.
    reusable_parent_cells = Set{Int32}(seed_cells)

    for k in eachindex(mSkel.macro_edges)

        macro_edge = mSkel.macro_edges[k]

        macro_edge.kind == :interior || continue

        i, j = macro_edge.cells

        edge_length = get_measure(macro_edge.faces, coarse_facet_to_nodes, coarse_node_coordinates)
        local_H     = min(patch_diameters[i], patch_diameters[j])
        is_short    = edge_length < short_edge_factor * local_H

        is_short && continue

        patch = vcat(partition[i], partition[j])

        # path_k = _astar_cell_path(parent_model, seed_cells[i], seed_cells[j], patch, used_parent_cells, reusable_parent_cells)
        path_k = nothing

        for layers in 0:2

            reusable_parent_cells = Set{Int32}(seed_cells)

            if layers > 0
                union!(
                    reusable_parent_cells,
                    cell_neighborhood(parent_graph, seed_cells[i], layers),
                )

                union!(
                    reusable_parent_cells,
                    cell_neighborhood(parent_graph, seed_cells[j], layers),
                )
            end

            try
                path_k = _astar_cell_path(
                    parent_model,
                    seed_cells[i],
                    seed_cells[j],
                    patch,
                    used_parent_cells,
                    reusable_parent_cells,
                )

                break

            catch err
                layers == 2 && rethrow(err)
            end
        end

        push!(active_macro_edges, k)
        push!(path_cells, path_k)
        union!(used_parent_cells, path_k) # Mark this path as used so later paths avoid it
    end

    return (active_macro_edges, path_cells)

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
    edge_key(a,b)

Return an orientation-independent key for the edge with endpoints `a` and `b`.
Thus edge `(a,b)` and edge `(b,a)` get the same key.
"""
edge_key(a,b) = Int32(a) < Int32(b) ? (Int32(a), Int32(b)) : (Int32(b), Int32(a))



using Graphs: SimpleGraph, rem_edge!, connected_components

"""
    build_dual_partition(dual_parent_data, dual_data)

Build the partition of the dual parent mesh using 'dual_data' which is obtained from primal agglomerated mesh and primal macro skeleton.

Input
-----
`dual_parent_data[1]` The dual parent model.
`dual_parent_data[2]` Map from primal cell id to dual node id.
`dual_data[2]` Centroid paths written in primal cell ids.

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
function build_dual_partition(dual_parent_data, dual_data)

    dual_parent_model = dual_parent_data[1]
    primal_cell_to_dual_node = dual_parent_data[2]
    path_cells = dual_data[2]

   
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
writevtk(agg_model.coarse_model,pathfig)

path_macro_vertices = projectdir("data", "figures", "hLloyd_5_macro_vertices")
write_vtk(mSkel.cell_to_macro_vertices, agg_model.coarse_model, path_macro_vertices)






seedCells = choose_center_cells(agg_model, get_centroid(agg_model.parent_model, 2))

center_model = restrict(agg_model.parent_model, seedCells)

writevtk(center_model, projectdir("data", "figures", "hLloyd_5_center_cells"))




dual_data = build_centroid_paths(agg_model, mSkel; short_edge_factor = 0.2)

all_path_cells = unique(Int.(reduce(vcat, dual_data[2]; init = Int32[])))
path_model = restrict(agg_model.parent_model,all_path_cells)
writevtk(path_model, projectdir("data", "figures", "hLloyd_5_all_path_cells"))



dual_parent_data = build_dual_parent_model(agg_model.parent_model)

pathfig = projectdir("data", "figures", "hLloyd_5_dual_parent_model")
writevtk(dual_parent_data[1],pathfig)











dual_partition = build_dual_partition(dual_parent_data, dual_data)

dual_patch_models = [restrict(dual_parent_data[1], cluster) for cluster in dual_partition]

dual_coarse_model = Agglomerate.build_coarse_model(dual_parent_data[1], dual_partition)

pathfig = projectdir("data", "figures", "hLloyd_5_dual_agg")
writevtk(dual_coarse_model,pathfig)

mkpath(projectdir("data", "figures", "hLloyd_5_dual_patch_models"))
for (i, dual_patch_model) in enumerate(dual_patch_models)
    pathpatch = projectdir("data", "figures", "hLloyd_5_dual_patch_models", "patch_model_$i")
    writevtk(dual_patch_model, pathpatch)
end

