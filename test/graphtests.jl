using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap

path  = projectdir("data", "meshdata", "hLloyd_2.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes

topo = get_grid_topology(model)
G    = compute_graph(topo, 2, 1; self_loops=false) # rows = cells, cols = neighboring cells, nonzero entrys indicate shared face

centroids = get_barycenter(model, Agglomerate.Centroid())
pathfig = projectdir("data", "figures", "graph_hLloyd2")
write_vtk(G, centroids, pathfig)

#########################

using ParallelKMeans
using Base.Threads

X = hcat(centroids...)
Y = kmeans(Hamerly(), X, 2; n_threads=Threads.nthreads(), k_init="k-means++", max_iters=300)
labels = Y.assignments

@show Y.converged
@show Y.counts
@show Y.iterations
@show Y.totalcost

pathfig = projectdir("data", "figures", "kmeans_graph_1")
write_vtk(G, centroids, pathfig, labels)

cen_l1 = findall(==(1), labels)
cen_l2 = findall(==(2), labels)

G1 = G[cen_l1, cen_l1]
G2 = G[cen_l2, cen_l2]

using Graphs
using SparseArrays

g1 = SimpleGraph(G1)
g2 = SimpleGraph(G2)

@assert is_connected(g1)
@assert is_connected(g2)

#######################################################################################################
# To do -- Important for non-convex domains
# If cluster is disconnected, then the graph of that cluster will have multiple connected components.
# comps1 = connected_components(g1)
# comps2 = connected_components(g2)
# G_to_comps1 = [cen_l1[c] for c in comps1]
# G_to_comps2 = [cen_l2[c] for c in comps2]
########################################################################################################

################################################################

import Gridap.ReferenceFEs: get_diameter

polytopes = get_polytopes(model)
hD = map(get_diameter, polytopes)