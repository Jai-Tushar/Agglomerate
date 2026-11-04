using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes

path  = projectdir("data", "meshdata", "hLloyd_2.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
topo = get_grid_topology(model)
G    = compute_graph(topo, 2, 1; self_loops=false)
centroids = get_barycenter(model, Agglomerate.Centroid())

bisection_result = bisect(G, centroids; alg=Agglomerate.Hamerly(), n_threads=Threads.nthreads(), k_init="k-means++", max_iters=300)

@show bisection_result.kmeans_result.converged
@show bisection_result.kmeans_result.counts
@show bisection_result.kmeans_result.iterations
@show bisection_result.kmeans_result.totalcost

pathfig = projectdir("data", "figures", "kmeans_graph_1")
write_vtk(G, centroids, pathfig, bisection_result.labels)



