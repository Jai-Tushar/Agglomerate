using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap

path  = projectdir("data", "meshdata", "hLloyd_5.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

pathfig = projectdir("data", "figures", "hLloyd_5")
writevtk(model, pathfig)


import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes

topo = get_grid_topology(model)
G    = compute_graph(topo, 2, 1; self_loops=false) # rows = cells, cols = neighboring cells, nonzero entrys indicate shared face

centroids = get_barycenter(model, Agglomerate.Centroid())
pathfig = projectdir("data", "figures", "graph_hLloyd5")
write_vtk(G, centroids, pathfig)
