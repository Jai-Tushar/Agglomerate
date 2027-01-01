using Agglomerate
using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_5.mat")
mesh = read_mesh(path, Agglomerate.MATFormat())

centroids = get_barycenter(mesh, Agglomerate.Centroid())

pathfig = projectdir("data", "figures", "cen_hLloyd_5")
Agglomerate.write_vtk(centroids, pathfig)

using Gridap

model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
centroids_model = get_barycenter(model, Agglomerate.Centroid())
pathfig = projectdir("data", "figures", "cen_hLloyd_5_gridap_model")
Agglomerate.write_vtk(centroids_model, pathfig)