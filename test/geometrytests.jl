using Agglomerate
using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_2.mat")
mesh = read_mesh(path, Agglomerate.MATFormat())

centroids = Agglomerate.get_barycenter(mesh, Centroid())

pathfig = projectdir("data", "figures", "cen_hLloyd_2")
Agglomerate.write_vtk(centroids, pathfig)

using Gridap

model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
centroids_model = Agglomerate.get_barycenter(model, Centroid())
pathfig = projectdir("data", "figures", "cen_hLloyd_2_gridap_model")
Agglomerate.write_vtk(centroids_model, pathfig)