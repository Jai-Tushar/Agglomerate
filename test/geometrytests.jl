using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_2.mat")
mesh = Agglomerate.read_mesh(path, Agglomerate.MATFormat())

centroids = Agglomerate.get_barycenter(mesh, Centroid())

pathfig = projectdir("data", "figures", "cen_hLloyd_2")
Agglomerate.write_vtk(centroids, pathfig)