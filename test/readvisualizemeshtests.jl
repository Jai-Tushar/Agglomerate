using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_2.mat")
mesh = Agglomerate.read_mesh(path, Agglomerate.MATFormat())

pathfig = projectdir("data", "figures", "hLloyd_2")
Agglomerate.write_vtk(mesh, pathfig)
