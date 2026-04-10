using Agglomerate
using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_2.mat")
mesh = read_mesh(path, Agglomerate.MATFormat())

pathfig = projectdir("data", "figures", "hLloyd_2")
Agglomerate.write_vtk(mesh, pathfig)


using Gridap

model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
pathfig = projectdir("data", "figures", "hLloyd_2_gridap_model")
writevtk(model, pathfig) # Gridap's writevtk function