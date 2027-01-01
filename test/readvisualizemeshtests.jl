using Agglomerate
using DrWatson
using MAT
using WriteVTK

path = projectdir("data", "meshdata", "hLloyd_6.mat")
mesh = read_mesh(path, Agglomerate.MATFormat())

pathfig = projectdir("data", "figures", "hLloyd_6")
write_vtk(mesh, pathfig)


using Gridap

model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
pathfig = projectdir("data", "figures", "hLloyd_6_gridap_model")
writevtk(model, pathfig) # Gridap's writevtk function