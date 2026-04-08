using MAT
using WriteVTK

mesh = Agglomerate.read_mesh("Agglomerate/data/meshdata/hLloyd_2.mat", Agglomerate.MATFormat())

Agglomerate.write_vtk(mesh, "Agglomerate/data/figures/hLloyd_2")
