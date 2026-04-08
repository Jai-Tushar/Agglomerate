using MAT

file = matopen("Agglomerate.jl/data/meshdata/hLloyd_2.mat")
mesh_data = read(file,"mesh")