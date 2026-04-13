using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap

path  = projectdir("data", "meshdata", "hLloyd_2.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

H = 0.5
agglomeration_result = agglomerate(model, H)


import Gridap.Geometry: restrict

coarse_models = [restrict(model, cluster) for cluster in agglomeration_result]

mkpath(projectdir("data", "figures", "hLloyd_2_agglomerated"))
for (i, coarse_model) in enumerate(coarse_models)
    out = projectdir("data", "figures", "hLloyd_2_agglomerated", "coarse_model_$(i)")
    writevtk(coarse_model, out)
end

using Gridap.Geometry: PolytopalDiscreteModel
import Gridap.Geometry: get_face_tag, get_face_labeling, get_vertex_coordinates, get_diameter

# function get_patch_diameter(model::PolytopalDiscreteModel)
#     labels = get_face_labeling(model)
#     boundary_node_mask = get_face_tag(labels,"boundary",0)
#     boundary_nodes = findall(==(2), boundary_node_mask)
#     coordinates = model.grid.node_coordinates
#     bd_coordinates = coordinates[boundary_nodes]
#     return get_diameter(bd_coordinates)
# end

import Gridap.Geometry: get_polytopes
polys_i =  map(get_polytopes, coarse_models) 
h = map(get_patch_diameter, coarse_models)

labels = get_face_labeling(coarse_models[2])