using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

path  = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())



H = 0.75
agglomerated_model = agglomerate(model, H)

coarse_model = agglomerated_model.coarse_model
patch_models = agglomerated_model.patch_models

hs = map(get_patch_diameter, patch_models)
polys = get_polytopes(coarse_model)
diameters = map(get_diameter, polys)

pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_agg")
writevtk(coarse_model,pathfig)

mkpath(projectdir("data", "figures", "patch_models"))
for (i, patch_model) in enumerate(patch_models)
    pathpatch = projectdir("data", "figures", "patch_models", "patch_model_$i")
    writevtk(patch_model, pathpatch)
end


