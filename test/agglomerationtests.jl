using Test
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

# ------------------------------------------------------------------
# A patch that encloses a hole must be rejected
# ------------------------------------------------------------------
# Betti2_7 is a square with two holes. The patch made of all its cells has three
# boundary loops (the outer one and one for each hole), so it is not one polygon.

holed_path  = projectdir("data", "meshdata", "Betti2_7.mat")
holed_model = read_mesh(holed_path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())
all_cells   = collect(1:num_cells(holed_model))

@test_throws "encloses a hole" Agglomerate.get_patch_boundary_loop(holed_model, all_cells)

# With H larger than the domain, all cells stay in one patch, so agglomerate fails too.
@test_throws "encloses a hole" agglomerate(holed_model, 2.0)

# A single cell has one boundary loop, which visits each of its vertices once.
loop = Agglomerate.get_patch_boundary_loop(holed_model, [1])
@test length(loop) >= 3
@test allunique(loop)
