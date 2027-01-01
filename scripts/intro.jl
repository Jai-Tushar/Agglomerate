# Minimal example: read a fine polygonal mesh, agglomerate it, build the macro
# skeleton, and write the result for ParaView (VTK) and MATLAB (MAT).
#
# Run from the project folder with
#
#     julia --project=. scripts/intro.jl

using DrWatson
@quickactivate "Agglomerate"

using Agglomerate
using Gridap

meshfile = projectdir("data", "meshdata", "hLloyd_5.mat")
figdir   = projectdir("data", "figures")
outdir   = projectdir("data", "agglomerated")
mkpath(figdir)
mkpath(outdir)

# 1. Read the fine mesh as a Gridap PolytopalDiscreteModel
model = read_mesh(meshfile, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

# 2. Merge fine cells until every patch has diameter at most H
H = 0.25
agglom = agglomerate(model, H)

# 3. Group the fine edges between patches into macro edges
skeleton = build_macro_skeleton(agglom.coarse_model; boundary_clip = true)

println("Fine cells:   ", num_cells(model))
println("Patches:      ", length(agglom.partition))
println("Macro edges:  ", length(skeleton.macro_edges))

# 4. Write the coarse mesh and its skeleton for ParaView
writevtk(agglom.coarse_model, joinpath(figdir, "intro_coarse"))
write_vtk(skeleton, agglom.coarse_model, joinpath(figdir, "intro_macro_edges"))

# 5. Write the fine mesh and the agglomerated mesh for MATLAB
write_parent_model(joinpath(outdir, "intro_parent_model.mat"), model)
write_mesh(joinpath(outdir, "intro_H_0p25.mat"), agglom, skeleton)
