using Agglomerate
using DrWatson
using WriteVTK
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

# using NaturalEarth, GeoGmsh
# countries = naturalearth("admin_0_countries", 110)
# geoms_to_msh(countries, "france";
#   select       = row -> get(row, :NAME, "") == "France" && row.ring == 1,
#   target_crs   = "EPSG:3857",
#   simplify_alg = MinEdgeLength(tol = 5_000.0),
#   bbox_size    = 100.0,
#   mesh_size    = 2.0,
# )
# countries = naturalearth("admin_0_countries", 50) # finer resolution
# geoms_to_msh(countries, "usa";
#   select       = row -> get(row, :NAME, "") == "United States of America" && row.ring == 1,
#   target_crs   = "EPSG:3857",
#   simplify_alg = MinEdgeLength(tol = 5_000.0), 
#   mesh_size    = 1.0,
# )

path  = projectdir("data", "meshdata", "usa_tri.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

diam_Ω = get_patch_diameter(model)

H = diam_Ω / 5.0
agglomerated_model = agglomerate(model, H)

coarse_model = agglomerated_model.coarse_model
patch_models = agglomerated_model.patch_models

# hs = map(get_patch_diameter, patch_models)
# polys = get_polytopes(coarse_model)
# diameters = map(get_diameter, polys)

pathfig = projectdir("data", "figures", "usa_agg")
writevtk(coarse_model,pathfig)

mkpath(projectdir("data", "figures", "patch_models"))
for (i, patch_model) in enumerate(patch_models)
    pathpatch = projectdir("data", "figures", "patch_models", "patch_model_$i")
    writevtk(patch_model, pathpatch)
end


