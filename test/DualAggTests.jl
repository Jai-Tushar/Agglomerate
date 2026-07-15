using DrWatson
using Agglomerate
using Gridap


path  = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

H = 0.5
agg_model = agglomerate(model, H)
mSkel = build_macro_skeleton(agg_model.coarse_model; boundary_clip = true, boundary_clip_factor = 1.0)

dual_agg_model = dualize(agg_model, mSkel)
dual_mSkel = build_macro_skeleton(dual_agg_model.coarse_model; boundary_clip = true, boundary_clip_factor = 1.25)

path_fine = projectdir("data", "figures", "Lshape_hLloyd_7_dual_fine")
Gridap.Visualization.writevtk(dual_agg_model.parent_model,path_fine)

path_coarse = projectdir("data", "figures", "Lshape_hLloyd_7_dual_agg")
Gridap.Visualization.writevtk(dual_agg_model.coarse_model,path_coarse)

path_coarse_edges = projectdir("data", "figures", "Lshape_hLloyd_7_dual_macro_edges")
write_vtk(dual_mSkel, dual_agg_model.coarse_model, path_coarse_edges)

path_coarse_vertices = projectdir("data", "figures", "Lshape_hLloyd_7_dual_macro_vertices")
write_vtk(dual_mSkel.cell_to_macro_vertices, dual_agg_model.coarse_model, path_coarse_vertices)

mkpath(projectdir("data", "figures", "Lshape_hLloyd_7_dual_patch_models"))
for (i, dual_patch_model) in enumerate(dual_agg_model.patch_models)
    pathpatch = projectdir("data", "figures", "Lshape_hLloyd_7_dual_patch_models", "patch_model_$i")
    Gridap.Visualization.writevtk(dual_patch_model, pathpatch)
end

# dual_parent_data = build_dual_parent_model(model)
# pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_dual_parent_model")
# Gridap.Visualization.writevtk(dual_parent_data[1],pathfig)

# pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_agg")
# Gridap.Visualization.writevtk(agg_model.coarse_model,pathfig)
# pathfine = projectdir("data", "figures", "Lshape_hLloyd_7_fine")
# Gridap.Visualization.writevtk(agg_model.parent_model,pathfine)

# center_cell_method = :max_facets_near_center
# center_search_layers = 2

# seedCells = choose_center_cells(agg_model,get_centroid(agg_model.parent_model, 2);method = center_cell_method,search_layers = center_search_layers)
# center_model = restrict(agg_model.parent_model, seedCells)
# Gridap.Visualization.writevtk(center_model, projectdir("data", "figures", "Lshape_hLloyd_7_center_cells"))

# path_data = greedy_pathfinder(agg_model,mSkel;short_edge_factor = 0.35, boundary_short_edge_factor = 0.65, center_cell_method = center_cell_method,center_search_layers = center_search_layers)
# all_cell_paths = vcat(path_data.path_cells,[boundary_path.cells for boundary_path in path_data.boundary_path_data])
# all_path_cells = unique(Int.(reduce(vcat, all_cell_paths; init = Int32[])))
# path_model = restrict(agg_model.parent_model,all_path_cells)
# Gridap.Visualization.writevtk(path_model, projectdir("data", "figures", "Lshape_hLloyd_7_all_path_cells"))



# dual_partition = build_dual_partition(dual_parent_data, path_data)
# dual_patch_models = [restrict(dual_parent_data[1], cluster) for cluster in dual_partition]
# dual_coarse_model = Agglomerate.build_coarse_model(dual_parent_data[1], dual_partition)
# pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_dual_agg")
# Gridap.Visualization.writevtk(dual_coarse_model,pathfig)
# mkpath(projectdir("data", "figures", "Lshape_hLloyd_7_dual_patch_models"))
# for (i, dual_patch_model) in enumerate(dual_patch_models)
#     pathpatch = projectdir("data", "figures", "Lshape_hLloyd_7_dual_patch_models", "patch_model_$i")
#     Gridap.Visualization.writevtk(dual_patch_model, pathpatch)
# end


