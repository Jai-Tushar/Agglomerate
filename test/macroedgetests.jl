using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_vertex_coordinates, get_grid_topology, get_faces

##### Bad macro-edge ordering debugging code #####
# function check_macro_edge_order(edge::MacroEdge, facet_to_vertices)
#     faces = edge.faces

#     length(faces) <= 1 && return true

#     for i in 1:(length(faces)-1)
#         f1 = Int(faces[i])
#         f2 = Int(faces[i+1])

#         v1 = collect(Int32, facet_to_vertices[f1])
#         v2 = collect(Int32, facet_to_vertices[f2])

#         common = intersect(v1, v2)

#         if length(common) != 1
#             return false
#         end
#     end

#     return true
# end

# using Gridap.Geometry: get_vertex_coordinates, get_grid_topology, get_faces

# topo = get_grid_topology(coarse_model)
# facet_to_vertices = get_faces(topo, 1, 0)

# bad_edges = [
#     edge.id for edge in mSkeleton.macro_edges
#     if !check_macro_edge_order(edge, facet_to_vertices)
# ]

# edge = mSkeleton.macro_edges[Int(bad_edges[1])]

# for i in 1:(length(edge.faces)-1)
#     f1 = Int(edge.faces[i])
#     f2 = Int(edge.faces[i+1])

#     v1 = collect(Int32, facet_to_vertices[f1])
#     v2 = collect(Int32, facet_to_vertices[f2])
#     common = intersect(v1, v2)

#     if length(common) != 1
#         println("edge id = ", edge.id)
#         println("bad local pair i = ", i)
#         println("faces = ", f1, ", ", f2)
#         println("vertices = ", v1, ", ", v2)
#         println("common = ", common)
#         break
#     end
# end
#######################################################################

path  = projectdir("data", "meshdata", "hLloyd_5.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

using Gridap.Geometry: get_diameter, get_polytopes

polys = get_polytopes(model)
h = maximum(map(get_diameter, polys))


H = 0.25
agglomerated_model = agglomerate(model, H)

coarse_model = agglomerated_model.coarse_model
patch_models = agglomerated_model.patch_models

pathfig = projectdir("data", "figures", "hLloyd_5_agg")
writevtk(coarse_model,pathfig)

mSkeleton = build_macro_skeleton(coarse_model; boundary_clip = true, boundary_clip_factor = 1.0)

path_macro_edges = projectdir("data", "figures", "hLloyd_5_macro_edges")
write_vtk(mSkeleton, coarse_model, path_macro_edges)

path_macro_vertices = projectdir("data", "figures", "hLloyd_5_macro_vertices")
write_vtk(mSkeleton.cell_to_macro_vertices,coarse_model,path_macro_vertices)



















