using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

path  = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())



H = 0.5
agg_model = agglomerate(model, H)
mSkel     = build_macro_skeleton(agg_model.coarse_model; boundary_clip = true, boundary_clip_factor = 1.0)


using Gridap.Geometry: PolytopalDiscreteModel, get_grid_topology, get_faces, get_vertex_coordinates
using Graphs: SimpleGraph
using Graphs: add_edge!, a_star, SimpleEdge, src, dst
using SparseArrays: spzeros
using Gridap.Geometry: restrict, get_face_to_parent_face, compute_graph


z_center_ids = choose_center_vertices(agg_model, mSkel)
cut_edges    = build_local_cut_edges(agg_model, mSkel, z_center_ids)



# dual_agg_model, dual_mSkel = dualize_agglomeration(agg_model, mSkel);
