using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap


#######################################################################

path  = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

H = 1
agglomerated_model = agglomerate(model, H)

coarse_model = agglomerated_model.coarse_model
patch_models = agglomerated_model.patch_models

pathfig = projectdir("data", "figures", "Lshape_hLloyd_7_agg")
writevtk(coarse_model,pathfig)

mSkeleton = build_macro_skeleton(coarse_model; boundary_clip = true, boundary_clip_factor = 1.0)

path_macro = projectdir("data", "figures", "Lshape_hLloyd_7_macro_edges")
write_vtk(mSkeleton, coarse_model, path_macro)

using Gridap.Geometry: get_faces, get_grid_topology, get_vertex_coordinates

function find_bad_macro_edges(skel, coarse_model)
    topo = get_grid_topology(coarse_model)
    facet_to_vertices = get_faces(topo, 1, 0)

    bad = []

    for edge in skel.macro_edges
        for k in eachindex(edge.faces)
            f = Int(edge.faces[k])

            face_vertices = Set(Int.(facet_to_vertices[f]))
            chain_vertices = Set((Int(edge.vertices[k]), Int(edge.vertices[k+1])))

            if face_vertices != chain_vertices
                push!(bad, (edge.id, k, f, collect(face_vertices), collect(chain_vertices)))
            end
        end
    end

    return bad
end

bad = find_bad_macro_edges(mSkeleton, coarse_model)