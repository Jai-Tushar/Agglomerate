
###################################################################################
#   1. Read a fine mesh from a MAT file.
#   2. Build an agglomerated/coarse mesh.
#   3. Build the macro skeleton of the coarse mesh.
#   4. Export visualization files for quick manual inspection.
#   5. Use `write_mesh` to export the agglomerated data structure to a MAT file.
#   6. Read the MAT file back and check that the expected top-level blocks exist.
#
# This is not a deep structural test. It checks that the complete
# workflow runs without error and that the MAT file contains the main data blocks.
###################################################################################

using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: get_diameter, get_polytopes
using Test
using Gridap: Tests

@testset "Write mesh tests" begin

    # ----------------------------------------------------------------------
    # 1. Read the fine Gridap model from a MAT mesh file
    # ----------------------------------------------------------------------

    path = projectdir("data", "meshdata", "hLloyd_5.mat")
    model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

    # ----------------------------------------------------------------------
    # 2. Agglomerate the fine mesh
    # ----------------------------------------------------------------------

    H = 0.25
    agglomerated_model = agglomerate(model, H)

    coarse_model = agglomerated_model.coarse_model
    patch_models = agglomerated_model.patch_models

    @test length(patch_models) > 0

    # ----------------------------------------------------------------------
    # 3. Write the coarse/agglomerated model to VTK for visualization
    # ----------------------------------------------------------------------

    pathfig = projectdir("data", "figures", "hLloyd_5_agg")
    writevtk(coarse_model, pathfig)

    # ----------------------------------------------------------------------
    # 4. Build the macro skeleton
    # ----------------------------------------------------------------------
    #
    # boundary_clip = true means long boundary macro-edges may be split.
    # boundary_clip_factor controls the threshold relative to the adjacent
    # coarse-cell diameter.

    mSkeleton = build_macro_skeleton(
        coarse_model;
        boundary_clip = true,
        boundary_clip_factor = 1.0,
    )

    @test length(mSkeleton.macro_edges) > 0
    @test length(mSkeleton.cell_to_macro_vertices) == length(patch_models)

    # ----------------------------------------------------------------------
    # 5. Write macro edges and macro vertices to VTK for visualization
    # ----------------------------------------------------------------------

    path_macro_edges = projectdir("data", "figures", "hLloyd_5_macro_edges")
    write_vtk(mSkeleton, coarse_model, path_macro_edges)

    path_macro_vertices = projectdir("data", "figures", "hLloyd_5_macro_vertices")
    write_vtk(mSkeleton.cell_to_macro_vertices, coarse_model, path_macro_vertices)

    # ----------------------------------------------------------------------
    # 6. Write the agglomerated model, patch models, and macro skeleton to MAT
    # ----------------------------------------------------------------------
    #
    # The MAT file should contain:
    #
    #   agglomerated_model
    #       parent_model
    #       coarse_model
    #       coarse/fine cell maps
    #       coarse/fine node maps
    #       coarse/fine edge maps
    #
    #   patch_models
    #       local patch meshes
    #       local-to-parent cell/node/edge maps
    #       boundary/interface information
    #
    #   macroSkeleton
    #       macro edges
    #       macro vertices
    #       macro-edge chains in coarse and parent numbering
    #
    #   meta
    #       format/indexing description

    pathmat = projectdir("data", "meshdata", "hLloyd_5_agglomerated.mat")
    write_mesh(pathmat, agglomerated_model, mSkeleton)

    @test isfile(pathmat)

    # ----------------------------------------------------------------------
    # 7. Read the MAT file back and check the exported structure
    # ----------------------------------------------------------------------

    data = matread(pathmat)

    @test haskey(data, "agglomerated_model")
    @test haskey(data, "patch_models")
    @test haskey(data, "macroSkeleton")
    @test haskey(data, "meta")

    agglom_data = data["agglomerated_model"]
    patch_data = data["patch_models"]
    skeleton_data = data["macroSkeleton"]

    # ----------------------------------------------------------------------
    # 8. Check essential agglomerated-model fields
    # ----------------------------------------------------------------------

    @test haskey(agglom_data, "parent_model")
    @test haskey(agglom_data, "coarse_model")

    @test haskey(agglom_data, "coarse_cell_to_parent_cells")
    @test haskey(agglom_data, "parent_cell_to_coarse_cell")

    @test haskey(agglom_data, "coarse_node_to_parent_node")
    @test haskey(agglom_data, "parent_node_to_coarse_node")

    @test haskey(agglom_data, "coarse_edge_to_parent_edge")
    @test haskey(agglom_data, "parent_edge_to_coarse_edge")

    @test haskey(agglom_data, "coarse_elem_parent_nodes")
    @test haskey(agglom_data, "coarse_cell_to_parent_edges")

    # Check that common mesh fields are also written.
    @test haskey(agglom_data["parent_model"], "node")
    @test haskey(agglom_data["parent_model"], "elem")
    @test haskey(agglom_data["parent_model"], "edge")
    @test haskey(agglom_data["parent_model"], "edge_entity")
    @test haskey(agglom_data["parent_model"], "boundary_entities")
    @test haskey(agglom_data["parent_model"], "interior_entities")

    @test haskey(agglom_data["coarse_model"], "node")
    @test haskey(agglom_data["coarse_model"], "elem")
    @test haskey(agglom_data["coarse_model"], "edge")
    @test haskey(agglom_data["coarse_model"], "edge_entity")
    @test haskey(agglom_data["coarse_model"], "boundary_entities")
    @test haskey(agglom_data["coarse_model"], "interior_entities")

    # ----------------------------------------------------------------------
    # 9. Check patch model block
    # ----------------------------------------------------------------------

    @test length(vec(patch_data)) == length(patch_models)

    first_patch = vec(patch_data)[1]

    @test haskey(first_patch, "mesh")
    @test haskey(first_patch, "gridap_restricted_mesh")

    @test haskey(first_patch, "local_cell_to_parent_cell")
    @test haskey(first_patch, "parent_cell_to_local_cell")

    @test haskey(first_patch, "local_node_to_parent_node")
    @test haskey(first_patch, "parent_node_to_local_node")

    @test haskey(first_patch, "local_edge_to_parent_edge")
    @test haskey(first_patch, "parent_edge_to_local_edge")

    @test haskey(first_patch, "boundary_edges_parent")
    @test haskey(first_patch, "boundary_edges_local")
    @test haskey(first_patch, "boundary_nodes_parent")
    @test haskey(first_patch, "boundary_nodes_local")
    @test haskey(first_patch, "boundary_loop_parent")
    @test haskey(first_patch, "boundary_loop_local")

    @test haskey(first_patch, "physical_boundary_edges_parent")
    @test haskey(first_patch, "physical_boundary_edges_local")
    @test haskey(first_patch, "interface_boundary_edges_parent")
    @test haskey(first_patch, "interface_boundary_edges_local")

    @test haskey(first_patch, "diameter")

    # ----------------------------------------------------------------------
    # 10. Check macro-skeleton block
    # ----------------------------------------------------------------------

    @test haskey(skeleton_data, "macro_edge_table")

    @test haskey(skeleton_data, "macro_edge_faces")
    @test haskey(skeleton_data, "macro_edge_coarse_edges")
    @test haskey(skeleton_data, "macro_edge_parent_edges")

    @test haskey(skeleton_data, "macro_edge_coarse_nodes")
    @test haskey(skeleton_data, "macro_edge_parent_nodes")

    @test haskey(skeleton_data, "macro_edge_vertices")
    @test haskey(skeleton_data, "macro_edge_measure")

    @test haskey(skeleton_data, "coarse_edge_to_parent_edge")
    @test haskey(skeleton_data, "parent_edge_to_coarse_edge")

    @test haskey(skeleton_data, "face_to_macro_edge")
    @test haskey(skeleton_data, "coarse_edge_to_macro_edge")

    @test haskey(skeleton_data, "cell_to_macro_edges")
    @test haskey(skeleton_data, "cell_to_macro_vertices")
    @test haskey(skeleton_data, "cell_to_orientations")

    @test haskey(skeleton_data, "macro_vertices")
    @test haskey(skeleton_data, "macro_vertex_parent_nodes")
    @test haskey(skeleton_data, "macro_vertex_coordinates")

    @test haskey(skeleton_data, "num_macro_edges")
    @test haskey(skeleton_data, "num_macro_vertices")

end