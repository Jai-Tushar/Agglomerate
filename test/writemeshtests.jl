###################################################################################
#   Minimal ragged write_mesh test
#
#   Current storage convention:
#
#       Parent mesh MAT file:
#
#           c4n
#           n4e_data
#           n4e_ptr
#
#       Per-H agglomerated MAT file:
#
#           agglomerated_model
#           macroSkeleton
#
#   Variable-length lists are stored as compressed ragged arrays:
#
#       name_data
#       name_ptr
#
#   The logical item i is:
#
#       name_data[name_ptr[i] : name_ptr[i+1]-1]
#
#   In MATLAB:
#
#       item_i = name_data(name_ptr(i):name_ptr(i+1)-1);
#
#   The per-H file does NOT store:
#
#       meta
#       patch_models
#       parent_model
#       coarse_model
#       expanded Gridap topology
#       Gridap parent-edge maps
#       derived counts such as num_nodes, num_cells, dim
#
###################################################################################

using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap
using Test

# ------------------------------------------------------------------
# Helpers for ragged arrays
# ------------------------------------------------------------------

asvec(x) = vec(x)

function ragged_num_items(ptr)
    return length(asvec(ptr)) - 1
end

function ragged_item(data, ptr, i::Integer)
    data_v = asvec(data)
    ptr_v = Int.(asvec(ptr))

    first = ptr_v[Int(i)]
    last = ptr_v[Int(i) + 1] - 1

    return data_v[first:last]
end

function check_ragged(data, ptr, nitems_expected::Integer)
    data_v = asvec(data)
    ptr_v = Int.(asvec(ptr))

    @test length(ptr_v) == nitems_expected + 1
    @test ptr_v[1] == 1
    @test all(diff(ptr_v) .>= 0)
    @test ptr_v[end] == length(data_v) + 1

    return data_v, ptr_v
end


# ------------------------------------------------------------------
# 1. Read the fine Gridap model from a MAT mesh file
# ------------------------------------------------------------------

meshfile = projectdir("data", "meshdata", "hLloyd_5.mat")
model = read_mesh(meshfile, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

nparent_cells = num_cells(model)
nparent_nodes = length(model.grid.node_coordinates)
parent_dim = num_dims(model)

# ------------------------------------------------------------------
# 2. Agglomerate the fine mesh
# ------------------------------------------------------------------

H = 0.25
agglom = agglomerate(model, H)

coarse_model = agglom.coarse_model
partition = agglom.partition

ncoarse_cells = num_cells(coarse_model)
ncoarse_nodes = length(coarse_model.grid.node_coordinates)
coarse_dim = num_dims(coarse_model)

@test length(partition) > 0
@test ncoarse_cells == length(partition)

# ------------------------------------------------------------------
# 3. Write coarse/agglomerated model to VTK for visual inspection
# ------------------------------------------------------------------

vtk_coarse_file = projectdir("data", "figures", "hLloyd_5_agg")
mkpath(dirname(vtk_coarse_file))
writevtk(coarse_model, vtk_coarse_file)

# ------------------------------------------------------------------
# 4. Build the macro skeleton
# ------------------------------------------------------------------

mskel = build_macro_skeleton(
    coarse_model;
    boundary_clip = true,
)

@test length(mskel.macro_edges) > 0
@test length(mskel.cell_to_macro_vertices) == length(partition)

nmacro_edges = length(mskel.macro_edges)

# ------------------------------------------------------------------
# 5. Write macro skeleton VTK files for visual inspection
# ------------------------------------------------------------------

vtk_macro_edges_file = projectdir("data", "figures", "hLloyd_5_macro_edges")
write_vtk(mskel, coarse_model, vtk_macro_edges_file)

vtk_macro_vertices_file = projectdir("data", "figures", "hLloyd_5_macro_vertices")
write_vtk(mskel.cell_to_macro_vertices, coarse_model, vtk_macro_vertices_file)

# ------------------------------------------------------------------
# 6. Write compact parent mesh separately
# ------------------------------------------------------------------
#
# The new write_parent_model writes exactly:
#
#   c4n
#   n4e_data
#   n4e_ptr
#
# No n4e cell array is written.

parent_matfile = projectdir("data", "agglomerated", "hLloyd_5_parent_model.mat")
mkpath(dirname(parent_matfile))
write_parent_model(parent_matfile, model)

@test isfile(parent_matfile)

parent_data = matread(parent_matfile)

@test haskey(parent_data, "c4n")
@test haskey(parent_data, "n4e_data")
@test haskey(parent_data, "n4e_ptr")

# Parent file should not contain old wrapper/meta/aliases/cell-array fields.
@test !haskey(parent_data, "parent_model")
@test !haskey(parent_data, "meta")
@test !haskey(parent_data, "node")
@test !haskey(parent_data, "elem")
@test !haskey(parent_data, "n4e")
@test !haskey(parent_data, "dim")
@test !haskey(parent_data, "num_nodes")
@test !haskey(parent_data, "num_cells")
@test !haskey(parent_data, "description")

# Parent file should not contain expanded Gridap topology.
@test !haskey(parent_data, "edge")
@test !haskey(parent_data, "cell_to_edges")
@test !haskey(parent_data, "edge_to_cells")
@test !haskey(parent_data, "edge_entity")
@test !haskey(parent_data, "boundary_entities")
@test !haskey(parent_data, "interior_entities")

@test size(parent_data["c4n"], 1) == nparent_nodes
@test size(parent_data["c4n"], 2) == parent_dim

check_ragged(parent_data["n4e_data"], parent_data["n4e_ptr"], nparent_cells)

# Every parent cell should have at least 3 nodes in 2D,
# and all node ids should be valid parent-node ids.
for K in 1:nparent_cells
    nodes_K = ragged_item(parent_data["n4e_data"], parent_data["n4e_ptr"], K)

    @test length(nodes_K) >= 3
    @test all(nodes_K .>= 1)
    @test all(nodes_K .<= nparent_nodes)
end

# ------------------------------------------------------------------
# 7. Write the minimal agglomerated MAT file
# ------------------------------------------------------------------

agglom_matfile = projectdir("data", "agglomerated", "hLloyd_5_agglomerated.mat")

write_mesh(
    agglom_matfile,
    agglom,
    mskel;
    include_parent_model = false,
)

@test isfile(agglom_matfile)

# ------------------------------------------------------------------
# 8. Read the MAT file back and check top-level blocks
# ------------------------------------------------------------------

data = matread(agglom_matfile)

@test haskey(data, "agglomerated_model")
@test haskey(data, "macroSkeleton")

# No metadata and no patch models.
@test !haskey(data, "meta")
@test !haskey(data, "patch_models")

ag_data = data["agglomerated_model"]
skel_data = data["macroSkeleton"]

# ------------------------------------------------------------------
# 9. Check minimal agglomerated-model fields
# ------------------------------------------------------------------

@test haskey(ag_data, "coarse_c4n")
@test haskey(ag_data, "coarse_n4e_data")
@test haskey(ag_data, "coarse_n4e_ptr")

@test haskey(ag_data, "coarse_cell_to_parent_cells_data")
@test haskey(ag_data, "coarse_cell_to_parent_cells_ptr")

@test haskey(ag_data, "parent_cell_to_coarse_cell")

@test haskey(ag_data, "coarse_node_to_parent_node")
@test haskey(ag_data, "parent_node_to_coarse_node")

@test haskey(ag_data, "coarse_elem_parent_nodes_data")
@test haskey(ag_data, "coarse_elem_parent_nodes_ptr")

# These were removed by design.
@test !haskey(ag_data, "coarse_model")
@test !haskey(ag_data, "parent_model")
@test !haskey(ag_data, "parent_c4n")
@test !haskey(ag_data, "parent_n4e")
@test !haskey(ag_data, "parent_n4e_data")
@test !haskey(ag_data, "parent_n4e_ptr")

@test !haskey(ag_data, "coarse_n4e")
@test !haskey(ag_data, "coarse_cell_to_parent_cells")
@test !haskey(ag_data, "coarse_elem_parent_nodes")

@test !haskey(ag_data, "num_parent_cells")
@test !haskey(ag_data, "num_parent_nodes")
@test !haskey(ag_data, "num_coarse_cells")
@test !haskey(ag_data, "num_coarse_nodes")

@test !haskey(ag_data, "contains_parent_model")
@test !haskey(ag_data, "contains_parent_edge_maps")

# Gridap parent-edge maps should not be stored.
@test !haskey(ag_data, "coarse_edge_to_parent_edge")
@test !haskey(ag_data, "parent_edge_to_coarse_edge")
@test !haskey(ag_data, "coarse_cell_to_parent_edges")

# ------------------------------------------------------------------
# 10. Check basic size consistency of agglomerated-model data
# ------------------------------------------------------------------

@test size(ag_data["coarse_c4n"], 1) == ncoarse_nodes
@test size(ag_data["coarse_c4n"], 2) == coarse_dim

check_ragged(
    ag_data["coarse_n4e_data"],
    ag_data["coarse_n4e_ptr"],
    ncoarse_cells,
)

check_ragged(
    ag_data["coarse_cell_to_parent_cells_data"],
    ag_data["coarse_cell_to_parent_cells_ptr"],
    ncoarse_cells,
)

check_ragged(
    ag_data["coarse_elem_parent_nodes_data"],
    ag_data["coarse_elem_parent_nodes_ptr"],
    ncoarse_cells,
)

@test length(asvec(ag_data["parent_cell_to_coarse_cell"])) == nparent_cells
@test length(asvec(ag_data["coarse_node_to_parent_node"])) == ncoarse_nodes
@test length(asvec(ag_data["parent_node_to_coarse_node"])) == nparent_nodes

# Every coarse cell should have at least 3 coarse nodes.
for D in 1:ncoarse_cells
    nodes_D = ragged_item(
        ag_data["coarse_n4e_data"],
        ag_data["coarse_n4e_ptr"],
        D,
    )

    @test length(nodes_D) >= 3
    @test all(nodes_D .>= 1)
    @test all(nodes_D .<= ncoarse_nodes)
end

# Every coarse cell should contain at least one parent cell.
for D in 1:ncoarse_cells
    parent_cells_D = ragged_item(
        ag_data["coarse_cell_to_parent_cells_data"],
        ag_data["coarse_cell_to_parent_cells_ptr"],
        D,
    )

    @test length(parent_cells_D) > 0
    @test all(parent_cells_D .>= 1)
    @test all(parent_cells_D .<= nparent_cells)
end

# Every coarse cell boundary loop should have at least three parent nodes.
for D in 1:ncoarse_cells
    bd_nodes_D = ragged_item(
        ag_data["coarse_elem_parent_nodes_data"],
        ag_data["coarse_elem_parent_nodes_ptr"],
        D,
    )

    @test length(bd_nodes_D) >= 3
    @test all(bd_nodes_D .>= 1)
    @test all(bd_nodes_D .<= nparent_nodes)
end

# parent_cell_to_coarse_cell should use valid coarse-cell ids.
parent_to_coarse = asvec(ag_data["parent_cell_to_coarse_cell"])

@test all(parent_to_coarse .>= 1)
@test all(parent_to_coarse .<= ncoarse_cells)

# parent_node_to_coarse_node uses zero as sentinel.
parent_node_to_coarse_node = asvec(ag_data["parent_node_to_coarse_node"])

@test all(parent_node_to_coarse_node .>= 0)
@test all(parent_node_to_coarse_node .<= ncoarse_nodes)

# coarse_node_to_parent_node should use valid parent-node ids.
coarse_node_to_parent_node = asvec(ag_data["coarse_node_to_parent_node"])

@test all(coarse_node_to_parent_node .>= 1)
@test all(coarse_node_to_parent_node .<= nparent_nodes)

# ------------------------------------------------------------------
# 11. Check minimal macro-skeleton fields
# ------------------------------------------------------------------

@test haskey(skel_data, "macro_edge_table")

@test haskey(skel_data, "macro_edge_coarse_nodes_data")
@test haskey(skel_data, "macro_edge_coarse_nodes_ptr")

@test haskey(skel_data, "macro_edge_parent_nodes_data")
@test haskey(skel_data, "macro_edge_parent_nodes_ptr")

@test haskey(skel_data, "macro_edge_vertices_data")
@test haskey(skel_data, "macro_edge_vertices_ptr")

@test haskey(skel_data, "macro_edge_measure")

@test haskey(skel_data, "cell_to_macro_edges_data")
@test haskey(skel_data, "cell_to_macro_edges_ptr")

@test haskey(skel_data, "cell_to_macro_vertices_data")
@test haskey(skel_data, "cell_to_macro_vertices_ptr")

@test haskey(skel_data, "cell_to_orientations_data")
@test haskey(skel_data, "cell_to_orientations_ptr")

@test haskey(skel_data, "macro_vertices")
@test haskey(skel_data, "macro_vertex_parent_nodes")
@test haskey(skel_data, "macro_vertex_coordinates")

# Removed by design.
@test !haskey(skel_data, "num_macro_edges")
@test !haskey(skel_data, "num_macro_vertices")
@test !haskey(skel_data, "contains_parent_edge_maps")

# Old cell-array / edge-numbering-dependent fields should not exist.
@test !haskey(skel_data, "macro_edge_coarse_nodes")
@test !haskey(skel_data, "macro_edge_parent_nodes")
@test !haskey(skel_data, "macro_edge_vertices")

@test !haskey(skel_data, "cell_to_macro_edges")
@test !haskey(skel_data, "cell_to_macro_vertices")
@test !haskey(skel_data, "cell_to_orientations")

@test !haskey(skel_data, "macro_edge_faces")
@test !haskey(skel_data, "macro_edge_coarse_edges")
@test !haskey(skel_data, "macro_edge_parent_edges")
@test !haskey(skel_data, "coarse_edge_to_parent_edge")
@test !haskey(skel_data, "parent_edge_to_coarse_edge")
@test !haskey(skel_data, "face_to_macro_edge")
@test !haskey(skel_data, "coarse_edge_to_macro_edge")

# ------------------------------------------------------------------
# 12. Check macro-skeleton size consistency
# ------------------------------------------------------------------

macro_vertices = asvec(skel_data["macro_vertices"])
nmacro_vertices = length(macro_vertices)

@test nmacro_edges > 0
@test nmacro_vertices > 0

@test size(skel_data["macro_edge_table"], 1) == nmacro_edges
@test size(skel_data["macro_edge_table"], 2) == 7

@test length(asvec(skel_data["macro_edge_measure"])) == nmacro_edges

check_ragged(
    skel_data["macro_edge_coarse_nodes_data"],
    skel_data["macro_edge_coarse_nodes_ptr"],
    nmacro_edges,
)

check_ragged(
    skel_data["macro_edge_parent_nodes_data"],
    skel_data["macro_edge_parent_nodes_ptr"],
    nmacro_edges,
)

check_ragged(
    skel_data["macro_edge_vertices_data"],
    skel_data["macro_edge_vertices_ptr"],
    nmacro_edges,
)

check_ragged(
    skel_data["cell_to_macro_edges_data"],
    skel_data["cell_to_macro_edges_ptr"],
    ncoarse_cells,
)

check_ragged(
    skel_data["cell_to_macro_vertices_data"],
    skel_data["cell_to_macro_vertices_ptr"],
    ncoarse_cells,
)

check_ragged(
    skel_data["cell_to_orientations_data"],
    skel_data["cell_to_orientations_ptr"],
    ncoarse_cells,
)

@test length(asvec(skel_data["macro_vertex_parent_nodes"])) == nmacro_vertices
@test size(skel_data["macro_vertex_coordinates"], 1) == nmacro_vertices
@test size(skel_data["macro_vertex_coordinates"], 2) == coarse_dim

# Every macro edge should have at least two coarse nodes and two parent nodes.
for m in 1:nmacro_edges
    coarse_nodes_m = ragged_item(
        skel_data["macro_edge_coarse_nodes_data"],
        skel_data["macro_edge_coarse_nodes_ptr"],
        m,
    )

    parent_nodes_m = ragged_item(
        skel_data["macro_edge_parent_nodes_data"],
        skel_data["macro_edge_parent_nodes_ptr"],
        m,
    )

    @test length(coarse_nodes_m) >= 2
    @test length(parent_nodes_m) >= 2
    @test length(coarse_nodes_m) == length(parent_nodes_m)

    @test all(coarse_nodes_m .>= 1)
    @test all(coarse_nodes_m .<= ncoarse_nodes)

    @test all(parent_nodes_m .>= 1)
    @test all(parent_nodes_m .<= nparent_nodes)
end

# Macro-edge ids in cell_to_macro_edges should be valid.
for D in 1:ncoarse_cells
    macro_edges_D = ragged_item(
        skel_data["cell_to_macro_edges_data"],
        skel_data["cell_to_macro_edges_ptr"],
        D,
    )

    @test length(macro_edges_D) > 0
    @test all(macro_edges_D .>= 1)
    @test all(macro_edges_D .<= nmacro_edges)
end

# Macro-vertex ids are coarse-node ids, so they should be valid coarse-node ids.
@test all(macro_vertices .>= 1)
@test all(macro_vertices .<= ncoarse_nodes)

macro_vertex_parent_nodes = asvec(skel_data["macro_vertex_parent_nodes"])

@test all(macro_vertex_parent_nodes .>= 1)
@test all(macro_vertex_parent_nodes .<= nparent_nodes)

# Cell-to-macro-vertices should contain valid coarse-node ids.
for D in 1:ncoarse_cells
    macro_vertices_D = ragged_item(
        skel_data["cell_to_macro_vertices_data"],
        skel_data["cell_to_macro_vertices_ptr"],
        D,
    )

    @test length(macro_vertices_D) > 0
    @test all(macro_vertices_D .>= 1)
    @test all(macro_vertices_D .<= ncoarse_nodes)
end

# Orientations should be signs.
for D in 1:ncoarse_cells
    orientations_D = ragged_item(
        skel_data["cell_to_orientations_data"],
        skel_data["cell_to_orientations_ptr"],
        D,
    )

    @test all(abs.(orientations_D) .== 1)
end

# ------------------------------------------------------------------
# Check the write_mesh method that builds the macro skeleton itself
# ------------------------------------------------------------------

auto_matfile = projectdir("data", "agglomerated", "hLloyd_5_auto_skeleton.mat")

write_mesh(auto_matfile, agglom; boundary_clip = true)

@test isfile(auto_matfile)

auto_data = matread(auto_matfile)

@test auto_data["macroSkeleton"]["macro_edge_table"] == skel_data["macro_edge_table"]
