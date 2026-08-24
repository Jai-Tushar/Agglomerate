using Agglomerate
using DrWatson
using WriteVTK
using Gridap
using NaturalEarth
using GeoGmsh
using Random

using Gridap.Geometry:
    PolytopalGridTopology,
    PolytopalGrid,
    FaceLabeling,
    PolytopalDiscreteModel,
    num_cells

using Gridap.ReferenceFEs:
    Polygon

using Gridap.Fields:
    Point,
    Table


# ============================================================
# Parameters
# ============================================================

# Fine triangular mesh
const TARGET_TRIANGLES = 50_000

# Agglomerated mesh
const TARGET_SUBDOMAINS = 20

# ------------------------------------------------------------
# Geographic boundary simplification
# ------------------------------------------------------------

# Natural Earth:
#   10  -> most detailed
#   50  -> intermediate
#   110 -> least detailed
#
# Use 110 here because we want a clean illustrative USA shape.
const NATURAL_EARTH_SCALE = 110

# Remove short-scale geographic detail.
# Units are metres because simplification is applied after
# projection to EPSG:3857.
const MIN_EDGE_LENGTH = 20_000.0

# Remove sharp zig-zag/spike vertices.
# Larger values mean more aggressive simplification.
const ANGLE_TOL = 20.0

# Rescale resulting USA geometry so its largest
# bounding-box dimension is 100.
const BBOX_SIZE = 100.0

# Initial Gmsh element-size guess on the rescaled domain.
const INITIAL_MESH_SIZE = 0.40


# ============================================================
# Count triangles in a Gmsh mesh
# ============================================================

function count_triangles(mshfile::AbstractString)

    gmsh = GeoGmsh.gmsh
    gmsh.initialize()

    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(mshfile)

        element_types, element_tags, _ =
            gmsh.model.mesh.getElements(2)

        # Gmsh type 2 = 3-node linear triangle
        tri_id = findfirst(==(2), element_types)

        tri_id === nothing &&
            error("No linear triangular elements found in $mshfile")

        return length(element_tags[tri_id])

    finally
        gmsh.finalize()
    end
end


# ============================================================
# Gmsh -> Gridap PolytopalDiscreteModel
# ============================================================

function gmsh_to_polytopal_model(mshfile::AbstractString)

    gmsh = GeoGmsh.gmsh
    gmsh.initialize()

    try
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(mshfile)

        # ----------------------------------------------------
        # Nodes
        # ----------------------------------------------------

        node_tags, xyz, _ =
            gmsh.model.mesh.getNodes()

        xyz = reshape(xyz, 3, :)

        nodes = [
            Point(xyz[1,i], xyz[2,i])
            for i in axes(xyz, 2)
        ]

        # Gmsh node tags are not necessarily consecutive.
        node_to_local = Dict(
            tag => Int32(i)
            for (i, tag) in enumerate(node_tags)
        )

        # ----------------------------------------------------
        # Triangles
        # ----------------------------------------------------

        element_types, _, element_nodes =
            gmsh.model.mesh.getElements(2)

        tri_id = findfirst(==(2), element_types)

        tri_id === nothing &&
            error("No linear triangles found in $mshfile")

        tri_nodes =
            reshape(
                element_nodes[tri_id],
                3,
                :
            )

        elems = [
            Int32[
                node_to_local[tri_nodes[1,K]],
                node_to_local[tri_nodes[2,K]],
                node_to_local[tri_nodes[3,K]],
            ]
            for K in axes(tri_nodes, 2)
        ]

        # ----------------------------------------------------
        # Construct Gridap model
        # ----------------------------------------------------

        polytopes = [
            Polygon(nodes[e])
            for e in elems
        ]

        elems_table = Table(elems)

        topology =
            PolytopalGridTopology(
                nodes,
                elems_table,
                polytopes,
            )

        grid =
            PolytopalGrid(
                nodes,
                elems_table,
                polytopes,
            )

        labels =
            FaceLabeling(topology)

        return PolytopalDiscreteModel(
            grid,
            topology,
            labels,
        )

    finally
        gmsh.finalize()
    end
end


# ============================================================
# Generate approximately 50,000 triangles
# ============================================================

function generate_usa_50k(
    countries,
    meshbase::AbstractString;
    target::Int = TARGET_TRIANGLES,
    reltol::Real = 0.02,
    max_passes::Int = 6,
)

    h = INITIAL_MESH_SIZE

    best_error = typemax(Int)
    best_h     = h
    best_ntri  = 0

    for pass in 1:max_passes

        println()
        println("============================================================")
        println("USA meshing pass $pass")
        println("============================================================")
        println("mesh_size = $h")

        geoms_to_msh(
            countries,
            meshbase;

            select = row ->
                get(row, :NAME, "") ==
                    "United States of America" &&
                row.ring == 1,

            target_crs = "EPSG:3857",

            # ------------------------------------------------
            # Boundary simplification
            #
            # Composition convention:
            #
            #   A ∘ B
            #
            # applies B first, then A.
            #
            # Therefore:
            #   1. AngleFilter removes sharp squiggles/spikes
            #   2. MinEdgeLength removes remaining short detail
            # ------------------------------------------------

            simplify_alg =
                MinEdgeLength(
                    tol = MIN_EDGE_LENGTH
                ) ∘
                AngleFilter(
                    tol = ANGLE_TOL
                ),

            bbox_size = BBOX_SIZE,

            mesh_size = h,

            order = 1,
            recombine = false,

            verbose = false,
        )

        mshfile = meshbase * ".msh"

        ntri =
            count_triangles(mshfile)

        println("# triangles = $ntri")

        err =
            abs(ntri - target)

        if err < best_error
            best_error = err
            best_h     = h
            best_ntri  = ntri
        end

        # Good enough: within 2%
        if err / target <= reltol

            println()
            println("Target reached.")
            println("mesh_size   = $h")
            println("# triangles = $ntri")

            return h, ntri
        end

        # ----------------------------------------------------
        # In 2D:
        #
        #       N ~ h^(-2)
        #
        # so update
        #
        #       h_new = h sqrt(N/N_target)
        # ----------------------------------------------------

        h *= sqrt(
            ntri / target
        )
    end


    # ========================================================
    # Regenerate best mesh found
    # ========================================================

    println()
    println("Regenerating best mesh found...")
    println("mesh_size = $best_h")
    println("previous # triangles = $best_ntri")

    geoms_to_msh(
        countries,
        meshbase;

        select = row ->
            get(row, :NAME, "") ==
                "United States of America" &&
            row.ring == 1,

        target_crs = "EPSG:3857",

        simplify_alg =
            MinEdgeLength(
                tol = MIN_EDGE_LENGTH
            ) ∘
            AngleFilter(
                tol = ANGLE_TOL
            ),

        bbox_size = BBOX_SIZE,

        mesh_size = best_h,

        order = 1,
        recombine = false,

        verbose = false,
    )

    best_ntri =
        count_triangles(
            meshbase * ".msh"
        )

    return best_h, best_ntri
end


# ============================================================
# Agglomerate into approximately 20 subdomains
# ============================================================

function agglomerate_to_target(
    model;
    target::Int = TARGET_SUBDOMAINS,
    max_passes::Int = 14,
)

    diam_Ω =
        get_patch_diameter(model)

    println()
    println("Domain diameter = $diam_Ω")

    # --------------------------------------------------------
    # Search interval for H
    #
    # Smaller H -> more patches
    # Larger H  -> fewer patches
    # --------------------------------------------------------

    Hlow =
        diam_Ω / 40.0

    Hhigh =
        diam_Ω

    best_error =
        typemax(Int)

    best_H =
        0.0

    best_agg =
        nothing

    best_n =
        0

    for pass in 1:max_passes

        # Geometric midpoint since H is a length.
        H =
            sqrt(Hlow * Hhigh)

        # Reproducible k-means partitioning.
        Random.seed!(1234)

        println()
        println("------------------------------------------------------------")
        println("Agglomeration pass $pass")
        println("H = $H")
        println("------------------------------------------------------------")

        agg =
            agglomerate(
                model,
                H;
                parallel_recursion = true,
                min_parallel_cells = 350,
            )

        nsub =
            length(
                agg.patch_models
            )

        println("# subdomains = $nsub")

        err =
            abs(nsub - target)

        if err < best_error

            best_error = err
            best_H     = H
            best_agg   = agg
            best_n     = nsub

        end

        # Exact target
        if nsub == target

            println("Exact target reached.")
            break

        elseif nsub > target

            # Too many patches:
            # increase allowable patch diameter.
            Hlow = H

        else

            # Too few patches:
            # reduce allowable patch diameter.
            Hhigh = H

        end
    end

    println()
    println("============================================================")
    println("Selected agglomeration")
    println("============================================================")
    println("H            = $best_H")
    println("# subdomains = $best_n")

    return best_H, best_agg
end


# ============================================================
# Main
# ============================================================

function main()

    # --------------------------------------------------------
    # Output directories
    # --------------------------------------------------------

    figdir =
        projectdir(
            "data",
            "figures"
        )

    patchdir =
        projectdir(
            "data",
            "figures",
            "patch_models"
        )

    meshdir =
        projectdir(
            "data",
            "meshdata"
        )

    mkpath(figdir)
    mkpath(patchdir)
    mkpath(meshdir)


    # ========================================================
    # 1. Load low-detail Natural Earth USA geometry
    # ========================================================

    println()
    println("============================================================")
    println("Loading low-detail Natural Earth USA geometry")
    println("============================================================")
    println("Natural Earth scale = $NATURAL_EARTH_SCALE")
    println("Minimum edge length = $MIN_EDGE_LENGTH m")
    println("Angle tolerance     = $ANGLE_TOL degrees")

    countries =
        naturalearth(
            "admin_0_countries",
            NATURAL_EARTH_SCALE
        )


    # ========================================================
    # 2. Generate approximately 50k fine triangles
    # ========================================================

    meshbase =
        joinpath(
            meshdir,
            "usa_tri_50k"
        )

    mesh_size, ntri =
        generate_usa_50k(
            countries,
            meshbase;
            target = TARGET_TRIANGLES,
        )

    mshfile =
        meshbase * ".msh"

    println()
    println("============================================================")
    println("Fine USA mesh")
    println("============================================================")
    println("mesh_size   = $mesh_size")
    println("# triangles = $ntri")


    # ========================================================
    # 3. Construct parent Gridap model
    # ========================================================

    println()
    println("Constructing Gridap PolytopalDiscreteModel...")

    model =
        gmsh_to_polytopal_model(
            mshfile
        )

    println(
        "# parent cells = ",
        num_cells(model)
    )


    # ========================================================
    # 4. Write parent triangular mesh
    #
    # data/figures/usa_parent.*
    # ========================================================

    parent_vtk =
        projectdir(
            "data",
            "figures",
            "usa_parent"
        )

    println()
    println("Writing parent model VTK...")

    writevtk(
        model,
        parent_vtk
    )


    # ========================================================
    # 5. Agglomerate into approximately 20 subdomains
    # ========================================================

    H, agg =
        agglomerate_to_target(
            model;
            target = TARGET_SUBDOMAINS,
        )

    coarse_model =
        agg.coarse_model

    patch_models =
        agg.patch_models


    println()
    println("============================================================")
    println("Agglomerated USA mesh")
    println("============================================================")
    println("H              = $H")
    println(
        "# coarse cells = ",
        num_cells(coarse_model)
    )
    println(
        "# patches      = ",
        length(patch_models)
    )


    # ========================================================
    # 6. Write complete agglomerated model
    #
    # data/figures/usa_agglomerated.*
    # ========================================================

    agglomerated_vtk =
        projectdir(
            "data",
            "figures",
            "usa_agglomerated"
        )

    println()
    println("Writing agglomerated model VTK...")

    writevtk(
        coarse_model,
        agglomerated_vtk
    )


    # ========================================================
    # 7. Write individual patch models
    #
    # data/figures/patch_models/patch_model_1.*
    # ...
    # ========================================================

    println()
    println("Writing patch-model VTK files...")

    for (i, patch_model) in enumerate(patch_models)

        pathpatch =
            projectdir(
                "data",
                "figures",
                "patch_models",
                "patch_model_$i"
            )

        writevtk(
            patch_model,
            pathpatch
        )

        println(
            "  patch $i -> $pathpatch"
        )
    end


    # ========================================================
    # Summary
    # ========================================================

    println()
    println("============================================================")
    println("DONE")
    println("============================================================")

    println()
    println("Boundary simplification:")
    println("  Natural Earth scale = $NATURAL_EARTH_SCALE")
    println("  min edge length     = $MIN_EDGE_LENGTH m")
    println("  angle tolerance     = $ANGLE_TOL deg")

    println()
    println("Fine mesh:")
    println("  triangles = $ntri")
    println("  VTK       = $parent_vtk")

    println()
    println("Agglomerated mesh:")
    println("  target     = $TARGET_SUBDOMAINS")
    println("  actual     = $(length(patch_models))")
    println("  H          = $H")
    println("  VTK        = $agglomerated_vtk")

    println()
    println("Patch models:")
    println("  directory = $patchdir")

    println()
end


main()