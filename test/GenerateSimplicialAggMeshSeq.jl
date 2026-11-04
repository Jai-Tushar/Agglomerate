using DrWatson
@quickactivate "Agglomerate"

using Printf
using Agglomerate
using Gridap
using Gridap.Geometry: PolytopalDiscreteModel, get_polytopes, get_diameter
import Metis


function generate_simplicial_parent_model(
    nx::Integer,
    ny::Integer,
)

    domain = (0.0, 1.0, 0.0, 1.0)
    partition = (nx, ny)

    cartesian_model  = CartesianDiscreteModel(domain, partition)
    simplicial_model = simplexify(cartesian_model)

    model = PolytopalDiscreteModel(simplicial_model)

    return model
end


function generate_aggmesh_sequence(
    nx::Integer,
    ny::Integer,
    outdir::AbstractString,
    figdir::AbstractString,
    Hvals;
    alg = Hamerly(),
    parallel_recursion::Bool = true,
    min_parallel_cells::Int = 300,
    compress::Bool = true,
    write_parent::Bool = true,
    write_parent_vtk::Bool = true,
)
    mkpath(outdir)
    mkpath(figdir)

    n_julia_threads = Threads.nthreads()
    n_fine_cells = 2 * nx * ny
    meshname = "Sq_Tri_$(n_fine_cells ÷ 1000)k"

    println("Domain: [0,1] x [0,1]")
    println("Cartesian partition: ($nx, $ny)")
    println("Expected number of triangles: $n_fine_cells")
    println("Mesh name: $meshname")
    println("Output MAT directory: $outdir")
    println("Output figure directory: $figdir")
    println("H values: $Hvals")
    println("n_threads = $n_julia_threads")
    println("parallel_recursion = $parallel_recursion")
    println("min_parallel_cells = $min_parallel_cells")
    println("compress = $compress")
    println()

    t_parent_model = @elapsed model =
        generate_simplicial_parent_model(nx, ny)

    println("Simplicial parent mesh generated.")
    @printf("  generation time       = %.6f s\n", t_parent_model)
    println("  # fine triangles      = $(num_cells(model))")
    println("  # fine vertices       = $(length(model.grid.node_coordinates))")
    @printf("  Cartesian spacing hx  = %.6e\n", 1 / nx)
    @printf("  Cartesian spacing hy  = %.6e\n", 1 / ny)
    @printf("  fine triangle diameter = %.6e\n", hypot(1 / nx, 1 / ny))
    println()

    if write_parent
        parentfile = joinpath(
            outdir,
            "$(meshname)_parent_model.mat",
        )

        t_parent_write = @elapsed Agglomerate.write_parent_model(
            parentfile,
            model;
            compress = compress,
        )

        println("Ragged simplicial parent mesh written once:")
        println("  $parentfile")
        println("  contains: c4n, n4e_data, n4e_ptr")
        @printf("  write time = %.6f s\n", t_parent_write)
        @printf("  file size  = %.3f MB\n", filesize_mb(parentfile))
        println()
    else
        println("Skipping parent mesh MAT export.")
        println()
    end

    if write_parent_vtk
        parent_vtk = joinpath(
            figdir,
            "$(meshname)_parent_model",
        )

        t_parent_vtk = @elapsed writevtk(model, parent_vtk)

        println("Simplicial parent VTK written:")
        println("  $parent_vtk")
        @printf("  write time = %.6f s\n", t_parent_vtk)
        println()
    end

    for H in Hvals
        generate_one_H_level(
            model,
            meshname,
            H,
            outdir,
            figdir;
            alg = alg,
            parallel_recursion = parallel_recursion,
            n_julia_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
            compress = compress,
        )
    end

    println("Done.")

    return nothing
end


function generate_one_H_level(
    model,
    meshname::AbstractString,
    H::Real,
    outdir::AbstractString,
    figdir::AbstractString;
    alg,
    parallel_recursion::Bool,
    n_julia_threads::Int,
    min_parallel_cells::Int,
    compress::Bool,
)
    H > 0 || throw(ArgumentError("H must be positive."))

    Htag = replace(string(H), "." => "p")

    println("============================================================")
    println("H = $H")
    println("============================================================")

    t_agglom = @elapsed agglom = agglomerate(
        model,
        H;
        alg = alg,
        parallel_recursion = parallel_recursion,
        n_threads = n_julia_threads,
        min_parallel_cells = min_parallel_cells,
    )

    coarse_model = agglom.coarse_model
    patch_models = agglom.patch_models

    println("Agglomeration completed.")
    @printf("  time                 = %.6f s\n", t_agglom)
    println("  # fine triangles     = $(num_cells(model))")
    println("  # coarse polytopes   = $(num_cells(coarse_model))")
    println("  # patch models       = $(length(patch_models))")

    t_skel = @elapsed mskel = build_macro_skeleton(
        coarse_model,
    )

    println("MacroSkeleton completed.")
    @printf("  time                 = %.6f s\n", t_skel)
    println("  # macro edges        = $(length(mskel.macro_edges))")

    coarse_polys = get_polytopes(coarse_model)
    coarse_diameters = map(get_diameter, coarse_polys)
    patch_diameters = map(get_patch_diameter, patch_models)

    @printf("  max coarse diameter  = %.6e\n", maximum(coarse_diameters))
    @printf("  min coarse diameter  = %.6e\n", minimum(coarse_diameters))
    @printf("  max patch diameter   = %.6e\n", maximum(patch_diameters))
    @printf("  min patch diameter   = %.6e\n", minimum(patch_diameters))

    coarse_vtk = joinpath(
        figdir,
        "$(meshname)_H_$(Htag)_coarse",
    )

    skel_vtk = joinpath(
        figdir,
        "$(meshname)_H_$(Htag)_macroSkeleton",
    )

    verts_vtk = joinpath(
        figdir,
        "$(meshname)_H_$(Htag)_macroVertices",
    )

    writevtk(coarse_model, coarse_vtk)
    write_vtk(mskel, coarse_model, skel_vtk)
    write_vtk(mskel.cell_to_macro_vertices, coarse_model, verts_vtk)

    println("VTK files written:")
    println("  $coarse_vtk")
    println("  $skel_vtk")
    println("  $verts_vtk")

    matfile = joinpath(
        outdir,
        "$(meshname)_H_$(Htag).mat",
    )

    t_write = @elapsed Agglomerate.write_mesh(
        matfile,
        agglom,
        mskel;
        compress = compress,
        include_parent_model = false,
    )

    println("Ragged agglomerated MAT file written:")
    println("  $matfile")
    println("  agglomerated_model contains:")
    println("    coarse_c4n")
    println("    coarse_n4e_data, coarse_n4e_ptr")
    println("    coarse_cell_to_parent_cells_data")
    println("    coarse_cell_to_parent_cells_ptr")
    println("    parent_cell_to_coarse_cell")
    println("    coarse_node_to_parent_node")
    println("    parent_node_to_coarse_node")
    println("    coarse_elem_parent_nodes_data")
    println("    coarse_elem_parent_nodes_ptr")
    println("  macroSkeleton contains ragged *_data / *_ptr fields")
    @printf("  write time           = %.6f s\n", t_write)
    @printf("  file size            = %.3f MB\n", filesize_mb(matfile))
    println()

    return nothing
end


function filesize_mb(path::AbstractString)
    return stat(path).size / 1024^2
end


function main()
    # 400 × 250 Cartesian cells, each divided into two triangles:
    #
    #   2 × 400 × 250 = 200,000 triangular elements.
    nx = 400
    ny = 250

    outdir = projectdir(
        "data",
        "agglomerated",
        "Sq_Tri_200k",
    )

    figdir = projectdir(
        "data",
        "figures",
        "Sq_Tri_200k_agglomerated",
    )

    Hvals = [
        0.75,
        0.5,
        0.25,
        0.125,
        0.0625
    ]

    generate_aggmesh_sequence(
        nx,
        ny,
        outdir,
        figdir,
        Hvals;
        alg = :metis,
        parallel_recursion = true,
        min_parallel_cells = 350,
        compress = true,
        write_parent = true,
        write_parent_vtk = true,
    )

    return nothing
end


main()