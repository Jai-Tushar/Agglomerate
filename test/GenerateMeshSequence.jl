using Printf
using DrWatson
using Agglomerate
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

function generate_aggmesh_sequence(
    meshfile,
    outdir,
    figdir,
    Hvals;
    parallel_recursion = true,
    min_parallel_cells = 300,
    boundary_clip = true,
    boundary_clip_factor = 1.0,
    compress = true,
    write_parent = true,
)
    mkpath(outdir)
    mkpath(figdir)

    n_julia_threads = Threads.nthreads()
    meshname = splitext(basename(meshfile))[1]

    println("Mesh file: $meshfile")
    println("Mesh name: $meshname")
    println("Output MAT directory: $outdir")
    println("Output figure directory: $figdir")
    println("H values: $Hvals")
    println("n_threads = $n_julia_threads")
    println("parallel_recursion = $parallel_recursion")
    println("min_parallel_cells = $min_parallel_cells")
    println("compress = $compress")
    println()

    model = read_mesh(
        meshfile,
        Agglomerate.MATFormat(),
        Agglomerate.Gridaplib(),
    )

    if write_parent
        parentfile = joinpath(outdir, "$(meshname)_parent_model.mat")

        t_parent = @elapsed Agglomerate.write_parent_model(
            parentfile,
            model;
            compress = compress,
        )

        println("Ragged parent mesh written once:")
        println("  $parentfile")
        println("  contains: c4n, n4e_data, n4e_ptr")
        @printf("  write time = %.6f s\n", t_parent)
        @printf("  file size  = %.3f MB\n", filesize_mb(parentfile))
        println()
    else
        println("Skipping parent mesh export.")
        println("MATLAB should use the original mesh file or another parent mesh file:")
        println("  $meshfile")
        println()
    end

    for H in Hvals
        generate_one_H_level(
            model,
            meshname,
            H,
            outdir,
            figdir;
            parallel_recursion = parallel_recursion,
            n_julia_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
            boundary_clip = boundary_clip,
            boundary_clip_factor = boundary_clip_factor,
            compress = compress,
        )
    end

    println("Done.")
end


function generate_one_H_level(
    model,
    meshname::AbstractString,
    H::Real,
    outdir::AbstractString,
    figdir::AbstractString;
    parallel_recursion::Bool,
    n_julia_threads::Int,
    min_parallel_cells::Int,
    boundary_clip::Bool,
    boundary_clip_factor::Real,
    compress::Bool,
)
    Htag = replace(string(H), "." => "p")

    println("============================================================")
    println("H = $H")
    println("============================================================")

    t_agglom = @elapsed agglom = agglomerate(
        model,
        H;
        parallel_recursion = parallel_recursion,
        n_threads = n_julia_threads,
        min_parallel_cells = min_parallel_cells,
    )

    coarse_model = agglom.coarse_model
    patch_models = agglom.patch_models

    println("Agglomeration completed.")
    @printf("  time                 = %.6f s\n", t_agglom)
    println("  # coarse polytopes   = $(num_cells(coarse_model))")
    println("  # patch models       = $(length(patch_models))")

    t_skel = @elapsed mskel = build_macro_skeleton(
        coarse_model;
        boundary_clip = boundary_clip,
        boundary_clip_factor = boundary_clip_factor,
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

    coarse_vtk = joinpath(figdir, "$(meshname)_H_$(Htag)_coarse")
    skel_vtk   = joinpath(figdir, "$(meshname)_H_$(Htag)_macroSkeleton")
    verts_vtk  = joinpath(figdir, "$(meshname)_H_$(Htag)_macroVertices")

    writevtk(coarse_model, coarse_vtk)
    write_vtk(mskel, coarse_model, skel_vtk)
    write_vtk(mskel.cell_to_macro_vertices, coarse_model, verts_vtk)

    println("VTK files written:")
    println("  $coarse_vtk")
    println("  $skel_vtk")
    println("  $verts_vtk")

    matfile = joinpath(outdir, "$(meshname)_H_$(Htag).mat")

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
    println("    coarse_cell_to_parent_cells_data, coarse_cell_to_parent_cells_ptr")
    println("    parent_cell_to_coarse_cell")
    println("    coarse_node_to_parent_node, parent_node_to_coarse_node")
    println("    coarse_elem_parent_nodes_data, coarse_elem_parent_nodes_ptr")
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
    meshfile = projectdir("data", "meshdata", "Sq_Lloyd10_100k.mat")

    outdir = projectdir("data", "agglomerated", "Sq_Lloyd10_100k")
    figdir = projectdir("data", "figures", "Sq_Lloyd10_100k_agglomerated")

    Hvals = [0.75, 0.5, 0.25, 0.125, 0.0625]

    generate_aggmesh_sequence(
        meshfile,
        outdir,
        figdir,
        Hvals;
        parallel_recursion = true,
        min_parallel_cells = 350,
        boundary_clip = true,
        boundary_clip_factor = 1.0,
        compress = true,
        write_parent = true,
    )
end

main()