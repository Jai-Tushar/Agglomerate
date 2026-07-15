using Printf
using DrWatson
using Agglomerate
using Gridap
using Gridap.Geometry: get_polytopes, get_diameter

function generate_dual_aggmesh_sequence(
    meshfile,
    outdir,
    figdir,
    Hvals;
    parallel_recursion = true,
    min_parallel_cells = 300,
    boundary_clip = true,
    primal_boundary_clip_factor = 1.0,
    dual_boundary_clip_factor = 1.25,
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

    for (level, H) in enumerate(Hvals)
        generate_one_dual_H_level(
            model,
            meshname,
            H,
            outdir,
            figdir;
            parallel_recursion = parallel_recursion,
            n_julia_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
            boundary_clip = boundary_clip,
            primal_boundary_clip_factor = primal_boundary_clip_factor,
            dual_boundary_clip_factor = dual_boundary_clip_factor,
            compress = compress,
            write_parent = write_parent && level == 1,
        )
    end

    println("Done.")
end


function generate_one_dual_H_level(
    model,
    meshname::AbstractString,
    H::Real,
    outdir::AbstractString,
    figdir::AbstractString;
    parallel_recursion::Bool,
    n_julia_threads::Int,
    min_parallel_cells::Int,
    boundary_clip::Bool,
    primal_boundary_clip_factor::Real,
    dual_boundary_clip_factor::Real,
    compress::Bool,
    write_parent::Bool,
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

    println("Primal agglomeration completed.")
    @printf("  time                 = %.6f s\n", t_agglom)
    println("  # coarse polytopes   = $(num_cells(agglom.coarse_model))")

    t_primal_skel = @elapsed mskel = build_macro_skeleton(
        agglom.coarse_model;
        boundary_clip = boundary_clip,
        boundary_clip_factor = primal_boundary_clip_factor,
    )

    println("Primal MacroSkeleton completed.")
    @printf("  time                 = %.6f s\n", t_primal_skel)
    println("  # macro edges        = $(length(mskel.macro_edges))")

    t_dual = @elapsed dual_agglom = dualize(agglom, mskel)

    println("Dualization completed.")
    @printf("  time                 = %.6f s\n", t_dual)
    println("  # dual coarse cells  = $(num_cells(dual_agglom.coarse_model))")
    println("  # dual patch models  = $(length(dual_agglom.patch_models))")

    t_dual_skel = @elapsed dual_mskel = build_macro_skeleton(
        dual_agglom.coarse_model;
        boundary_clip = boundary_clip,
        boundary_clip_factor = dual_boundary_clip_factor,
    )

    println("Dual MacroSkeleton completed.")
    @printf("  time                 = %.6f s\n", t_dual_skel)
    println("  # dual macro edges   = $(length(dual_mskel.macro_edges))")

    coarse_polys = get_polytopes(dual_agglom.coarse_model)
    coarse_diameters = map(get_diameter, coarse_polys)
    patch_diameters = map(get_patch_diameter, dual_agglom.patch_models)

    @printf("  max coarse diameter  = %.6e\n", maximum(coarse_diameters))
    @printf("  min coarse diameter  = %.6e\n", minimum(coarse_diameters))
    @printf("  max patch diameter   = %.6e\n", maximum(patch_diameters))
    @printf("  min patch diameter   = %.6e\n", minimum(patch_diameters))

    if write_parent
        parentfile = joinpath(outdir, "$(meshname)_dual_parent_model.mat")
        parent_vtk = joinpath(figdir, "$(meshname)_dual_parent")

        t_parent = @elapsed Agglomerate.write_parent_model(
            parentfile,
            dual_agglom.parent_model;
            compress = compress,
        )

        writevtk(dual_agglom.parent_model, parent_vtk)

        println("Dual parent mesh written once:")
        println("  $parentfile")
        @printf("  write time           = %.6f s\n", t_parent)
        @printf("  file size            = %.3f MB\n", filesize_mb(parentfile))
        println("  $parent_vtk")
    end

    coarse_vtk = joinpath(figdir, "$(meshname)_H_$(Htag)_dual_coarse")
    skel_vtk   = joinpath(figdir, "$(meshname)_H_$(Htag)_dual_macroSkeleton")
    verts_vtk  = joinpath(figdir, "$(meshname)_H_$(Htag)_dual_macroVertices")

    writevtk(dual_agglom.coarse_model, coarse_vtk)
    write_vtk(dual_mskel, dual_agglom.coarse_model, skel_vtk)
    write_vtk(
        dual_mskel.cell_to_macro_vertices,
        dual_agglom.coarse_model,
        verts_vtk,
    )

    println("Dual VTK files written:")
    println("  $coarse_vtk")
    println("  $skel_vtk")
    println("  $verts_vtk")

    matfile = joinpath(outdir, "$(meshname)_H_$(Htag)_dual.mat")

    t_write = @elapsed Agglomerate.write_mesh(
        matfile,
        dual_agglom,
        dual_mskel;
        compress = compress,
        include_parent_model = false,
    )

    println("Dual agglomerated MAT file written:")
    println("  $matfile")
    @printf("  write time           = %.6f s\n", t_write)
    @printf("  file size            = %.3f MB\n", filesize_mb(matfile))
    println()

    return nothing
end


function filesize_mb(path::AbstractString)
    return stat(path).size / 1024^2
end


function main()
    meshfile = projectdir("data", "meshdata", "Lshape_hLloyd_7.mat")

    outdir = projectdir("data", "agglomerated", "Lshape_hLloyd_7_dual")
    figdir = projectdir("data", "figures", "Lshape_hLloyd_7_dual_sequence")

    Hvals = [0.5, 0.25, 0.125]

    generate_dual_aggmesh_sequence(
        meshfile,
        outdir,
        figdir,
        Hvals;
        parallel_recursion = true,
        min_parallel_cells = 350,
        boundary_clip = true,
        primal_boundary_clip_factor = 1.0,
        dual_boundary_clip_factor = 1.25,
        compress = true,
        write_parent = true,
    )
end

main()
