using Printf 
using DrWatson 
using Agglomerate 
using Gridap 
using Gridap.Geometry: get_polytopes, get_diameter 


function generate_aggmesh_sequence(meshfile, outdir, figdir, Hvals;
    parallel_recursion = true,
    min_parallel_cells = 350,
    boundary_clip = true,
    boundary_clip_factor = 1.0,
)
    mkpath(outdir)
    mkpath(figdir)

    n_julia_threads = Threads.nthreads()

    println("Mesh file: $meshfile")
    println("Output MAT directory: $outdir")
    println("Output figure directory: $figdir")
    println("H values: $Hvals")
    println("n_threads = $n_julia_threads")
    println("min_parallel_cells = $min_parallel_cells")
    println()

    model = read_mesh(
        meshfile,
        Agglomerate.MATFormat(),
        Agglomerate.Gridaplib(),
    )

    for H in Hvals
        generate_one_H_level(
            model,
            H,
            outdir,
            figdir;
            parallel_recursion = parallel_recursion,
            n_julia_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
            boundary_clip = boundary_clip,
            boundary_clip_factor = boundary_clip_factor,
        )
    end

    println("Done.")
end

function generate_one_H_level(
    model,
    H::Float64,
    outdir::AbstractString,
    figdir::AbstractString;
    parallel_recursion::Bool,
    n_julia_threads::Int,
    min_parallel_cells::Int,
    boundary_clip::Bool,
    boundary_clip_factor::Float64,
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

    coarse_vtk = joinpath(figdir, "hLloyd_6_H_$(Htag)_coarse")
    skel_vtk   = joinpath(figdir, "hLloyd_6_H_$(Htag)_macroSkeleton")
    verts_vtk  = joinpath(figdir, "hLloyd_6_H_$(Htag)_macroVertices")

    writevtk(coarse_model, coarse_vtk)
    write_vtk(mskel, coarse_model, skel_vtk)
    write_vtk(mskel.cell_to_macro_vertices, coarse_model, verts_vtk)

    println("VTK files written:")
    println("  $coarse_vtk")
    println("  $skel_vtk")
    println("  $verts_vtk")

    matfile = joinpath(outdir, "hLloyd_6_H_$(Htag).mat")

    t_write = @elapsed write_mesh(
        matfile,
        agglom,
        mskel;
        compress = true,
    )

    println("MAT file written:")
    println("  $matfile")
    @printf("  write time           = %.6f s\n", t_write)
    println()

    return nothing
end

function main()
    meshfile = projectdir("data", "meshdata", "hLloyd_6.mat")

    outdir = projectdir("data", "agglomerated", "hLloyd_6")
    figdir = projectdir("data", "figures", "hLloyd_6_agglomerated")

    Hvals = [0.75, 0.5, 0.25, 0.125, 0.0625]

    generate_aggmesh_sequence(meshfile, outdir, figdir, Hvals)
end

main()