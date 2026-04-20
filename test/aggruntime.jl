using Test
using Printf
using Plots
using DrWatson
using Agglomerate
using BenchmarkTools
using Profile
using Gridap.Geometry: get_polytopes, get_diameter
using Gridap

@testset "Agglomeration runtime vs H" begin
    path  = projectdir("data", "meshdata", "hLloyd_6.mat")
    model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

    Hvals = [0.75, 0.5, 0.25, 0.125, 0.0625]

    # One-shot timings
    runtimes_elapsed = Float64[]

    # BenchmarkTools summaries
    runtimes_min    = Float64[]
    runtimes_median = Float64[]
    runtimes_mean   = Float64[]
    memories_mb     = Float64[]
    alloc_counts    = Int[]

    figdir = projectdir("data", "figures", "hLloyd_agg")
    mkpath(figdir)

    # ------------------------------------------------------------
    # Warm-up run to avoid charging JIT compilation to first timing
    # ------------------------------------------------------------
    _ = agglomerate(model, Hvals[1])

    println("\n===== Agglomeration runtime / benchmark test =====")
    println("Mesh file: $path")
    println("Testing H values: $(Hvals)")
    println("VTK output directory: $figdir\n")

    for H in Hvals
        # --------------------------------------------------------
        # One-shot wall clock time
        # --------------------------------------------------------
        t_elapsed = @elapsed agglomerated_model = agglomerate(model, H)
        push!(runtimes_elapsed, t_elapsed)

        coarse_model = agglomerated_model.coarse_model
        patch_models = agglomerated_model.patch_models

        hs = map(get_patch_diameter, patch_models)
        polys = get_polytopes(coarse_model)
        diameters = map(get_diameter, polys)

        # --------------------------------------------------------
        # BenchmarkTools benchmark
        # --------------------------------------------------------
        trial = @benchmark agglomerate($model, $H) samples=20 evals=1

        tmin = minimum(trial).time / 1e9
        tmed = median(trial).time / 1e9
        tavg = BenchmarkTools.mean(trial).time / 1e9
        mem  = minimum(trial).memory / 1024^2
        allocs = minimum(trial).allocs

        push!(runtimes_min, tmin)
        push!(runtimes_median, tmed)
        push!(runtimes_mean, tavg)
        push!(memories_mb, mem)
        push!(alloc_counts, allocs)

        # --------------------------------------------------------
        # Write coarse model
        # --------------------------------------------------------
        vtkpath = joinpath(figdir, "hLloyd_agg_H_$(replace(string(H), "." => "p"))")
        writevtk(coarse_model, vtkpath)

        # --------------------------------------------------------
        # Print summary
        # --------------------------------------------------------
        println("H = $(H)")
        @printf("  @elapsed runtime     = %.6f s\n", t_elapsed)
        @printf("  benchmark min        = %.6f s\n", tmin)
        @printf("  benchmark median     = %.6f s\n", tmed)
        @printf("  benchmark mean       = %.6f s\n", tavg)
        @printf("  memory               = %.3f MB\n", mem)
        println("  allocations          = $(allocs)")
        println("  # coarse polytopes   = $(length(polys))")
        println("  # patch models       = $(length(patch_models))")
        println("  coarse diameters     = $(diameters)")
        println("  patch diameters      = $(hs)")
        println("  vtk written to       = $vtkpath")
        println()

        @test !isempty(polys)
        @test !isempty(patch_models)
    end

    # ------------------------------------------------------------
    # Plot 1: H vs runtime
    # ------------------------------------------------------------
    plt_time = plot(
        Hvals,
        runtimes_elapsed;
        marker = :circle,
        linewidth = 2,
        xlabel = "H",
        ylabel = "Run time (s)",
        title = "Agglomeration runtime vs H for hLloyd",
        label = "@elapsed",
        legend = :topright,
        grid = true,
    )

    plot!(
        plt_time,
        Hvals,
        runtimes_median;
        marker = :square,
        linewidth = 2,
        label = "benchmark median",
    )

    plot!(
        plt_time,
        Hvals,
        runtimes_min;
        marker = :diamond,
        linewidth = 2,
        linestyle = :dash,
        label = "benchmark min",
    )

    # ------------------------------------------------------------
    # Plot 2: H vs memory
    # ------------------------------------------------------------
    plt_mem = plot(
        Hvals,
        memories_mb;
        marker = :utriangle,
        linewidth = 2,
        xlabel = "H",
        ylabel = "Memory (MB)",
        title = "Agglomeration memory vs H for hLloyd",
        label = "minimum memory",
        legend = :topright,
        grid = true,
    )

    # ------------------------------------------------------------
    # Save figures
    # ------------------------------------------------------------
    plotpath_time = joinpath(figdir, "hLloyd_runtime_vs_H.png")
    plotpath_mem  = joinpath(figdir, "hLloyd_memory_vs_H.png")

    savefig(plt_time, plotpath_time)
    savefig(plt_mem,  plotpath_mem)

    println("Saved plots to:")
    println("  $plotpath_time")
    println("  $plotpath_mem\n")

    # ------------------------------------------------------------
    # Profile the slowest H (based on benchmark median)
    # ------------------------------------------------------------
    idx_slowest = argmax(runtimes_median)
    Hslow = Hvals[idx_slowest]

    println("Profiling slowest case based on benchmark median:")
    println("  H = $Hslow")

    # Run a few times inside @profile to collect enough samples
    Profile.clear()
    @profile for _ in 1:2
        agglomerate(model, Hslow)
    end

    profile_txt = joinpath(
        figdir,
        "hLloyd_5_profile_H_$(replace(string(Hslow), "." => "p")).txt",
    )

    open(profile_txt, "w") do io
        redirect_stdout(io) do
            println("Profile report for agglomerate(model, H = $Hslow)")
            println("Repeated 5 times inside @profile\n")

            println("===== TREE VIEW =====")
            Profile.print()

            println("\n===== FLAT VIEW (sorted by count) =====")
            Profile.print(format = :flat, sortedby = :count)
        end
    end

    println("Saved profile report to:")
    println("  $profile_txt\n")

    @test length(runtimes_elapsed) == length(Hvals)
    @test length(runtimes_median) == length(Hvals)
    @test length(memories_mb) == length(Hvals)
end