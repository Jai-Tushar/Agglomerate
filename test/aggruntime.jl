using Test
using Printf
using Plots
using DrWatson
using Agglomerate
using BenchmarkTools
using Profile
using Gridap.Geometry: get_polytopes, get_diameter
using Gridap

println("Julia threads = ", Threads.nthreads())

@testset "Agglomeration runtime vs H" begin
    path  = projectdir("data", "meshdata", "hLloyd_6.mat")
    model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())

    # Hvals = [0.75, 0.5, 0.25, 0.125, 0.0625]
    Hvals = [0.75, 0.5, 0.25, 0.125]

    # Number of BenchmarkTools samples.
    nsamples = 3

    # Number of Julia threads available in this run.
    n_julia_threads = Threads.nthreads()

    # Recursive task-spawning cutoff.
    # A recursive split is spawned only if the current patch has at least
    # this many fine cells.
    min_parallel_cells = 500

    # ------------------------------------------------------------
    # Serial BenchmarkTools summaries
    # ------------------------------------------------------------
    serial_min       = Float64[]
    serial_median    = Float64[]
    serial_mean      = Float64[]
    serial_memory_mb = Float64[]
    serial_allocs    = Int[]

    # ------------------------------------------------------------
    # Threaded BenchmarkTools summaries
    # threaded = recursive threading + k-means threading via thread budget
    # ------------------------------------------------------------
    threaded_min       = Float64[]
    threaded_median    = Float64[]
    threaded_mean      = Float64[]
    threaded_memory_mb = Float64[]
    threaded_allocs    = Int[]

    # ------------------------------------------------------------
    # Speedup = serial median time / threaded median time
    # ------------------------------------------------------------
    speedups = Float64[]

    figdir = projectdir("data", "figures", "hLloyd_agg")
    mkpath(figdir)

    # ------------------------------------------------------------
    # Warm-up runs to avoid charging JIT compilation to first timing
    # ------------------------------------------------------------
    _ = agglomerate(model, Hvals[1]; n_threads = 1)

    _ = agglomerate(
        model,
        Hvals[1];
        parallel_recursion = true,
        n_threads = n_julia_threads,
        min_parallel_cells = min_parallel_cells,
    )

    println("\n===== Agglomeration runtime / benchmark test =====")
    println("Mesh file: $path")
    println("Testing H values: $(Hvals)")
    println("Benchmark samples per case: $nsamples")
    println("Serial benchmark:")
    println("  n_threads = 1")
    println("Threaded benchmark:")
    println("  parallel_recursion = true")
    println("  root n_threads     = $n_julia_threads")
    println("  min_parallel_cells = $min_parallel_cells")
    println("VTK output directory: $figdir\n")

    for H in Hvals
        # --------------------------------------------------------
        # One-shot threaded run, mainly for getting output objects
        # and writing VTK. The actual comparison uses BenchmarkTools.
        # --------------------------------------------------------
        t_elapsed_threaded = @elapsed agglomerated_model = agglomerate(
            model,
            H;
            parallel_recursion = true,
            n_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
        )

        coarse_model = agglomerated_model.coarse_model
        patch_models = agglomerated_model.patch_models

        hs = map(get_patch_diameter, patch_models)
        polys = get_polytopes(coarse_model)
        diameters = map(get_diameter, polys)

        # --------------------------------------------------------
        # Mode A: serial baseline
        # --------------------------------------------------------
        GC.gc()
        trial_serial = @benchmark agglomerate(
            $model,
            $H;
            n_threads = 1,
        ) samples = nsamples evals = 1

        # --------------------------------------------------------
        # Mode B: threaded
        # parallel_recursion = true
        # n_threads is used as a thread budget and split recursively
        # --------------------------------------------------------
        GC.gc()
        trial_threaded = @benchmark agglomerate(
            $model,
            $H;
            parallel_recursion = true,
            n_threads = $n_julia_threads,
            min_parallel_cells = $min_parallel_cells,
        ) samples = nsamples evals = 1

        # --------------------------------------------------------
        # Extract serial statistics
        # --------------------------------------------------------
        tmin_serial = minimum(trial_serial).time / 1e9
        tmed_serial = median(trial_serial).time / 1e9
        tavg_serial = BenchmarkTools.mean(trial_serial).time / 1e9
        mem_serial  = minimum(trial_serial).memory / 1024^2
        allocs_serial = minimum(trial_serial).allocs

        # --------------------------------------------------------
        # Extract threaded statistics
        # --------------------------------------------------------
        tmin_threaded = minimum(trial_threaded).time / 1e9
        tmed_threaded = median(trial_threaded).time / 1e9
        tavg_threaded = BenchmarkTools.mean(trial_threaded).time / 1e9
        mem_threaded  = minimum(trial_threaded).memory / 1024^2
        allocs_threaded = minimum(trial_threaded).allocs

        # --------------------------------------------------------
        # Speedup relative to serial baseline
        # --------------------------------------------------------
        speedup = tmed_serial / tmed_threaded

        push!(serial_min, tmin_serial)
        push!(serial_median, tmed_serial)
        push!(serial_mean, tavg_serial)
        push!(serial_memory_mb, mem_serial)
        push!(serial_allocs, allocs_serial)

        push!(threaded_min, tmin_threaded)
        push!(threaded_median, tmed_threaded)
        push!(threaded_mean, tavg_threaded)
        push!(threaded_memory_mb, mem_threaded)
        push!(threaded_allocs, allocs_threaded)

        push!(speedups, speedup)

        # --------------------------------------------------------
        # Write coarse model from the one-shot threaded run
        # --------------------------------------------------------
        vtkpath = joinpath(figdir, "hLloyd_agg_H_$(replace(string(H), "." => "p"))")
        writevtk(coarse_model, vtkpath)

        # --------------------------------------------------------
        # Print summary
        # --------------------------------------------------------
        println("H = $(H)")
        @printf("  threaded @elapsed one-shot = %.6f s\n", t_elapsed_threaded)

        println("  --- serial baseline ---")
        @printf("  serial min                 = %.6f s\n", tmin_serial)
        @printf("  serial median              = %.6f s\n", tmed_serial)
        @printf("  serial mean                = %.6f s\n", tavg_serial)
        @printf("  serial memory              = %.3f MB\n", mem_serial)
        println("  serial allocations         = $(allocs_serial)")

        println("  --- threaded ---")
        @printf("  threaded min               = %.6f s\n", tmin_threaded)
        @printf("  threaded median            = %.6f s\n", tmed_threaded)
        @printf("  threaded mean              = %.6f s\n", tavg_threaded)
        @printf("  threaded memory            = %.3f MB\n", mem_threaded)
        println("  threaded allocations       = $(allocs_threaded)")
        @printf("  threaded speedup           = %.2fx\n", speedup)

        println("  # coarse polytopes         = $(length(polys))")
        println("  # patch models             = $(length(patch_models))")
        println("  coarse diameters           = $(diameters)")
        println("  patch diameters            = $(hs)")
        println("  vtk written to             = $vtkpath")
        println()

        @test !isempty(polys)
        @test !isempty(patch_models)
    end

    # ------------------------------------------------------------
    # Plot 1: H vs runtime, serial vs threaded
    # ------------------------------------------------------------
    plt_time = plot(
        Hvals,
        serial_median;
        marker = :circle,
        linewidth = 2,
        xlabel = "H",
        ylabel = "Run time (s)",
        title = "Agglomeration runtime: serial vs threaded",
        label = "serial median",
        legend = :topright,
        grid = true,
    )

    plot!(
        plt_time,
        Hvals,
        threaded_median;
        marker = :square,
        linewidth = 2,
        label = "threaded median",
    )

    # ------------------------------------------------------------
    # Plot 2: H vs speedup
    # ------------------------------------------------------------
    plt_speedup = plot(
        Hvals,
        speedups;
        marker = :diamond,
        linewidth = 2,
        xlabel = "H",
        ylabel = "speedup = serial / threaded",
        title = "Agglomeration threaded speedup",
        label = "threaded speedup",
        legend = :topright,
        grid = true,
    )

    hline!(
        plt_speedup,
        [1.0];
        linestyle = :dash,
        label = "no speedup",
    )

    # ------------------------------------------------------------
    # Plot 3: H vs memory, serial vs threaded
    # ------------------------------------------------------------
    plt_mem = plot(
        Hvals,
        serial_memory_mb;
        marker = :circle,
        linewidth = 2,
        xlabel = "H",
        ylabel = "Memory (MB)",
        title = "Agglomeration memory: serial vs threaded",
        label = "serial",
        legend = :topright,
        grid = true,
    )

    plot!(
        plt_mem,
        Hvals,
        threaded_memory_mb;
        marker = :square,
        linewidth = 2,
        label = "threaded",
    )

    # ------------------------------------------------------------
    # Save figures
    # ------------------------------------------------------------
    plotpath_time    = joinpath(figdir, "hLloyd_runtime_serial_vs_threaded.png")
    plotpath_speedup = joinpath(figdir, "hLloyd_speedup_serial_vs_threaded.png")
    plotpath_mem     = joinpath(figdir, "hLloyd_memory_serial_vs_threaded.png")

    savefig(plt_time, plotpath_time)
    savefig(plt_speedup, plotpath_speedup)
    savefig(plt_mem, plotpath_mem)

    println("Saved plots to:")
    println("  $plotpath_time")
    println("  $plotpath_speedup")
    println("  $plotpath_mem\n")

    # ------------------------------------------------------------
    # Profile the slowest threaded case based on threaded median
    # ------------------------------------------------------------
    idx_slowest = argmax(threaded_median)
    Hslow = Hvals[idx_slowest]

    println("Profiling slowest threaded case:")
    println("  H = $Hslow")

    Profile.clear()
    @profile for _ in 1:2
        agglomerate(
            model,
            Hslow;
            parallel_recursion = true,
            n_threads = n_julia_threads,
            min_parallel_cells = min_parallel_cells,
        )
    end

    profile_txt = joinpath(
        figdir,
        "hLloyd_profile_threaded_H_$(replace(string(Hslow), "." => "p")).txt",
    )

    open(profile_txt, "w") do io
        redirect_stdout(io) do
            println("Profile report for threaded agglomeration")
            println("H = $Hslow")
            println("parallel_recursion = true")
            println("n_threads = $n_julia_threads")
            println("min_parallel_cells = $min_parallel_cells")
            println("Repeated 2 times inside @profile\n")

            println("===== TREE VIEW =====")
            Profile.print()

            println("\n===== FLAT VIEW (sorted by count) =====")
            Profile.print(format = :flat, sortedby = :count)
        end
    end

    println("Saved profile report to:")
    println("  $profile_txt\n")

    @test length(serial_median) == length(Hvals)
    @test length(threaded_median) == length(Hvals)
    @test length(speedups) == length(Hvals)
end