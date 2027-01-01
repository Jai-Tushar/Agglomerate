using DrWatson
@quickactivate "Agglomerate"

using Test

# include(srcdir("Agglomerate.jl"))
# using .Agglomerate

# Output folders are ignored by git, so they do not exist in a fresh clone.
mkpath(projectdir("data", "figures"))
mkpath(projectdir("data", "agglomerated"))

println("Starting tests")
ti = time()

@testset "Agglomerate tests" begin
    include("readvisualizemeshtests.jl")
    include("geometrytests.jl")
    include("graphtests.jl")
    include("Bisectiontests.jl")
    include("agglomerationtests.jl")
    include("macroedgetests.jl")
    include("writemeshtests.jl")
end

ti = time() - ti
println("\nTest took total time of:")
println(round(ti/60, digits = 3), " minutes")
