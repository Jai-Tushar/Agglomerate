using DrWatson
@quickactivate "Agglomerate"

using Test

# include(srcdir("Agglomerate.jl"))
# using .Agglomerate

println("Starting tests")
ti = time()

@testset "Agglomerate tests" begin
    include("readvisualizemeshtests.jl")
    include("geometrytests.jl")
    include("graphtests.jl")
    include("kmeansBisecttests.jl")
    include("agglomerationtests.jl")
    include("macroedgetests.jl")
    include("writemeshtests.jl")
end

ti = time() - ti
println("\nTest took total time of:")
println(round(ti/60, digits = 3), " minutes")
