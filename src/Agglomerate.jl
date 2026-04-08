module Agglomerate

using MAT
using WriteVTK

include("readmesh.jl")
include("visualizemesh.jl")

export read_mesh, write_vtk

end # module
