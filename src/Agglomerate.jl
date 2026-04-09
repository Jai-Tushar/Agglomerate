module Agglomerate

using MAT
using WriteVTK

include("readmesh.jl")
include("visualizemesh.jl")
include("geometry.jl")

export Mesh, Centroid
export read_mesh, write_vtk
export get_barycenter

end # module
