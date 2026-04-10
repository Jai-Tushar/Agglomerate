module Agglomerate

using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling
using Gridap.Geometry: PolytopalDiscreteModel
using Gridap.ReferenceFEs: Polygon, num_dims
using Gridap.Fields: Table, Point


include("readmesh.jl")
include("visualizemesh.jl")
include("geometry.jl")

export Mesh, Centroid
export read_mesh, write_vtk
export get_barycenter

end # module
