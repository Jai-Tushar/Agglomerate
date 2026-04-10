module Agglomerate

using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling
using Gridap.Geometry: PolytopalDiscreteModel
using Gridap.ReferenceFEs: Polygon, num_dims
using Gridap.Fields: Table, Point
using SparseArrays: findnz, triu
using Graphs: SimpleGraph, is_connected, connected_components
using ParallelKMeans: kmeans, Hamerly

import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes
import Gridap.ReferenceFEs: get_diameter

include("readmesh.jl")
include("visualize.jl")
include("geometry.jl")
include("kmeansBisect.jl")

export Mesh
export read_mesh, write_vtk
export get_barycenter
export bisect

end # module
