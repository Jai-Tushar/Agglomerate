module Agglomerate

using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling, restrict
using Gridap.Geometry: PolytopalDiscreteModel, num_cells
using Gridap.ReferenceFEs: Polygon, num_dims
using Gridap.Fields: Table, Point
using SparseArrays: findnz, triu
using Graphs: SimpleGraph, is_connected, connected_components
using ParallelKMeans: kmeans, Hamerly

import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes, get_faces
import Gridap.Geometry: get_vertex_coordinates
import Gridap.ReferenceFEs: get_diameter

include("readmesh.jl")
include("visualize.jl")
include("geometry.jl")
include("kmeansBisect.jl")
include("agglomeration.jl")

export Mesh
export read_mesh, write_vtk
export get_barycenter
export bisect
export agglomerate, get_patch_diameter

end # module
