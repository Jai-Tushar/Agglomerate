module Agglomerate

using MAT
using WriteVTK
using Gridap
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid, FaceLabeling, restrict
using Gridap.Geometry: PolytopalDiscreteModel, num_cells, orient_nodes_positive
using Gridap.ReferenceFEs: Polygon, num_dims
using Gridap.Fields: Table, Point
using Gridap.Arrays: lazy_map, Reindex, view, Table, Broadcasting
using SparseArrays: findnz, triu
using Graphs: SimpleGraph, connected_components, rem_edge!, neighbors
using Graphs: SimpleDiGraph, SimpleEdge, add_edge!, a_star, src, dst
using LinearAlgebra: norm
using ParallelKMeans
using SparseArrays: sparse

import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes, get_faces
import Gridap.Geometry: get_vertex_coordinates, get_face_labeling, get_face_entity, get_tag_entities
import Gridap.ReferenceFEs: get_diameter

include("readmesh.jl")
include("geometry.jl")
include("kmeansBisect.jl")
include("agglomeration.jl")
include("macroSkeleton.jl")
include("visualize.jl")
include("writemesh.jl")
include("dualAgg.jl")

export Mesh
export read_mesh, write_vtk, write_mesh, write_mesh_files, write_parent_model
export get_barycenter
export bisect
export agglomerate, get_patch_diameter
export MacroEdge, MacroSkeleton
export build_macro_skeleton
export get_measure, get_centroid

end # module
