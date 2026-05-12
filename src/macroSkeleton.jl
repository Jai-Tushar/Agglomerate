struct MacroEdge
    id::Int32
    kind::Symbol                # :boundary, :interior
    cells::NTuple{2, Int32}     # (I, J) for interior, (I, 0) for boundary
    entity::Int32               # boundary/interior entity from FaceLabeling
    faces::Vector{Int32}        # order 1-faces of coarse_model
    vertices::Vector{Int32}     # ordered 0-faces of coarse_model
end

struct MacroSkeleton
    macro_edges::Vector{MacroEdge}
    face_to_macro_edge::Vector{Int32} # mapping from 1-face id to macro edge id
    cell_to_macro_edge::Vector{Int32} # mapping from cell id to macro edge id (ordered)
    cell_to_orientations::Vector{Vector{Int}} # Same shape as cell_to_macro_edge, with entries in {-1, 1} for orientation. +1 if the order of the macro edge's vertices matches that of the cell's faces, -1 otherwise.
end

