function write_vtk(mesh::Mesh, filename::String)
    points = permutedims(mesh.nodes)   # N×2 -> 2×N

    cells = [MeshCell(PolyData.Polys(), elem) for elem in mesh.elements]

    vtk_grid(filename, points, cells) do vtk
        vtk["cell_id", VTKCellData()] = collect(1:length(mesh.elements))
        vtk["point_id", VTKPointData()] = collect(1:size(mesh.nodes, 1))
    end
end

function write_vtk(centroids::Vector{Vector{Float64}}, filename::String)
    points = hcat(centroids...)  # 2×N

    cells = [MeshCell(PolyData.Polys(), [i]) for i in 1:length(centroids)]

    vtk_grid(filename, points, cells) do vtk
        vtk["cell_id", VTKCellData()] = collect(1:length(centroids))
        vtk["point_id", VTKPointData()] = collect(1:length(centroids))
    end
end


# each graph node is drawn at a mesh centroid,
# each graph edge is drawn as a line segment between two connected centroids
# each graph node is drawn at a mesh centroid,
# each graph edge is drawn as a line segment between two connected centroids
function write_vtk(G::AbstractMatrix, centroids::Vector{Vector{Float64}}, filename::String)
    C = hcat(centroids...)  # 2×N
    I,J,_ = findnz(triu(G,1)) # only upper triangular part to avoid duplicates (undirected graph)
    linecells = [MeshCell(PolyData.Lines(), [i, j]) for (i, j) in zip(I,J)]

    vtk_grid(filename, C, linecells) do vtk
        vtk["cell_id", VTKCellData()] = collect(1:length(linecells))
        vtk["point_id", VTKPointData()] = collect(1:length(centroids))
    end
end

function write_vtk(G::AbstractMatrix, centroids::Vector{Vector{Float64}}, filename::String, labels::Vector{Int64})
    C = hcat(centroids...)  # 2×N
    I,J,_ = findnz(triu(G,1)) # only upper triangular part to avoid duplicates (undirected graph)
    linecells = [MeshCell(PolyData.Lines(), [i, j]) for (i, j) in zip(I,J)]

    vtk_grid(filename, C, linecells) do vtk
        vtk["cell_id", VTKCellData()] = collect(1:length(linecells))
        vtk["point_id", VTKPointData()] = collect(1:length(centroids))

        if !isempty(labels)
            @assert length(labels) == length(centroids) "Length of labels must match number of barycenters"
            vtk["kmeans_label", VTKPointData()] = labels
        end 
    end
end




function write_vtk(
    skel::MacroSkeleton,
    coarse_model::PolytopalDiscreteModel,
    filename::String,
)
    topo = get_grid_topology(coarse_model)
    coords = get_vertex_coordinates(topo)
    facet_to_vertices = get_faces(topo, 1, 0)

    # Convert Gridap point/vector coordinates into a 2 × N matrix for VTK.
    points = hcat(([x[1], x[2]] for x in coords)...)

    # Flatten macro-edge/facet pairs.
    records = [
        (edge, Int(facet))
        for edge in skel.macro_edges
        for facet in edge.faces
    ]

    #  Each coarse-model 1-face is written as one VTK line segment. This avoids artificial straight connections.
    cells = [
        MeshCell(PolyData.Lines(), collect(Int, facet_to_vertices[facet]))
        for (edge, facet) in records
    ]

    vtk_grid(filename, points, cells) do vtk
        vtk["macro_edge_id", VTKCellData()] =
            Int32[edge.id for (edge, facet) in records]

        # 1 = boundary, 0 = interior
        vtk["kind", VTKCellData()] =
            Int[edge.kind == :boundary ? 1 : 0 for (edge, facet) in records]

        vtk["entity", VTKCellData()] =
            Int32[edge.entity for (edge, facet) in records]

        vtk["cell_I", VTKCellData()] =
            Int32[edge.cells[1] for (edge, facet) in records]

        vtk["cell_J", VTKCellData()] =
            Int32[edge.cells[2] for (edge, facet) in records]

        vtk["num_small_faces", VTKCellData()] =
            Int[length(edge.faces) for (edge, facet) in records]

        vtk["point_id", VTKPointData()] =
            collect(1:length(coords))
    end
end