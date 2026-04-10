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