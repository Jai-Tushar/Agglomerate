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