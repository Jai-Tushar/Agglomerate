struct Mesh
    elements::Vector{Vector{Int}}
    nodes::Matrix{Float64}
end

abstract type MeshFormat end
struct MATFormat <: MeshFormat end

function read_mesh(filename::String, ::MATFormat)
    matopen(filename) do file
        mesh_data = read(file, "mesh")
        elems = [Int.(vec(e)) for e in vec(mesh_data["elem"])]
        nodes = Matrix{Float64}(mesh_data["node"])
        return Mesh(elems, nodes)
    end
end

get_dim(mesh::Mesh) = size(mesh.nodes, 2)


# TO DO: Implement orientation check for connectivity to ensure consistent ordering
# abstract type Orientation end
# struct CCW <: Orientation end   # Counter-Clockwise
# struct CW <: Orientation  end   # Clockwise