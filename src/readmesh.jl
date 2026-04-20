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
get_dim(model::PolytopalDiscreteModel) = num_dims(model)

abstract type Softwarelibrary end
struct Gridaplib <: Softwarelibrary end

function read_mesh(filename::String, ::MATFormat, ::Gridaplib)
    matopen(filename) do file
        mesh_data = read(file, "mesh")
        node = mesh_data["node"]
        elem = mesh_data["elem"]
        
        # Convert to Gridap.PolytopalDiscreteModel compatible data structures
        elems = [Int32.(vec(e)) for e in vec(elem)]                           
        nodes = [Point(node[i,1], node[i,2]) for i in axes(node,1)]

        polytopes = [Polygon(nodes[e]) for e in elems]
        
        elems  = Table(elems)
        topo   = PolytopalGridTopology(nodes, elems, polytopes)
        grid   = PolytopalGrid(nodes, elems, polytopes)
        labels = FaceLabeling(topo) 

        return PolytopalDiscreteModel(grid, topo, labels)
    end
end

# TO DO: Implement orientation check for connectivity to ensure consistent ordering
# abstract type Orientation end
# struct CCW <: Orientation end   # Counter-Clockwise
# struct CW <: Orientation  end   # Clockwise