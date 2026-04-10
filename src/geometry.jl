abstract type Barycenter end
struct Centroid <: Barycenter end



function get_barycenter(mesh::Mesh, ::Centroid)
    D = get_dim(mesh)
    nodes = mesh.nodes
    elems = mesh.elements
    return get_centroid(nodes, elems, D)
end

function get_barycenter(model::PolytopalDiscreteModel, ::Centroid)
    D = get_dim(model)
    nodes = model.grid.node_coordinates
    elems = model.grid.cell_node_ids
    mat_view_nodes = transpose(reshape(reinterpret(Float64, nodes), 2, :))
    return get_centroid(mat_view_nodes, elems, D)
end


function get_centroid(nodes, elems, D::Int)
    if D == 2
        return shoelace_algo(nodes, elems)
    else
        throw(ErrorException("Centroid calculation for dimension $D is not implemented."))
    end
end


function shoelace_algo(nodes, elems)
    centroids = Vector{Float64}[]
    for elem in elems
        x = nodes[elem, 1]
        y = nodes[elem, 2]
        n = length(elem)
        A = 0.5 * sum(x[i] * y[mod1(i + 1, n)] - x[mod1(i + 1, n)] * y[i] for i in 1:n)
        Cx = (1 / (6A)) * sum((x[i] + x[mod1(i + 1, n)]) * (x[i] * y[mod1(i + 1, n)] - x[mod1(i + 1, n)] * y[i]) for i in 1:n)
        Cy = (1 / (6A)) * sum((y[i] + y[mod1(i + 1, n)]) * (x[i] * y[mod1(i + 1, n)] - x[mod1(i + 1, n)] * y[i]) for i in 1:n)
        push!(centroids, [Cx, Cy])
    end
    return centroids
end