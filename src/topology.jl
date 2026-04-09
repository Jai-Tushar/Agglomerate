struct FacetTopology{F}
    facets::Vector{F}
    elem2facet::Vector{Vector{Int}}
    facet2elem::Vector{Vector{Int}}
    adjacency::Vector{Vector{Int}}
end


function build_facet_topology(mesh::Mesh, facet_dim::Int)
    
    facets = get_facets(mesh, facet_dim)

    return FacetTopology(facets, [], [], [])
end


function get_facets(mesh::Mesh, facet_dim::Int)
        if facet_dim == 1
            return get_edges(mesh)
        else
            throw(ErrorException("Facet dimension $facet_dim is not supported."))
        end
end

function get_edges(mesh::Mesh)
    elems = mesh.elements
    edge_set = Set{NTuple{2,Int}}()

    for elem in elems
        n = length(elem)
        for i in 1:n
            a = elem[i]
            b = elem[mod1(i + 1, n)]
            edge = a < b ? (a, b) : (b, a)   #  ensures uniqueness, edges (a,b) and (b,a) are the same. Loose orientation info
            push!(edge_set, edge)
        end
    end

    return collect(edge_set)
end