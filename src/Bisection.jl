struct BisectionOutput
    labels::Vector{Int}
    cells1::Vector{Int}
    cells2::Vector{Int}
    components1::Vector{Vector{Int}}
    components2::Vector{Vector{Int}}
    result
end

function label_components(
    G::AbstractMatrix,
    labels::Vector{Int},
    lab::Int,
)
    cells = findall(==(lab), labels)

    if isempty(cells)
        return Int[], Vector{Vector{Int}}()
    end

    Gsub = G[cells, cells]
    gsub = SimpleGraph(Gsub)
    comps_local = connected_components(gsub)

    # map local component indices back to global cell ids
    comps_global = [cells[c] for c in comps_local]

    return cells, comps_global
end

"""
    repair_labels!(G, labels)

Repair a disconnected 2-way partition label ∈ {1,2} so that each label forms a connected
subgraph of the mesh adjacency graph G.

The strategy is:

1. Look at all cells currently labeled 1.
2. Compute the connected components of the subgraph induced by label 1.
3. Keep the largest connected component as label 1.
4. Relabel every other disconnected label-1 component to label 2.
5. Recompute the cells/components for label 2 using the updated labels.
6. Keep the largest connected component of label 2 as label 2.
7. Relabel every other disconnected label-2 component to label 1.
"""

function repair_labels!(
    G::AbstractMatrix,
    labels::Vector{Int},
)
    # --- fix label 1 first ---
    _, components1 = label_components(G, labels, 1)

    if length(components1) > 1
        keep1 = argmax(length.(components1))
        for i in eachindex(components1)
            if i != keep1
                labels[components1[i]] .= 2
            end
        end
    end

    #  recompute after modifying labels ---
    _, components2 = label_components(G, labels, 2)

    if length(components2) > 1
        keep2 = argmax(length.(components2))
        for i in eachindex(components2)
            if i != keep2
                labels[components2[i]] .= 1
            end
        end
    end

    return labels
end

function bisect(
    G::AbstractMatrix,
    centroids::Vector{Vector{Float64}};
    alg = Hamerly(),
    n_threads = Threads.nthreads(),
    k_init = "k-means++",
    max_iters = 300,
)

    if alg === :metis

        # :RECURSIVE - uses recursive bisection
        # METIS divides G into two pieces
        labels = Int.(Metis.partition(sparse(G), 2; alg = :RECURSIVE))
        Y = nothing

    else     
        X = hcat(centroids...)   # 2 × Ncells

        Y = kmeans(
            alg,
            X,
            2;
            n_threads = n_threads,
            k_init = k_init,
            max_iters = max_iters,
        )

        labels = copy(Y.assignments)
    end
        
    cells1, components1 = label_components(G, labels, 1)
    cells2, components2 = label_components(G, labels, 2)

    g1_connected = length(components1) <= 1
    g2_connected = length(components2) <= 1
 
    if !g1_connected || !g2_connected
        repair_labels!(G, labels)

        # recompute EVERYTHING after repair
        cells1, components1 = label_components(G, labels, 1)
        cells2, components2 = label_components(G, labels, 2)
    end

    return BisectionOutput(labels, cells1, cells2, components1, components2, Y)
end