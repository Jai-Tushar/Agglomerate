struct BisectionOutput
    labels::Vector{Int}
    cells1::Vector{Int}
    cells2::Vector{Int}
    components1::Vector{Vector{Int}}
    components2::Vector{Vector{Int}}
    kmeans_result
end

function bisect(
    G::AbstractMatrix,
    centroids::Vector{Vector{Float64}};
    alg = Hamerly(),
    n_threads = Threads.nthreads(),
    k_init = "k-means++",
    max_iters = 300,
)
    X = hcat(centroids...)   # 2 × Ncells

    Y = kmeans(
        alg,
        X,
        2;
        n_threads = n_threads,
        k_init = k_init,
        max_iters = max_iters,
    )

    labels = Y.assignments

    cells1 = findall(==(1), labels)
    cells2 = findall(==(2), labels)

    G1 = G[cells1, cells1]
    G2 = G[cells2, cells2]

    g1 = SimpleGraph(G1)
    g2 = SimpleGraph(G2)

    @assert is_connected(g1)     
    @assert is_connected(g2)

    #######################################################################################################
    # To do -- Important for non-convex domains
    # If cluster is disconnected, then the graph of that cluster will have multiple connected components.
    lcomponents1 = connected_components(g1)
    lcomponents2 = connected_components(g2)
    components1 = [cells1[c] for c in lcomponents1]
    components2 = [cells2[c] for c in lcomponents2]


    return BisectionOutput(labels, cells1, cells2, components1, components2, Y)
end