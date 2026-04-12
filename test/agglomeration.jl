using Agglomerate
using DrWatson
using MAT
using WriteVTK
using Gridap

import Gridap.ReferenceFEs: get_diameter

path  = projectdir("data", "meshdata", "hLloyd_2.mat")
model = read_mesh(path, Agglomerate.MATFormat(), Agglomerate.Gridaplib())




import Gridap.Geometry: compute_graph, get_grid_topology, get_polytopes, num_cells
using Gridap.Geometry: PolytopalDiscreteModel

function agglomerate(
    model::PolytopalDiscreteModel,
    H::Real,
    alg = Hamerly(),
    n_threads::Int,
    k_init = "k-means++",
    max_iters = 300
)
    topo = get_grid_topology(model)
    G    = compute_graph(topo, 2, 1; self_loops=false)
    centroids = get_barycenter(model, Agglomerate.Centroid())
    
    ncells = num_cells(model)
    active_cells = collect(1:ncells)

    return _agglomerate(
        model,
        G,
        centroids,
        active_cells,
        H;
        alg = alg,
        n_threads = n_threads,
        k_init = k_init,
        max_iters = max_iters,
    )
end

function _agglomerate(
    model::PolytopalDiscreteModel,
    G::AbstractMatrix,
    centroids::Vector{Vector{Float64}},
    active_cells::Vector{Int},
    H::Real;
    alg = Hamerly(),
    n_threads::Int,
    k_init = "k-means++",
    max_iters = 300
)
    if length(active_cells) < 2
        return active_cells
    end

    # polytopes = get_polytopes(model)
    # hD = map(get_diameter, polytopes)

end
