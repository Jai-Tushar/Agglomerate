# Agglomerate

Agglomerate builds coarse general polygonal meshes by merging the cells of a fine one.
You give it a fine mesh and a target size `H`, and it returns connected patches
of fine cells, each with diameter at most `H`. It is written in
[Julia](https://julialang.org/) on top of 
[polytope framework](https://arxiv.org/abs/2603.00880) developed in [Gridap.jl](https://github.com/gridap/Gridap.jl).

## What it does

1. **Agglomeration.** Starting from the whole mesh, a patch is split in two, and
   the splitting is repeated until every patch has diameter at most `H`. If a
   split leaves a piece disconnected, it is repaired.
2. **Macro skeleton.** The fine edges shared by the same two patches are grouped
   into one *macro edge*, whose end points are *macro vertices*.
3. **Export.** Meshes and skeletons are written to VTK for
   [ParaView](https://www.paraview.org/) and to MAT files for MATLAB.

## Installation

You need Julia 1.12.3 or later. Clone the repository and, from its folder, run

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Example

```julia
using Agglomerate
using Gridap

# Read a fine mesh as a Gridap PolytopalDiscreteModel
model = read_mesh("data/meshdata/hLloyd_5.mat",
                  Agglomerate.MATFormat(), Agglomerate.Gridaplib())

# Merge fine cells into patches of diameter at most H
agglom = agglomerate(model, 0.25)

agglom.partition      # fine-cell ids in each patch
agglom.coarse_model   # coarse mesh, again a PolytopalDiscreteModel
agglom.patch_models   # one fine submesh for each patch

# Build the macro edges and macro vertices
skeleton = build_macro_skeleton(agglom.coarse_model; boundary_clip = true)

# Write the results
writevtk(agglom.coarse_model, "coarse_mesh")
write_vtk(skeleton, agglom.coarse_model, "macro_edges")
write_mesh("coarse_mesh.mat", agglom, skeleton)
```

Start Julia with `julia --project=.` from the project folder before running it.
A complete version is in [`scripts/intro.jl`](scripts/intro.jl).

## Options

Agglomeration strategies are k-means algorithm from [ParallelKMeans](https://github.com/PyDataBlog/ParallelKMeans.jl) applied to the cell centroids, or `:metis` for a [METIS](https://github.com/JuliaSparse/Metis.jl) partition of the cell graph with multithreading capability.

```julia
agglom = agglomerate(model, H; alg = :metis, parallel_recursion = true)
``` 


## Mesh files

**Input.** `read_mesh` expects a MAT file with a struct `mesh` that has two
fields: `node`, an N-by-2 array of coordinates, and `elem`, a cell array with the
ordered vertex ids of each cell.

**Output.** `write_parent_model` writes the fine mesh, and `write_mesh` writes
the structs `agglomerated_model` and `macroSkeleton`. Lists of varying length are
stored as two arrays, `name_data` and `name_ptr`. 

The docstrings in [`src/writemesh.jl`](src/writemesh.jl) describe every field.

**Sample meshes** are in `data/meshdata`.


The map meshes were made with [GeoGmsh.jl](https://github.com/JordiManyer/GeoGmsh.jl), which turns geographic outlines into
[Gmsh](https://gmsh.info/) meshes. The country outlines come from
[Natural Earth](https://www.naturalearthdata.com/). 

## Tests

```
julia --project=. test/runtests.jl
```

The scripts `test/Generate*.jl` produce sequences of agglomerated meshes, and
`test/aggruntime.jl` compares serial and threaded run times. The last one also
needs the package Plots.
