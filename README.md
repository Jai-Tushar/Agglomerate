# Agglomerate

Agglomerate builds coarse polygonal meshes by merging the cells of a fine one.
You give it a fine mesh and a target size `H`, and it returns connected patches
of fine cells, each with diameter at most `H`. It is written in
[Julia](https://julialang.org/) on top of the polytopal meshes in
[Gridap](https://github.com/gridap/Gridap.jl).

![A fine polygonal mesh and two agglomerated meshes](docs/agglomeration.png)

*A fine mesh of the unit square (left), agglomerated with H = 0.5 (middle) and
H = 0.25 (right). Black lines are macro edges and red dots are macro vertices.*

The coarse meshes are meant for polytopal finite element methods, where an
element may have many small edges, and for solvers that need a coarse level or a
partition into subdomains.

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

`agglomerate(model, H; ...)` accepts:

| Keyword | Default | Meaning |
|---|---|---|
| `alg` | `Hamerly()` | How a patch is split: a k-means algorithm from [ParallelKMeans](https://github.com/PyDataBlog/ParallelKMeans.jl) applied to the cell centroids, or `:metis` for a [METIS](https://github.com/JuliaSparse/Metis.jl) partition of the cell graph |
| `parallel_recursion` | `false` | Split the two halves of a patch in parallel |
| `n_threads` | all Julia threads | Number of threads to use |
| `min_parallel_cells` | `256` | Patches with fewer cells than this are not split in parallel |
| `k_init`, `max_iters` | `"k-means++"`, `300` | Passed to k-means |

To use several threads, start Julia with `julia --threads=auto --project=.` and
call

```julia
agglom = agglomerate(model, H; alg = :metis, parallel_recursion = true)
```

`build_macro_skeleton(coarse_model; boundary_clip = true)` also cuts a macro edge
on the domain boundary in two when it is longer than 1.25 times the diameter of
its patch. This happens, for example, at the corners of the square above. The
default is `false`.

## Mesh files

**Input.** `read_mesh` expects a MAT file with a struct `mesh` that has two
fields: `node`, an N-by-2 array of coordinates, and `elem`, a cell array with the
ordered vertex ids of each cell.

**Output.** `write_parent_model` writes the fine mesh, and `write_mesh` writes
the structs `agglomerated_model` and `macroSkeleton`. Lists of varying length are
stored as two arrays, `name_data` and `name_ptr`. In MATLAB, item `i` is

```matlab
name_data(name_ptr(i) : name_ptr(i+1)-1)
```

The docstrings in [`src/writemesh.jl`](src/writemesh.jl) describe every field.

**Sample meshes** in `data/meshdata`:

| File | Domain | Cells |
|---|---|---|
| `hLloyd_5`, `hLloyd_6` | Unit square | 15,000 and 55,000 polygons |
| `Sq_Lloyd10_100k` | Unit square | 100,000 polygons |
| `Lshape_hLloyd_7`, `Lshape_Lloyd25_200k` | L-shape | 150,000 and 200,000 polygons |
| `rAnn_6` | Square with one square hole | 50,000 polygons |
| `Betti2_7`, `Betti2_8` | Square with two square holes | 16,362 and 63,585 polygons |
| `india_tri`, `india_vor` | Map of India | 3,539 triangles and 1,912 polygons |
| `usa_tri`, `usa_vor` | Map of the USA | 7,309 triangles and 3,800 polygons |

The map meshes were made with [GeoGmsh.jl](https://github.com/JordiManyer/GeoGmsh.jl)
by Jordi Manyer, which turns geographic outlines into
[Gmsh](https://gmsh.info/) meshes. The country outlines come from
[Natural Earth](https://www.naturalearthdata.com/). Each `_vor` mesh has one
polygon for every vertex of the matching `_tri` mesh.

`usa_tri_50k` (95,763 cells) is stored in the output format described above, so
`read_mesh` cannot read it.

## Limitations

- Meshes are two-dimensional.
- Threading is shared-memory only; the whole mesh must fit on one machine.
- A patch must not enclose a hole. On a domain with holes, choose `H` small
  enough that no patch goes all the way around one, and check the result.

## Tests

```
julia --project=. test/runtests.jl
```

The scripts `test/Generate*.jl` produce sequences of agglomerated meshes, and
`test/aggruntime.jl` compares serial and threaded run times. The last one also
needs the package Plots.

## Author and licence

Written by [Jai Tushar](https://sites.google.com/view/jaitushar). No licence has
been chosen yet, so please ask before reusing the code.
