# Solution objects

```@docs
AbstractSolutionArray
```
## Dense solution arrays

```@autodocs
Modules = [VoronoiFVM]
Pages=["vfvm_densesolution.jl"]
```

## Sparse solution arrays

Inactive entries read as `NaN` and ignore writes, including broadcast assignments.
For constant initialization, `fill!(u, value)` visits only stored DOFs and returns
`u`, preserving the sparsity pattern and solver history. Internal resets use
`fill!(VoronoiFVM.dofs(u), value)` directly.
For arrays with the same DOF layout, use `copyto!(VoronoiFVM.dofs(u),
VoronoiFVM.dofs(v))` to copy stored values without rectangular indexing.
Internal solver arrays and transient snapshots share this layout by construction;
copies and interpolation operate directly on their DOFs without checking it.
Public array copies and broadcasts retain their coordinate-based semantics.

```@autodocs
Modules = [VoronoiFVM]
Pages=["vfvm_sparsesolution.jl"]
```

## Transient solution

```@autodocs
Modules = [VoronoiFVM]
Pages=["vfvm_transientsolution.jl"]
```
