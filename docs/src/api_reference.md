# API Reference

This page documents the user-facing API of FerriteGismo. Most of the surrounding
functionality — assembling, iterating over cells, solving, quadrature rules, VTK export,
etc. — comes directly from [Ferrite.jl](https://ferrite-fem.github.io/Ferrite.jl/stable/),
which is re-exported by FerriteGismo, so please refer to the Ferrite documentation for
those parts.

```@contents
Pages = ["api_reference.md"]
Depth = 2:2
```

## Grid

An [`IGAGrid`](@ref) wraps a G+Smo geometry and implements the `Ferrite.AbstractGrid`
interface. Its cells correspond to knot spans (IGA elements) and its "nodes" are the
spline control points.

```@docs
IGAGrid
numElements
numElementsPerDirection
isHierarchical
```

## Interpolations

```@docs
IGAInterpolation
hierarchicalSubdomains
```

## Degrees of freedom

```@docs
IGADofHandler
Ferrite.apply_analytical!(::AbstractVector, ::IGADofHandler, ::Symbol, ::Function)
```

## Boundary conditions

Dirichlet conditions are prescribed on the control points of a whole parametric side, see
the [Boundary conditions](topic_guides/boundary_conditions.md) topic guide.

```@docs
fixEdge!
fixEdgeTangent!
prescribeEdge!
edgeControlPoints
```

## Boundary integration

Neumann (traction/flux) boundary conditions are integrated with the standard Ferrite
`FacetValues` / `FacetIterator` workflow. The boundary facet sets of an `IGAGrid` are not
stored but computed on demand from the knot spans:

```@docs
Ferrite.getfacetset(::IGAGrid{sdim, 2}, ::String) where {sdim}
```

## Postprocessing and export

Fields are visualized on the *export mesh*, an ordinary Ferrite grid of the knot spans, or
exactly as rational Bézier cells with [`VTKBezierFile`](@ref), see the
[Postprocessing and export](topic_guides/postprocessing.md) topic guide. The Ferrite
writers (`VTKGridFile`, `VTKHDFGridFile`, `write_solution`, `write_projection`,
`evaluate_at_grid_nodes`, `L2Projector`, `project`) accept an [`IGADofHandler`](@ref)
directly.

```@docs
VTKBezierFile
exportGrid
exportPoints
parameterSpaceGrid
breakpoints
evaluateAtExportNodes
```

## Utilities

```@docs
interpolate
```
