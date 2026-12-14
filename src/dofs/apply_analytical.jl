# ==============================================================================
# Apply an analytical function to a dof vector
#
# Counterpart of `Ferrite.apply_analytical!`. Ferrite evaluates `f` at the (nodal) dof
# locations, which is only meaningful when a dof equals the field value at a node. The dofs
# of an `IGADofHandler` are spline control point values, so the analytical function is
# instead L2-projected onto the spline space of the field.
# ==============================================================================

"""
    apply_analytical!(
        a::AbstractVector, dh::IGADofHandler, fieldname::Symbol,
        f::Function, cellset = 1:getncells(get_grid(dh)); qr_order = <spline order + 2>
    )

Apply a solution `f(x)` by modifying the entries of the dof vector `a` that belong to the
field `fieldname`. `f` is given the *physical* coordinate `x` and returns a `Number` for
scalar fields and a `Vec{dim}` for vector fields of dimension `dim`. It can be used to set
initial conditions or to compare a numerical solution with an analytical one.

This mirrors `Ferrite.apply_analytical!`, but the dofs of an [`IGADofHandler`](@ref) are
control point values, not values at nodes, so evaluating `f` at the control points would
not reproduce `f`. Instead, `f` is L2-projected onto the spline space of the field, i.e.
the result minimizes ``\\int_\\Omega (u_h - f)^2 \\, \\mathrm{d}\\Omega``. Functions that
lie in the spline space (e.g. polynomials up to its degree on a B-spline patch) are
therefore reproduced exactly; other functions are approximated in the L2 sense.
`qr_order` is the order of the quadrature rule that evaluates the right-hand side.

Only entries of `fieldname` are changed. An `IGAGrid` is a single patch, so, as for the
`L2Projector`, `cellset` has to cover all cells.

# Example
```julia
dh = IGADofHandler(grid); add!(dh, :u, ip); close!(dh)
u = zeros(ndofs(dh))
apply_analytical!(u, dh, :u, x -> x[1]^2 + x[2])
```
"""
function Ferrite.apply_analytical!(
        a::AbstractVector, dh::IGADofHandler, fieldname::Symbol, f::Function,
        cellset = 1:getncells(Ferrite.get_grid(dh)); qr_order::Union{Int, Nothing} = nothing
    )
    Ferrite.isclosed(dh) || error("The IGADofHandler must be closed before calling `apply_analytical!`")
    fieldname ∈ Ferrite.getfieldnames(dh) ||
        error("The fieldname $fieldname was not found in the dof handler")
    length(a) == ndofs(dh) || throw(DimensionMismatch("length(a) = $(length(a)) != ndofs(dh) = $(ndofs(dh))"))
    grid = Ferrite.get_grid(dh)
    length(Set(cellset)) == getncells(grid) ||
        error("An IGAGrid is a single patch: `apply_analytical!` has to cover all of its cells")

    ip = _fieldInterpolation(dh, fieldname)
    ncomp = Ferrite.n_components(ip)
    ip_scalar = _scalarInterpolation(ip)
    order = qr_order === nothing ? _polyOrder(ip_scalar) + 2 : qr_order
    qr = QuadratureRule{getrefshape(ip_scalar)}(order)

    proj = Ferrite.L2Projector(ip_scalar, grid)
    cv = CellValues(qr, proj.ip, proj.ip_geo; update_gradients = false)

    # Check f once before looping
    first_x = first(getcoordinates(grid, first(cellset)))
    length(f(first_x)) == ncomp ||
        error("length(f(x)) must be equal to dimension of the field ($ncomp)")

    vars = Vector{Vector{Any}}(undef, getncells(grid))
    for cell in CellIterator(proj.dh)
        reinit!(cv, cell)
        coords = getcoordinates(cell)
        vars[cellid(cell)] = [f(spatial_coordinate(cv, q, coords)) for q in 1:getnquadpoints(cv)]
    end
    # Concretely typed per-cell vectors, which `project` dispatches on
    T = typeof(first(vars[1]))
    projected = Ferrite.project(proj, [convert(Vector{T}, v) for v in vars], qr)

    offset = fieldOffset(dh, fieldname)
    for (cp, val) in enumerate(projected), c in 1:ncomp
        a[offset + ncomp * (cp - 1) + c] = ncomp == 1 ? val : val[c]
    end
    return a
end

_polyOrder(::IGAInterpolation{shape, order}) where {shape, order} = order
