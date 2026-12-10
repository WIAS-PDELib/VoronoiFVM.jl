"""
    $(SIGNATURES)

Set the grid's coordinate system to the Cartesian system matching its spatial
dimension (`Cartesian1D`, `Cartesian2D`, or `Cartesian3D`).

The coordinate system controls the geometric form factors used during
assembly. The modified `grid` is returned.
"""
function cartesian!(grid::ExtendableGrid)
    if dim_space(grid) == 1
        grid[CoordinateSystem] = Cartesian1D
    elseif dim_space(grid) == 2
        grid[CoordinateSystem] = Cartesian2D
    else
        dim_space(grid) == 3
        grid[CoordinateSystem] = Cartesian3D
    end
    return grid
end

"""
    $(SIGNATURES)

Set the grid's coordinate system to circular symmetry in 1D (`Polar1D`) or
cylindrical symmetry in 2D (`Cylindrical2D`).

The radial coordinate is interpreted as a distance from the symmetry axis,
so geometric form factors include the corresponding ``2\\pi r`` weight.
Throw a `DomainError` for grids for which this symmetry is not implemented.
The modified `grid` is returned.
"""
function circular_symmetric!(grid::ExtendableGrid)
    if dim_space(grid) == 1
        grid[CoordinateSystem] = Polar1D
    elseif dim_space(grid) == 2
        grid[CoordinateSystem] = Cylindrical2D
    else
        throw(DomainError(3, "Unable to handle circular symmetry for 3D grid"))
    end
    return grid
end

"""
    $(SIGNATURES)

Set a one-dimensional grid's coordinate system to `Spherical1D`.

The radial coordinate is interpreted as a distance from the origin, so
volumes and interface areas include the ``4\\pi r^2`` spherical weight. Throw
a `DomainError` for grids other than one-dimensional ones. The modified `grid`
is returned.
"""
function spherical_symmetric!(grid::ExtendableGrid)
    d = dim_space(grid)
    if d == 1
        grid[CoordinateSystem] = Spherical1D
    else
        throw(DomainError(d, "Unable to handle spherical symmetry for $(d)D grid"))
    end
    return grid
end
