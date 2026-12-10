"""
    gridplot(sys; kwargs...)

Plot the grid stored in `sys`. All keyword arguments are forwarded to
`GridVisualize.gridplot`.
"""
GridVisualize.gridplot(sys::AbstractSystem; kwargs...) = GridVisualize.gridplot(sys.grid; kwargs...)

"""
    gridplot!(vis, sys; kwargs...)

Plot the grid stored in `sys` into the existing visualizer `vis`. All keyword
arguments are forwarded to `GridVisualize.gridplot!`.
"""
GridVisualize.gridplot!(vis, sys::AbstractSystem; kwargs...) = GridVisualize.gridplot!(vis, sys.grid; kwargs...)

"""
    $(TYPEDSIGNATURES)

Plot species `species` from the stationary solution `sol`, multiplied by
`scale`. All other keyword arguments are forwarded to
`GridVisualize.scalarplot`.
"""
function GridVisualize.scalarplot(sys::AbstractSystem, sol::AbstractMatrix; species = 1, scale = 1.0, kwargs...)
    return GridVisualize.scalarplot(sys.grid, sol[species, :] * scale; kwargs...)
end

"""
    $(TYPEDSIGNATURES)

Plot species `species` from the stationary solution `sol`, multiplied by
`scale`, into the existing visualizer `vis`.
"""
function GridVisualize.scalarplot!(vis, sys::AbstractSystem, sol::AbstractMatrix; species = 1, scale = 1.0, kwargs...)
    return GridVisualize.scalarplot!(vis, sys.grid, sol[species, :] * scale; kwargs...)
end

"""
    $(TYPEDSIGNATURES)

Plot species `species` of a transient solution as a space-time plot.

This convenience method creates a `GridVisualizer`, draws into its first
cell, and reveals it. `scale` multiplies the plotted values, `tscale=:log`
uses a base-10 logarithmic time axis, and `tlabel` sets the time-axis label.
Only one-dimensional grids are currently supported.
"""
function GridVisualize.scalarplot(
        sys::AbstractSystem, sol::AbstractTransientSolution; species = 1, scale = 1.0, tscale = :identity,
        kwargs...
    )
    vis = GridVisualizer(; kwargs...)
    return if !isnothing(vis.Plotter)
        GridVisualize.scalarplot!(vis[1, 1], sys, sol; species = species, scale = scale, tscale = tscale, kwargs...)
        GridVisualize.reveal(vis)
    end
end

"""
    $(TYPEDSIGNATURES)

Plot species `species` of a one-dimensional transient solution into `vis` as
a space-time plot.

`scale` multiplies the values. `tscale` can be `:identity` (default) or
`:log`; the latter uses a base-10 logarithmic time axis and changes the
default `tlabel` to `"log10(t)"`. All other keyword arguments are forwarded
to the grid plotter.
"""
function GridVisualize.scalarplot!(
        vis, sys::AbstractSystem, sol::AbstractTransientSolution; species = 1, scale = 1.0,
        tscale = :identity, tlabel = "t",
        kwargs...
    )
    return if !isnothing(vis)
        grid = sys.grid
        @assert dim_space(grid) == 1
        # vec uses x-fastest ordering, matching the tensor-product grid
        # simplexgrid(X,T) below. The aspect ratio relates the time span to the
        # x span so the plot remains readable for different unit scales.
        f = vec(sol[species, :, :]) * scale
        coord = grid[Coordinates]
        X = view(coord, 1, :)
        T = sol.t
        if tscale == :log
            T = log10.(sol.t)
            # log10(0) produces -Inf at the first time level. Replace
            # it by log10 of half the first positive time step.
            if sol.t[1] ≈ 0.0
                T[1] = log10(sol.t[2] / 2)
            end
            if tlabel == "t"
                tlabel = "log10(t)"
            end
        end
        (xmin, xmax) = extrema(X)
        (tmin, tmax) = extrema(T)
        xtaspect = 0.7 * (tmax - tmin) / (xmax - xmin)
        GridVisualize.scalarplot!(vis, simplexgrid(X, T), f; aspect = 1 / xtaspect, ylabel = tlabel, kwargs...)
    end
end

"""
    plothistory(tsol;
                plots=[:timestepsizes, :timestepupdates,
                       :newtonsteps, :newtonupdates],
                size=(700, 150*length(plots)),
                logmin=1.0e-20,
                Plotter=GridVisualize.default_plotter(),
                kwargs...)

Plot the solver history stored in the transient solution `tsol`.

`plots` selects one or more panels, in the requested order:
- `:timestepsizes`: time-step lengths;
- `:timestepupdates`: solution update per accepted step;
- `:newtonsteps`: number of Newton iterations per step;
- `:newtonupdates`: Newton convergence curves, overlaid on a logarithmic
  update axis.

`size` defaults to a height of 150 pixels per panel. `Plotter` selects the
plotting backend. `logmin` is currently accepted but not used by the
implementation. Other keyword arguments are passed to the visualizer.

An error is raised if `tsol` contains no history, which usually means that
the solve was run without `log=true`.
"""
function plothistory(
        tsol::TransientSolution;
        plots = [
            :timestepsizes,
            :timestepupdates,
            :newtonsteps,
            :newtonupdates,
        ],
        size = (700, 150 * length(plots)),
        Plotter = GridVisualize.default_plotter(),
        logmin = 1.0e-20,
        kwargs...
    )
    hist = history(tsol)
    t = hist.times
    if length(t) == 0
        error("Empty history. Did you pass `log=true` to the `solve()` method ?")
    end
    nplots = length(plots)
    vis = GridVisualize.GridVisualizer(; layout = (nplots, 1), size, Plotter, kwargs...)

    for iplot in eachindex(plots)
        if plots[iplot] == :timestepsizes
            GridVisualize.scalarplot!(
                vis[iplot, 1], t[1:(end - 1)], t[2:end] - t[1:(end - 1)];
                title = "Time step sizes", xlabel = "t/s", ylabel = "Δt/s", color = :red, kwargs...
            )
        elseif plots[iplot] == :timestepupdates
            GridVisualize.scalarplot!(
                vis[iplot, 1], t,
                hist.updates;
                xlabel = "t/s",
                ylabel = "du",
                title = "Time step updates",
                color = :red,
                kwargs...
            )
        elseif plots[iplot] == :newtonsteps
            newtons = map(h -> length(h.updatenorm), hist.histories)
            GridVisualize.scalarplot!(
                vis[iplot, 1], t, newtons; xlabel = "t/s", ylabel = "n",
                title = "Newton steps", color = :red, limits = (0, maximum(newtons) + 1), kwargs...
            )
        elseif plots[iplot] == :newtonupdates
            nhist = length(hist)
            dc = 1 / nhist
            r = 0.0
            b = 1.0
            g = 0.0
            # Overlay all Newton convergence histories. Colors progress
            # from blue for early time steps to red for later ones.
            for h in hist
                GridVisualize.scalarplot!(
                    vis[iplot, 1],
                    1:length(h), h;
                    xlabel = "step",
                    ylabel = "du",
                    clear = false,
                    yscale = :log,
                    color = Colors.RGB(r, g, b),
                    linewidth = 0.5, title = "Newton updates"
                )
                r += dc
                b -= dc
            end
        end
    end
    return GridVisualize.reveal(vis)
end

"""
    plothistory(sys, tsol; kwargs...)

Convenience overload for callers which already have the system `sys` in
scope. The system is not used; all keyword arguments are forwarded to
`plothistory(tsol; kwargs...)`.
"""
plothistory(sys, tsol; kwargs...) = plothistory(tsol; kwargs...)
