"""
$(TYPEDEF)

Exception thrown when Newton's method cannot satisfy the convergence criterion.

This usually means that the initial value is too far from the solution, a
time step is too large, or one of the physics callbacks produces unsuitable
values. Solver output and the Newton history can help distinguish these cases.
"""
struct ConvergenceError <: Exception end

"""
$(TYPEDEF)

Exception thrown when an error occurs while evaluating the assembled residual.

Typical causes are domain errors in user-provided flux, reaction, or boundary
callbacks, or invalid parameter values.
"""
struct AssemblyError <: Exception end

"""
$(TYPEDEF)

Exception thrown when solving the assembled linear system fails.

This includes factorization errors and linear-solver failure return codes.
"""
struct LinearSolverError <: Exception end

"""
$(TYPEDEF)

Exception carrying a diagnostic message for a failed parameter embedding step.
"""
struct EmbeddingError <: Exception
    msg::String
end

# false: print solver messages with println; true: route them through Logging.
log_output::Bool = false

"""
    print_output!()

Write subsequent VoronoiFVM messages with `println` and return `false`.

This is the default output mode. In Pluto notebooks, messages are directed to
the terminal widget below the cell. Warnings are additionally sent through
Julia's logging system so they are not lost in notebook output.

Switch to logging-based output with [`log_output!`](@ref). The amount of solver
output is controlled separately by the `verbose` field of
[`SolverControl`](@ref).
"""
print_output!() = global log_output = false


"""
    log_output!()

Send subsequent VoronoiFVM messages through Julia's logging system, using
`@info` for regular messages and `@warn` for warnings, and return `true`.

This is useful for applications which configure log levels or log sinks.
Switch back to `println`-based output with [`print_output!`](@ref). The amount
of solver output is controlled separately by the `verbose` field of
[`SolverControl`](@ref).
"""
log_output!() = global log_output = true


"""
    _warn(str)

Emit a warning through the output channel selected by [`log_output!`](@ref) or
[`print_output!`](@ref).

Even in `println` mode, warnings inside Pluto notebooks are additionally sent
through `@warn`, where they remain visible to the notebook user.
"""
function _warn(str)
    global log_output
    if log_output
        @warn str
    else
        if isdefined(Main, :PlutoRunner)
            @warn str
        end
        println("WARNING: $(str)")
    end
    return
end

"""
    _info(str)

Emit an informational message through the output channel selected by
[`log_output!`](@ref) or [`print_output!`](@ref).
"""
function _info(str)
    global log_output
    if log_output
        @info str
    else
        println(str)
    end
    return
end


function _warn_unsupported_kwargs(context, names)
    if !isempty(names)
        @warn "Unsupported keyword argument(s) for $(context): $(join(names, ", "))"
    end
    return nothing
end


"""
      _warn(error, backtrace)

Format a caught exception and emit it as a warning.

The backtrace is accepted so call sites can pass it without additional
branching. By default only the exception text is shown; increasing `nlines`
enables a compact selection of stack frames for debugging.
"""
function _warn(err, backtrace)
    io = IOBuffer()
    println(io, err)
    nlines = 0
    for i in 1:min(nlines, length(backtrace))
        line = @sprintf("%s", backtrace[i])
        L = length(line)
        if L < 80
            println(io, line)
        else
            print(io, line[1:35])
            print(io, " ... ")
            println(io, line[(L - 35):L])
        end
    end
    # if length(backtrace) > nlines
    #     println(io, "...")
    # end
    return _warn(String(take!(io)))
end
