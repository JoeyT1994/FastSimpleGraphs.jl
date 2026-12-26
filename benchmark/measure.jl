# The smallest of many timings of `f()`, in microseconds, and the kilobytes it allocates.
# Out of line, and with the result used, so that the compiler cannot skip any of the work.
@noinline call(f) = f()
function elapsed(f, repeats)
    start = time_ns()
    for _ in 1:repeats
        Base.donotdelete(call(f))
    end
    return (time_ns() - start) / repeats
end

function measure(f; budget = 0.5)
    f()
    bytes = @allocated f()
    # repeat quick calls within one sample, so that the clock resolves them
    repeats = 1
    while repeats * elapsed(f, repeats) < 1.0e5
        repeats *= 2
    end
    best, start = Inf, time()
    while time() - start < budget
        best = min(best, elapsed(f, repeats))
    end
    return best / 1000, bytes / 1024
end
