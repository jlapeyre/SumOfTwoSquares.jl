struct TimeoutError <: Exception
    seconds::Float64
end

function with_timeout(f, args...; timeout::Real=1.0)
    ch = Channel{Any}(1)
    task = @async try
        put!(ch, (:ok, f(args...)))
    catch e
        put!(ch, (:err, e))
    end
    deadline = time() + timeout
    while true
        if isready(ch)
            tag, payload = take!(ch)
            tag === :ok && return payload
            throw(payload)                 # rethrow function error
        end
        if time() ≥ deadline
            schedule(task, InterruptException(), error = true)
            throw(TimeoutError(timeout))
        end
        yield()  # be cooperative
    end
end

function with_timeout_default(f, args...; timeout::Real=1.0, default=nothing)
    try
        return with_timeout(f, args...; timeout=timeout)
    catch e
        e isa TimeoutError && return default
        rethrow()
    end
end

macro timeout(seconds, expr_to_run, expr_when_fails=nothing)
    quote
        timer = Channel{Timer}(1)
        tsk = @task begin
            x = $(esc(expr_to_run))
            close(take!(timer))
            x
        end
        schedule(tsk)

        put!(timer, Timer($(esc(seconds))) do timer
            istaskdone(tsk) || schedule(tsk, InterruptException(); error=true)
        end)

        try
            fetch(tsk)
        catch _
            $(esc(expr_when_fails))
        end
    end
end
