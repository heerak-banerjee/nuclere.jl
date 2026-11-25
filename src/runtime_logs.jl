module RuntimeLogs

using Dates
using Logging

export log_runtime!,
       log_activity!,
       log_test!,
       reset_test_log!,
       reset_runtime_log!,
       reset_activity_log!,
       get_runtime_log,
       get_activity_log,
       get_test_log,
       warn_once!

const _RUNTIME_LOG = NamedTuple[]
const _ACTIVITY_LOG = NamedTuple[]
const _TEST_LOG = NamedTuple[]
const _WARN_COUNTS = Dict{String,Int}()
const _WARN_SUPPRESSED = Set{String}()
const _RUNTIME_LOG_LIMIT = 500
const _ACTIVITY_LOG_LIMIT = 1000
const _TEST_LOG_LIMIT = 2000

_timestamp() = Dates.now(Dates.UTC)

function _push_bounded!(buffer::Vector{NamedTuple}, entry::NamedTuple, limit::Int)
    push!(buffer, entry)
    excess = length(buffer) - limit
    excess > 0 && deleteat!(buffer, 1:excess)
    return nothing
end

function log_runtime!(level::Symbol, message::AbstractString; context::NamedTuple=NamedTuple())
    _push_bounded!(_RUNTIME_LOG, (timestamp=_timestamp(), level=level, message=String(message), context=context), _RUNTIME_LOG_LIMIT)
    return nothing
end

function log_activity!(message::AbstractString; context::NamedTuple=NamedTuple())
    _push_bounded!(_ACTIVITY_LOG, (timestamp=_timestamp(), message=String(message), context=context), _ACTIVITY_LOG_LIMIT)
    return nothing
end

function log_test!(message::AbstractString; context::NamedTuple=NamedTuple())
    _push_bounded!(_TEST_LOG, (timestamp=_timestamp(), message=String(message), context=context), _TEST_LOG_LIMIT)
    return nothing
end

function reset_test_log!()
    empty!(_TEST_LOG)
    return nothing
end

function reset_runtime_log!()
    empty!(_RUNTIME_LOG)
    empty!(_WARN_COUNTS)
    empty!(_WARN_SUPPRESSED)
    return nothing
end

function reset_activity_log!()
    empty!(_ACTIVITY_LOG)
    return nothing
end

get_runtime_log() = copy(_RUNTIME_LOG)
get_activity_log() = copy(_ACTIVITY_LOG)
get_test_log() = copy(_TEST_LOG)

function warn_once!(key::AbstractString, message::AbstractString; context::NamedTuple=NamedTuple())
    count = get!(_WARN_COUNTS, key, 0) + 1
    _WARN_COUNTS[key] = count
    if count == 1
        @warn message context
        log_runtime!(:warn, message; context=context)
        return
    end
    if !(key in _WARN_SUPPRESSED)
        suppressed_message = "Further warnings suppressed for '$key'."
        @warn suppressed_message context
        log_runtime!(:warn, suppressed_message; context=context)
        push!(_WARN_SUPPRESSED, key)
    end
    return
end

end # module RuntimeLogs
