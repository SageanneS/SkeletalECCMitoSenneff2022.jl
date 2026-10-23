"""
Stimulus protocols.

A `Stimulus` answers "is a pulse on at time t" in constant time, and can hand
the solver the exact pulse edges so it never steps over one.
"""

"""
    Stimulus(; frequency, amplitude, width, start, stop)

A rectangular pulse train.

- `frequency` in Hz. The Figure 2 conditions are 1, 40 and 125 Hz. At 1 Hz only
  a single pulse falls inside the 500 ms window, which is the twitch condition.
- `amplitude` in nA. The Figure 2 configuration uses 410.
- `width` pulse duration in ms.
- `start` time of the first pulse in ms.
- `stop` time after which no further pulses are delivered, in ms. `Inf` for a
  train that runs for the whole simulation.
"""
Base.@kwdef struct Stimulus{T}
    frequency::T = 40.0
    amplitude::T = 410.0
    width::T = 0.6
    start::T = 0.0
    stop::T = Inf
end

"""
    twitch(; kwargs...)

A single pulse. Equivalent to the 1 Hz column of Figure 2 over a window shorter
than the interpulse interval, but expressed directly.
"""
twitch(; amplitude = 410.0, width = 0.6, start = 0.0) =
    Stimulus(; frequency = 0.0, amplitude, width, start, stop = start + width)

"""
    period(s::Stimulus)

Interpulse interval in ms, or `Inf` for a single pulse.
"""
period(s::Stimulus) = s.frequency > 0 ? 1000 / s.frequency : Inf

"""
    (s::Stimulus)(t)

Injected current at time `t` in ms.
"""
function (s::Stimulus{T})(t) where {T}
    (t < s.start || t > s.stop) && return zero(T)
    p = period(s)
    phase = isfinite(p) ? mod(t - s.start, p) : t - s.start
    return phase <= s.width ? s.amplitude : zero(T)
end

"""
    pulse_times(s::Stimulus, tspan)

Onset times of every pulse within `tspan`, for handing to a solver callback so
that steps land on pulse edges rather than stepping across them.
"""
function pulse_times(s::Stimulus, tspan)
    t0, t1 = tspan
    last_pulse = min(s.stop, t1)
    p = period(s)
    isfinite(p) || return filter(t -> t0 <= t <= t1, [s.start])
    starts = s.start:p:last_pulse
    return filter(t -> t0 <= t <= t1, collect(starts))
end

"""
    edge_times(s::Stimulus, tspan)

Both onsets and offsets, so the solver resolves the full rectangular pulse.
"""
function edge_times(s::Stimulus, tspan)
    ons = pulse_times(s, tspan)
    offs = filter(t -> t <= tspan[2], ons .+ s.width)
    return sort!(unique!(vcat(ons, offs)))
end
