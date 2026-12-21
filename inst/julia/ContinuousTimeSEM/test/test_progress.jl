# The progress line's formatting rules (progress.jl).
#
# These exist because the rules are about what is *not* printed, and nothing
# else in the suite would notice them coming back. The optimiser's line used to
# extrapolate a time remaining against `maxiter` -- a cap the fit never reaches
# -- and on a fit that converged at iteration 307 of 1000 the last thing on
# screen was "13.6s at this rate" 0.27s before it finished, a 51x overestimate.
# It also showed "297/1000", inviting a completion fraction that meant nothing.
#
# So: `_progress_optimise` prints elapsed and never an estimate, and carries a
# denominator only when the cap is close enough to be a real risk. `_progress_line`
# keeps its estimate, because the sampler's total is reached exactly.

using Printf

# Capture what a reporter writes. `overwrite=false` keeps each update on its own
# line, which is what makes the text testable at all.
#
# `stderr`, because that is where the engine writes: R's `stderr()` is where
# `message()` goes, so a front end that styles R's messages styles these too.
# See `_console()` in progress.jl.
#
# Through a temp file rather than an IOBuffer: `redirect_stderr` takes a real
# stream, and an IOBuffer raises `MethodError: no method matching
# (::Base.RedirectStdStream)(::IOBuffer)`.
function _capture_progress(f::Function)
    path, io = mktemp()
    try
        redirect_stderr(io) do
            f()
            flush(stderr)
        end
        close(io)
        return read(path, String)
    finally
        isopen(io) && close(io)
        rm(path; force=true)
    end
end

_optimise_reporter(; label="optimise") =
    ContinuousTimeSEM.CTSEMProgress(true; label=label, overwrite=false)

@testset "the optimiser's line never estimates a time remaining" begin
    text = _capture_progress() do
        p = _optimise_reporter()
        ContinuousTimeSEM._progress_optimise(p, 297, 1000, "logpost -1232.52")
    end
    # The whole point: no extrapolation against a cap the fit will not reach.
    @test !occursin("at this rate", text)
    @test !occursin("left", text)
    # Elapsed and the count are what replace it, and neither can be wrong.
    @test occursin("297", text)
    @test occursin("logpost -1232.52", text)
    # The iteration rate went when the convergence estimate arrived: a rate is
    # for multiplying by a count of work remaining, and this line prints no
    # count of work remaining. See `_progress_optimise`.
    @test !occursin("/s", text)
    # And nothing is printed in its place unless a percentage is passed.
    @test !occursin("est.", text)
end

@testset "the sampler's line keeps its estimate" begin
    text = _capture_progress() do
        p = ContinuousTimeSEM.CTSEMProgress(true; label="sampling", overwrite=false)
        ContinuousTimeSEM._progress_line(p, 188, 200, "logp -253.32";
            elapsed=3.0)
    end
    # `ndraws` is reached exactly, so extrapolating to it is sound here.
    @test occursin("at this rate", text)
    @test occursin("188/200", text)
end

@testset "the denominator appears only when the cap is a real risk" begin
    # Below half the cap: a bare count, because "34/1000" reads as 3% done when
    # the fit is in fact about to converge.
    below = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(), 34, 1000)
    end
    @test occursin("34 iter", below)
    @test !occursin("34/1000", below)

    # At and past half, running out of iterations is the story.
    at_half = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(), 500, 1000)
    end
    @test occursin("500/1000", at_half)
    @test !occursin("500 iter", at_half)
end

@testset "a budget stage always shows its denominator" begin
    # The prior warm-up runs its cap of 10 every time, so "3/10" is honest at
    # every iteration even though 3 is well below half.
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(label="prior warm-up"),
            3, 10; budget=true)
    end
    @test occursin("3/10", text)
    @test !occursin("3 iter", text)
    @test !occursin("at this rate", text)
end

@testset "the printed counter does not rewind" begin
    # The backtracking fallback is a second Optim run whose callback counts from
    # one again, which printed "prior warm-up 2/10" and then "1/10" -- a fit that
    # looks like it lost its place. The work did continue, so the count is held.
    p = _optimise_reporter()
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(p, 36, 1000)
        ContinuousTimeSEM._progress_optimise(p, 1, 1000)
        ContinuousTimeSEM._progress_optimise(p, 40, 1000)
    end
    lines = filter(!isempty, split(text, '\n'))
    @test length(lines) == 3
    @test occursin("36 iter", lines[1])
    # Held at 36 rather than rewound to 1.
    @test occursin("36 iter", lines[2])
    @test occursin("40 iter", lines[3])
    @test p.shown == 40
end

@testset "_progress_break ends an in-place line" begin
    # The engine's own `verbose` messages share a stream with the progress line
    # -- deliberately, see `_console()` -- and a carriage-returned line has no
    # newline on it, so they landed inside it: "|g| 2.70e+02ctsem_optimize:
    # Hager-Zhang stopped...".
    p = ContinuousTimeSEM.CTSEMProgress(true; label="optimise", overwrite=true)
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(p, 10, 1000)
        ContinuousTimeSEM._progress_break(p)
        print(ContinuousTimeSEM._console(), "a message")
    end
    @test endswith(text, "\na message")
    # Not reset to zero: the cursor is already on a fresh line, so the next
    # update must not add a leading newline and leave a blank one.
    @test p.lines == 1

    # A disabled or non-overwriting reporter has no open line to close.
    quiet = ContinuousTimeSEM.CTSEMProgress(false; label="optimise")
    @test _capture_progress() do
        ContinuousTimeSEM._progress_break(quiet)
    end == ""
end

# One iteration of the estimate, the way the optimiser's callback feeds it.
pct(c, g, v, i) = ContinuousTimeSEM._convergence_percent!(c, g, v, i)

@testset "the convergence estimate is sgd.R's formula, on each stopping rule" begin
    # `sgd.R:405`:
    #   100 * (1 - log(current/tol) / log(worst/tol))
    # with `worst` the running maximum. Same expression here, applied to each
    # of the rules that can end the run and reported at the largest -- the fit
    # stops at the first of them, so the nearest one is the answer.
    reference(cur, worst, tol) = 100 * (1 - log(cur / tol) / log(worst / tol))
    # No cap, and an objective held constant, so the gradient is the only rule
    # with anything to say.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    # The first value is the worst by definition, so the fit starts at zero.
    @test pct(c, 361.8, 1.0, 0) == 0.0
    @test pct(c, 0.6775, 1.0, 1) ≈ reference(0.6775, 361.8, 1e-8)
    @test pct(c, 1.423e-8, 1.0, 2) ≈ reference(1.423e-8, 361.8, 1e-8)
end

@testset "the objective change is measured against representability" begin
    # The rule that actually ends these fits. `f_reltol` is 0, so Optim stops
    # when the objective does not change at all -- a test against floating
    # point, which is why `eps` is the target and why the change is relative:
    # a log likelihood of 1e4 stops moving at an absolute change of about
    # 1e-12 and one of 1e0 at about 1e-16.
    reference(cur, worst, tol) = 100 * (1 - log(cur / tol) / log(worst / tol))
    # A NaN gradient throughout and no cap, so nothing else contributes.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    @test isnan(pct(c, NaN, 10000.0, 0))     # no previous value to difference
    @test pct(c, NaN, 10000.5, 1) == 0.0     # relative change 5e-5, the worst
    # Formed by the same subtractions the code performs, so the comparison is
    # of the formula rather than of two roundings of it.
    worst = abs(10000.5 - 10000.0) / 10000.5
    reached = pct(c, NaN, 10000.5000005, 2)  # relative change 5e-11
    @test reached ≈ reference(abs(10000.5000005 - 10000.5) / 10000.5000005,
        worst, eps(Float64))
    @test 0 < reached < 100
    # An objective that stops moving at all is the criterion being met.
    @test pct(c, NaN, 10000.5000005, 3) == 100.0
end

@testset "an objective that never moved is not a finished fit" begin
    # A zero change is below every tolerance, so without a span to measure it
    # against it would read as 100%. An optimiser that never left its starting
    # values is what `stalled` reports, and this must not call it done.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(c, 500.0, 42.0, 0)
    @test pct(c, 500.0, 42.0, 1) == 0.0
    @test pct(c, 500.0, 42.0, 9) == 0.0
end

@testset "the estimate reaches 100% by the end of a real fit" begin
    # The failure this replaced: the last line printed before a 3-latent,
    # 200-subject fit finished said 57%, because the span it measured ran to a
    # gradient tolerance the fit never came near. Replayed from that fit's own
    # trace, every tenth iteration of its 163.
    objective = [10317.9524178767, 10217.3078068983, 10193.9941406737,
        10189.5725227199, 10182.5364050262, 10182.0478018210, 10181.5687317403,
        10181.5553910265, 10181.5467725789, 10181.5466753965, 10181.5466101665,
        10181.5466095434, 10181.5466095117, 10181.5466093666, 10181.5466093647,
        10181.5466093554, 10181.5466093553, 10181.5466093549, 10181.5466093549]
    gradient = [2151.92, 432.722, 369.166, 477.719, 96.8261, 51.8264, 35.4359,
        29.8755, 4.63298, 3.77903, 0.110864, 0.0427213, 0.0425068, 0.0340242,
        0.039661, 0.00582792, 0.00688205, 0.000867507, 0.00104081]
    iteration = [0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130,
        140, 150, 160, 163]
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8, 1000)
    seen = [pct(c, gradient[i], objective[i], iteration[i])
            for i in eachindex(objective)]
    @test seen[1] == 0.0
    @test seen[end] == 100.0
    @test all(diff(seen) .>= 0)
    # And late rather than early: the estimate that replaced this one reads
    # 90% only in the last sixth of the fit.
    @test findfirst(>=(90.0), seen) > length(seen) - 5
    # Not by way of the gradient, which is where the old reading stopped.
    g = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    gradonly = [pct(g, gradient[i], 1.0, iteration[i]) for i in eachindex(gradient)]
    @test gradonly[end] < 70
end

@testset "the iteration cap is a floor, not the measure" begin
    # It can only raise the estimate: the other rules are normally well ahead
    # of it, and a fit grinding toward the cap is the one case where nothing
    # else has anything to promise.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8, 100)
    pct(c, 1e3, 42.0, 0)
    @test pct(c, 1e3, 42.0, 40) == 40.0
    # A cap of zero means "not known", and contributes nothing.
    d = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(d, 1e3, 42.0, 0)
    @test pct(d, 1e3, 42.0, 40) == 0.0
end

@testset "a new worst rebases the scale rather than leaving the range" begin
    # `sgd.R` does the same with `lpdiff1`: a value worse than any seen becomes
    # the new baseline, so the reported number stays a fraction of a span that
    # actually contains the current value.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(c, 1.447, 1.0, 0)
    pct(c, 0.3, 1.0, 1)
    @test c.worst_gradient == 1.447
    # Iteration 2 of the nearly-unidentified fit: the line search lengthens its
    # step and the gradient overshoots every value seen so far.
    pct(c, 3.387, 1.0, 2)
    @test c.worst_gradient == 3.387
    # Still in range, and still a percentage.
    @test 0 <= c.best <= 100
end

@testset "the reported percentage never goes backwards" begin
    # Optim hands the callback a raw per-iteration gradient norm, unlike the
    # window-smoothed quantity `sgd.R` feeds the same formula. Measured over
    # eight fits, the unclamped number stepped backwards on up to 51% of
    # iterations, by as much as 9.9 points. The best reached is what is shown.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    # The gradient trace of the two-latent fit's first six iterations, which
    # rises twice.
    seen = Float64[1.551, 1.043, 1.384, 0.7369, 1.074, 0.3661]
    reported = [pct(c, seen[i], 1.0, i - 1) for i in eachindex(seen)]
    @test all(diff(reported) .>= 0)
    # Held, not recomputed: iteration 3's 1.384 is worse than iteration 2's
    # 1.043, so the raw formula would have fallen there.
    @test reported[3] == reported[2]
    # The raw gradient is on the same line, so a fit going backwards is still
    # visible; only the estimate is held.
    @test reported[end] > reported[1]
end

@testset "the estimate is 100% at the criterion and needs no log of zero" begin
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(c, 12.0, 1.0, 0)
    @test pct(c, 1e-8, 1.0, 1) == 100.0
    # A gradient that underflows to exactly zero is the normal end of a healthy
    # fit, and `log(0/tol)` would be -Inf. Reached before the logarithm.
    d = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(d, 12.0, 1.0, 0)
    @test pct(d, 0.0, 1.0, 1) == 100.0
    # And past it, rather than beyond 100.
    e = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(e, 12.0, 1.0, 0)
    @test pct(e, 1e-14, 1.0, 1) == 100.0
end

@testset "no estimate is reported when there is nothing to estimate against" begin
    # `NaN` here means "say nothing", and `_progress_optimise` then prints no
    # field at all -- the failure this whole line exists to avoid is a
    # plausible number.
    c = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    @test isnan(pct(c, NaN, NaN, 0))
    @test isnan(pct(c, Inf, NaN, 1))
    @test isnan(pct(c, -1.0, NaN, 2))
    # `g_tol = 0` asks for an exactly zero gradient, which no span can be
    # measured against; with a constant objective and no cap there is nothing
    # else to report.
    z = ContinuousTimeSEM.CTSEMConvergence(0.0)
    @test isnan(pct(z, 1.0, 42.0, 0))
    @test isnan(pct(z, 1.0, 42.0, 1))
    # A bad iteration does not destroy an estimate already earned.
    d = ContinuousTimeSEM.CTSEMConvergence(1e-8)
    pct(d, 100.0, 1.0, 0)
    good = pct(d, 1e-3, 1.0, 1)
    @test isnan(pct(d, NaN, NaN, 2))
    @test pct(d, 1e-3, 1.0, 3) == good
end

@testset "the percentage appears on the line, labelled as an estimate" begin
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(), 297, 1000,
            "logpost -1232.52"; percent=38.4)
    end
    @test occursin("38% est.", text)
    # Where a reader looks for "how far": immediately after the counter, ahead
    # of the elapsed time.
    @test findfirst("38% est.", text)[1] < findfirst("logpost", text)[1]
    # A NaN percentage prints nothing rather than "NaN%".
    absent = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(), 297, 1000,
            "logpost -1232.52"; percent=NaN)
    end
    @test !occursin("est.", absent)
    @test !occursin("NaN", absent)
end

@testset "a budget stage keeps its exact fraction and gets no estimate" begin
    # The prior warm-up runs its cap of 10 every time, so "3/10" is already
    # correct. Replacing a right denominator with an estimated one is the
    # mistake this whole file exists to prevent, so the caller passes NaN and
    # the line carries the fraction alone.
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(label="prior warm-up"),
            3, 10; budget=true, percent=NaN)
    end
    @test occursin("3/10", text)
    @test !occursin("est.", text)
end

@testset "the line does not grow wide enough to wrap" begin
    # A wrapped line cannot be overwritten in place: a carriage return goes to
    # the start of the last visual row and leaves the earlier ones as debris.
    # The widest optimiser line is the Laplace one, which carries an inner-mode
    # count as well.
    text = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(_optimise_reporter(), 297, 1000,
            @sprintf("logpost %11.2f", -1232.52),
            @sprintf("|g| %9.2e", 3.98e-13),
            @sprintf("inner %d/%d", 120, 120); percent=38.4)
    end
    @test maximum(length, split(strip(text, '\n'), '\n')) <= 100
end

@testset "durations read at the magnitude they are" begin
    @test ContinuousTimeSEM._duration(12.4) == "12.4s"
    @test ContinuousTimeSEM._duration(64) == "1m 04s"
    @test ContinuousTimeSEM._duration(7500) == "2h 05m"
    # Never negative, whatever the arithmetic upstream produced.
    @test ContinuousTimeSEM._duration(-5) == "0.0s"
end

# A line can be handed to the caller instead of printed, so that R can deliver
# it through its own condition system -- which is what a console styles. The
# engine keeps the line's content either way; only its delivery moves.
@testset "a sink receives the line instead of the stream" begin
    seen = Tuple{String,String}[]
    p = ContinuousTimeSEM.CTSEMProgress(true; label="optimise", overwrite=true,
        sink=(text, kind) -> push!(seen, (String(text), String(kind))))
    # Nothing reaches the stream while a sink is taking the lines.
    printed = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(p, 10, 1000)
        ContinuousTimeSEM._progress_break(p)
        ContinuousTimeSEM._progress_optimise(p, 20, 1000)
        ContinuousTimeSEM._progress_done(p, "20 iterations")
    end
    @test isempty(strip(printed))
    @test [kind for (_, kind) in seen] == ["update", "break", "update", "done"]
    @test occursin("optimise", seen[1][1])
    @test occursin("10 iter", seen[1][1])
    @test seen[2][1] == ""
    @test occursin("done in", seen[4][1])
    @test occursin("20 iterations", seen[4][1])
    # The line handed over carries no carriage return or padding: those are the
    # display's business, and only the display knows whether its console has a
    # cursor to move.
    @test !any(occursin(ContinuousTimeSEM.CARRIAGE, text) for (text, _) in seen)
end

@testset "a sink that fails is dropped rather than taking the fit with it" begin
    calls = Ref(0)
    p = ContinuousTimeSEM.CTSEMProgress(true; label="optimise", overwrite=false,
        sink=(text, kind) -> (calls[] += 1; error("the display went away")))
    printed = _capture_progress() do
        ContinuousTimeSEM._progress_optimise(p, 10, 1000)
        ContinuousTimeSEM._progress_optimise(p, 20, 1000)
    end
    # Called once, disabled, and the second line printed normally -- so a fit
    # whose front end dies keeps reporting rather than failing.
    @test calls[] == 1
    @test p.sink === nothing
    @test occursin("disabled", printed)
    @test occursin("20 iter", printed)
end

# A sample of 60 hours wrote 80 lines: each stage closed one of its own, and
# each check of the stopping rule printed another (2026-12-21).
@testset "a sampling run writes one line" begin
    P = ContinuousTimeSEM
    seen = Tuple{String,String}[]
    sink = (text, kind) -> (push!(seen, (String(text), String(kind))); nothing)
    record = (nchains=4, ndraws=250, min_ess=80.0, worst_rhat=1.05, ndivergent=2)
    line = P.CTSEMSampleLine(true; sink=sink, earlier=7200.0)
    learning = P._sample_stage(line, "learning the map")
    P._progress_line(learning, 115, 455)
    P._progress_done(learning, "455 iterations")
    @test P._sample_detail(line, "  what a window found") === nothing
    refit = P._sample_stage(line, "refitting the map")
    P._progress_line(refit, 10, 400)
    line.status = P._sample_status(85.8, 1.0504)
    chains = P._ChainsReport(line, 4, 0, 90)
    line.draws = 160
    for c in 1:4
        h = P._chain_handle(chains, c)
        P._chain_begin!(h, false)
        P._chain_report!(h, false, 7, -278619.16; depth=5.0)
        P._chain_end!(h)
    end
    P._chains_done!(chains)
    P._sample_note!(line, "  a problem to hear of")
    @test all(k -> k == "update", last.(seen))
    P._sample_line_done!(line, record)
    @test last.(seen)[(end - 2):end] == ["done", "break", "done"]
    updates = first.(filter(s -> s[2] == "update", seen))
    # Counted on from the draws before this batch, with the last check's
    # reading and the run's time, the first window's (`earlier`) included.
    @test occursin("sampling 167 draws a chain | div 0 | min ESS 86 | R-hat 1.050 | 2h 00m elapsed",
        updates[end])
    @test maximum(length, updates) <= P._SAMPLE_LINE_WIDTH
    closing = seen[findlast(s -> occursin("done in", s[1]), seen)][1]
    @test occursin("sampling done in 2h 00m | 4 chains of 250 draws | min ESS 86 | R-hat 1.050 | div 2",
        closing)
    @test seen[end][1] == "  a problem to hear of"

    # A stage's own text that leaves no room for the last check's goes without.
    empty!(seen)
    line(rpad("  a long stage", 80), "update")
    @test !occursin("min ESS", seen[1][1]) && occursin("elapsed", seen[1][1])

    # `details` prints what a stage found, between updates.
    empty!(seen)
    P._sample_detail(P.CTSEMSampleLine(true; overwrite=false, sink=sink, details=true),
        "  window ", 1)
    @test seen == [("  window 1", "done")]

    # In a log, where every line stays, updates come a twentieth of the run
    # apart: two hours in, the second of these is six minutes early.
    empty!(seen)
    log = P.CTSEMSampleLine(true; overwrite=false, sink=sink, earlier=7200.0)
    log("  one", "update"); log("  two", "update")
    @test length(seen) == 1

    # A run inside another's (tempered SMC's kept draws) writes on its line.
    @test P._sample_line(true, true, line, false) === line
end

@testset "a slow count gives the time each takes" begin
    text = _capture_progress() do
        P = ContinuousTimeSEM
        p = P.CTSEMProgress(true; label="learning the map", overwrite=false)
        P._progress_line(p, 10, 20; elapsed=1000.0)
        # Of the 10, 5 were done before the clock started.
        P._progress_line(p, 10, 20; elapsed=1000.0, before=5)
        # No time has passed, so there is no rate to give.
        P._progress_line(p, 1, 20; elapsed=0.0)
    end
    @test occursin("1m 40s each", text)
    @test occursin("3m 20s each", text)
    @test !occursin("0.0/s", text)
    @test !occursin("Inf", text)
end
