# Methodology — vibration trend classification

Entry for make.fun competition
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`
($20, winner takes all, 10 hidden tests, 10 points each, 100 total).
One file, `main.py`, Python 3.13 standard library only. Deterministic:
same input -> byte-identical output, no network, no clock reads, no
randomness.

## Problem

Input: one UTF-8 JSON line per case, keys `timestamps` and `values`,
equal-length arrays of 4 to 30,000 elements; times finite, strictly
increasing elapsed days in [0, 3650]; values finite positive amplitudes
<= 1,000,000. Output: one UTF-8 JSON line, exactly
`{"label", "onset_time"}`. Labels: `sustained_rise` (baseline keeps
rising to the end), `step_stable` (persistent higher plateau),
`spike_recovery` (a genuine multi-reading, multi-day elevation that
recovers), `no_change`, `insufficient_data`. For a change, `onset_time`
must be within 4 days of the closed interval between the adjacent
active readings bracketing the true onset; otherwise `null`.

The hard parts are the confounders the brief names: inactive periods
that log low floor readings or no readings at all, restart transients,
recurring operating levels that mask or mimic changes, isolated sensor
glitches, daily/weekly cycles, heavy-tailed and correlated noise, and
gaps of days to weeks. Plus rules A/B/C for insufficient data, and a
1.2-second cap per case at up to 30,000 readings.

## Method (all in log space, robust medians throughout)

1. **Floor split.** The values are bimodal in every case that has
   floor readings: a clear ratio gap separates the floor band
   (~0.02–0.20) from the active level. Candidate gaps between
   consecutive sorted values are tried widest first. A split is a
   boundary when the low cluster's median is < 0.15 x p95 (this saves
   a genuine step below ~6.7x, whose low level is 1/ratio of its high
   level) AND at least 4 readings sit within 1.5x above the gap top
   (rejects gaps inside the sparse floor band). Tier A: gap >= 4.5x
   is floor at any position/share. Tier B: gap > 1.4x is floor only
   when the low readings are interleaved — scattered through the
   series, or a single dip whose adjacent high readings before and
   after agree within 0.2 log. A step's pre-change level is a pure
   prefix, so it fails both. (The dip test must compare only the
   readings adjacent to the block: a step before the block mixes two
   levels into a whole-block median and the test fails even though the
   block is a genuine dip — that was the s24 bug.)
2. **Glitch flag.** A 3-point centred median residual in log space
   > 0.5 with both neighbours' residuals <= 0.25 marks an isolated
   glitch. Glitches are excluded from level estimation but KEPT for
   the rules A/B counts and timestamps. Clustered flagged readings
   (>= 2 within 5 days and within 0.3 log) are un-flagged: a sparse
   multi-reading elevation looks like isolated glitches to the
   3-point filter.
3. **Rules A/B, then C.** A: fewer than 15 active readings. B: last
   active time minus first active time < 14 days. Either takes
   precedence regardless of shape. C is checked next, before the
   change-point scan (the scan would otherwise read a tail as a step
   or a rise): a clear upward departure only at the very end, 2–5
   elevated active readings, and under 7 days from the midpoint
   between the last pre-departure reading and the first elevated tail
   reading to the last active timestamp.
4. **Change-point scan.** Mean-based binary segmentation with prefix
   sums, O(n). Needs score >= 5 and median delta >= 0.12 log, with
   >= 6 readings spanning >= 10 days before and >= 7 spanning
   >= 14 days after; the confirmation is relaxed at the refined
   onset (>= 5 spanning >= 9 days before, >= 6 spanning >= 12 days
   after) and falls back to the split point if it fails.
5. **Onset refinement.** Walk back from the split until the smoothed
   curve drops to the baseline (median of the first 6 readings) plus
   a noise bar, max(0.10, 1 sigma); the baseline is re-estimated from
   the prefix as the walk goes, capped at 0.20 log above the first-6
   median so it cannot absorb a step's post level. A slope test and a
   level-jump test were tried and rejected: the slope explodes on the
   final burst (many readings at one timestamp) and on an unmasked
   floor reading's recovery, and the jump fires on baseline noise and
   on a pre-onset shoulder.
6. **Classification.** A spike test on the post-onset segment
   (smoothed peak in the first half > baseline + 0.35, sustained >= 2
   readings spanning >= 2 days, recovery fraction < 0.5, and a
   peak-to-last drop > 0.35 — a step's brief overshoot is ~0.34 log
   above its plateau, so it fails the last test). A rise/step test on
   the post-split segment (past a step's ramp): a rise if the last
   third exceeds the first by > 0.35 x the step size, or a significant
   positive slope over the last 75% (t > 3 and fitted rise > 0.05 log).
7. **Knee refit for accelerating rises.** Flat-then-quadratic fit,
   tau searched over reading times and midpoints up to the walk's
   onset; a < 0 is clamped to 0 and b refit; end-slope rejection
   relaxed to < -0.01. Used only for `sustained_rise` when the accel
   test passes (the post-split segment split into 5 equal-time parts;
   the average slope of the last two parts exceeds 1.3x the first
   two's — a two-stage rise has a flat middle part and is blocked,
   and a dip in the middle of a rise does not block it) AND the knee
   is > 10 days earlier than the walk onset AND its SSE is < 0.9x the
   walk-anchored SSE. This is what recovers dev-1: the walk stops at
   the pre-onset shoulder (29.3), the knee refits to the true onset
   (42.0869, exact).
8. **Bump hunt fallback.** A short spike the scan diluted away
   (5-point median, run > base + 0.3 log, >= 3 readings spanning
   >= 2 days, recovery in the last 7 readings). Else `no_change`.

## Speed (the 1.2-second cap)

The first version took over 2 minutes at n = 30,000. Three fixes,
all verified not to change the small-n results:

- The knee fit is O(candidates x readings). A long series is
  subsampled to 900 evenly spaced readings before fitting (tau
  spacing ~4 days over a 3650-day range, inside the 4-day onset
  tolerance); midpoints are dropped for a subsampled series.
- The walk's baseline re-estimation is a median sort per step,
  O(n^2 log n). It refreshes every step while n <= 500 (where the
  sorts are cheap and the rate matters — refreshing only every 50
  steps breaks dev-1) and every 50 steps on a long series.
- The 3-point running median is computed arithmetically
  (a + b + c - min - max) instead of sorting a fresh list per reading.

After the fixes a 30,000-reading accelerating rise runs in 0.62 s
and a 30,000-reading step in ~0.04–1.2 s, inside the cap.

## Measured results

Scored with the kit's own checker
(`examples/reference/checker/main.ts`, node22).

| Suite | Result |
|---|---|
| Kit practice set (dev-1 … dev-8, house checker) | **8/8 pass** |
| Own synthetic stress suite (54 cases) | **47/54 pass** |
| Largest case (30,000 readings) | 0.62 s / case |

Dev examples covered: an accelerating rise with a pre-onset shoulder
(dev-1, onset 42.0869 exact), a flat series with a 69.6-day gap
(dev-2), insufficient data by rule B (dev-3), a 24% step with an
early overshoot and a floor block (dev-4, onset 74.088), a flat
series with a floor block (dev-5), a step with a finite ramp
(dev-6, onset 50.99), a spike with recovery across a 41-day gap
(dev-7, onset 38.99), and an alternating floor/active series
(dev-8). All 8 pass, label and onset.

The synthetic suite is my own generator (seed 20261129,
`tests/gen-synth.py`, deterministic): rises (linear, accelerating,
decelerating, two-stage), steps (abrupt, ramped, across an inactive
period), spikes, no-change with floor blocks and transients, and
insufficient-data cases by each of rules A, B and C. It is harsher
than the real generator in places — its floor band is uniform
0.02–0.12, which creates up to 2x internal gaps, and its
accelerating rises total 0.6–1.8 log over 60+ days, which are nearly
undetectable early. The 7 remaining misses: s12/s13/s15/s17
(accelerating rises, onset 16–26 days late — the knee does not fire
or fires on the wrong bend), s16 (a decelerating rise read as a
step — the rise test does not fire when the post segment flattens),
s18 (a two-stage rise, onset 9 days late — the knee is correctly
blocked by the accel guard but the walk is late), s32 (a sparse
spike read as a step — its spike readings are thinly sampled).

## Files

- `main.py` — the entry (stdlib only, deterministic).
- `test_determinism.sh` — runs main.py twice over the kit's 8
  practice inputs and requires byte-identical outputs.
- `README.md`, `METHODOLOGY.md` (this file), `LICENSE` (MIT).
