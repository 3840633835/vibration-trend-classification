#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from each .in file
in MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output), using the same stem.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  For a change, onset_time is a finite number inside the
input time range; otherwise it is null.

Method (all in log space, robust medians throughout):
  1. Split off low floor readings logged during inactive periods: the
     widest ratio gap between consecutive sorted values.  A gap >= 4.5x
     is floor at any position or share (a genuine step below ~6.7x is
     saved by the level test); a moderate gap (> 1.4x) is floor only
     when the low readings are interleaved through the series.
  2. Flag isolated sensor glitches with a 3-point median filter; glitches
     still count for the insufficient-data rules, but not for levels.
  3. Rules A (fewer than 15 active readings) and B (active span < 14 days)
     take precedence over any shape.  Rule C (a departure only in the
     last 2-5 readings, within 7 days) is checked next, before the
     change-point scan, so a tail is never read as a step or a rise.
  4. Find the best upward change point with a mean-based binary
     segmentation scan (prefix sums, O(n)); a change needs a strong
     statistic (score >= 5) and a real level move (>= 0.12 in log).
  5. Refine the onset by walking back from the change-point split
     until the smoothed curve drops to the baseline (the median of the
     first 6 readings) plus a noise bar, max(0.10, 1 sigma); the
     baseline is re-estimated from the prefix as the walk goes, capped
     at 0.20 log above the first-6 median so it cannot absorb a step's
     post level.  A pre-onset shoulder still fools this walk (dev-1,
     13 days early); a slope test and a level-jump test were tried and
     rejected (the slope explodes on the final burst and on an unmasked
     floor reading's recovery; the jump fires on baseline noise and on
     the shoulder).  For a genuinely accelerating rise the onset is
     then refit as the knee of a flat-then-quadratic curve, which
     recovers the true start of a slow-starting rise; linear,
     decelerating and two-stage rises keep the walk onset.
  6. Classify the change: a sustained peak in the first half of the
     post-onset segment followed by a recovery toward the baseline is
     a spike_recovery (a step's brief overshoot fails the sustained
     peak test); a post-split level that keeps climbing, by the thirds
     ratio or by a significant positive slope over its last 75%, is a
     sustained_rise; a flat post-split level is a step_stable.
  7. A short spike the scan diluted away is caught by a bump hunt.
  8. Otherwise no_change.

Python 3.13 standard library only.  Deterministic: no clock reads, no
randomness, no network.  The output directory is never chmodded.
"""

import json
import math
import os

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

# --- tuning constants (chosen on the 8 public examples + synthetic cases) ---
FLOOR_RATIO = 1.4        # min ratio gap that marks a floor/active split
FLOOR_GAP_BIG = 4.5      # a gap this wide is floor at any position/share
FLOOR_LEVEL = 0.15       # low-cluster median must be below this x p95
GLITCH_RESID = 0.5       # log distance from the 3-point median = glitch
SIGMA_FLOOR = 0.02       # min noise scale (log units)
SPLIT_SCORE_MIN = 5.0    # min change-point statistic
SPLIT_DELTA_MIN = 0.12   # min level move (log units) for a change
SPIKE_PEAK_MIN = 0.35    # min peak elevation above baseline (log units)
SPIKE_RECOVERY_FRAC = 0.5  # last level must have given back this much
RISE_RATIO = 0.35        # post-onset rise / step size that means "still rising"
RISE_SLOPE_T = 3.0       # min t-statistic of the late-post slope
RISE_SLOPE_MIN = 0.05    # min fitted late-post rise (log units)
RULE_C_TAIL_MIN = 2      # rule C needs 2..5 elevated tail readings
RULE_C_TAIL_MAX = 5
RULE_C_ELEV_MIN = 0.3    # min tail elevation (log units) for rule C
RULE_C_DAYS = 7.0        # rule C time window (days)


# --- small helpers -------------------------------------------------------

def _median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return xs[m]
    return 0.5 * (xs[m - 1] + xs[m])


def _p95(xs):
    xs = sorted(xs)
    if not xs:
        return 0.0
    return xs[min(len(xs) - 1, int(0.95 * len(xs)))]


def _prefix(y):
    p = [0.0]
    for v in y:
        p.append(p[-1] + v)
    return p


def _smooth3(y):
    """Centred 3-point running median (edges use 2 points).

    The median of three numbers is their sum minus the min and the max
    -- no sort and no list allocation per reading, which matters at
    n=30000 (the generic _median sorts a fresh list each call and
    costs ~0.3s across the pipeline).
    """
    n = len(y)
    out = []
    for i in range(n):
        if i == 0:
            a, b = y[0], y[1] if n > 1 else y[0]
            out.append(0.5 * (a + b))
        elif i == n - 1:
            a, b = y[n - 2], y[n - 1]
            out.append(0.5 * (a + b))
        else:
            a, b, c = y[i - 1], y[i], y[i + 1]
            out.append(a + b + c - min(a, b, c) - max(a, b, c))
    return out


# --- stage 1: floor / glitch separation ----------------------------------

def _floor_is_interleaved(timestamps, values, cut):
    """Is the low cluster (values <= cut) floor rather than a baseline?

    Two ways to tell:
      * scattered: high readings are mixed in among the low readings
        (at least 3 of them strictly between the first and last low
        reading) and the low readings span over half the series;
      * a single dip that returns to the same level: the high readings
        before the low block and after it agree within 0.2 log.
    A step's pre-change level fails both: it is a pure prefix, so no
    high reading falls inside its span, and there is no high level
    before it to agree with.
    """
    n = len(values)
    low_t = [timestamps[k] for k in range(n) if values[k] <= cut]
    high = [(timestamps[k], values[k]) for k in range(n) if values[k] > cut]
    if not low_t or not high:
        return False
    span = timestamps[-1] - timestamps[0]
    if span <= 0:
        return False
    between = sum(1 for ht, _ in high if min(low_t) < ht < max(low_t))
    if between >= 3 and max(low_t) - min(low_t) > 0.5 * span:
        return True
    before = [v for ht, v in high if ht < min(low_t)]
    after = [v for ht, v in high if ht > max(low_t)]
    if len(before) >= 3 and len(after) >= 3:
        # compare only the readings adjacent to the block, not all of
        # them: a step before the block mixes two levels into the
        # "before" median, which then disagrees with the "after" level
        # even though the block itself is a dip that returns to the
        # same level (s24: baseline 0.3, step to 0.8, floor block, back
        # to 0.8 -- the full "before" median is ~0.5, the adjacent
        # readings are 0.78 vs 0.75).
        b_adj = before[-5:]
        a_adj = after[:5]
        if abs(math.log(_median(b_adj)) - math.log(_median(a_adj))) < 0.2:
            return True
    return False


def _floor_mask(timestamps, values):
    """True where a reading is a low floor reading from an inactive period.

    Candidate splits are the ratio gaps between consecutive sorted values,
    tried widest first.  A split is a floor/active boundary when:
      * the low cluster sits far below the high level
        (median < FLOOR_LEVEL x p95) -- this is what saves a genuine
        large step, whose low level is 1/ratio of its high level, so a
        step below ~6.7x never qualifies;
      * the band just above the gap holds the active level (at least 4
        readings within 1.5x of the gap top) -- this rejects gaps inside
        the floor band, whose upper band is thin.
    Then two tiers:
      A. A gap >= FLOOR_GAP_BIG is floor at any position or share.
      B. A moderate gap (> FLOOR_RATIO) is floor only when the low
         readings are interleaved through the series (see
         _floor_is_interleaved).  A step's pre-change level is a pure
         prefix, so it never qualifies here.
    """
    import bisect

    n = len(values)
    sv = sorted(values)
    p95 = _p95(sv)
    gaps = []
    for i in range(n - 1):
        if sv[i] <= 0:
            continue
        r = sv[i + 1] / sv[i]
        if r > FLOOR_RATIO:
            gaps.append((r, i))
    gaps.sort(reverse=True)
    for ratio, i in gaps:
        low = sv[:i + 1]
        high = sv[i + 1:]
        if len(low) < 2 or len(high) < 2:
            continue
        if _median(low) >= FLOOR_LEVEL * p95:
            continue
        # density above the gap: the band just above it must hold the
        # active level (at least 4 readings within 1.5x of the gap top).
        # (There is deliberately no density test below the gap: the floor
        # band can span several x, and a restart transient can leave only
        # a couple of readings just below the true boundary.)
        lo = sv[i]
        hi = sv[i + 1]
        above = bisect.bisect_right(sv, hi * 1.5) - (i + 1)
        if above < 4:
            continue
        cut = lo
        if ratio >= FLOOR_GAP_BIG:
            return [v <= cut for v in values]
        # tier B: interleaved low readings only
        if _floor_is_interleaved(timestamps, values, cut):
            return [v <= cut for v in values]
    return [False] * n


def _flag_glitches(t, y):
    """True where a reading is an isolated sensor glitch.

    A reading far from its 3-point median whose immediate neighbours both
    agree with the smooth curve is a glitch.  Steps, ramps and multi-reading
    transients are not flagged: their neighbours move with them.
    Afterwards, flagged readings that cluster together (two or more within
    5 days at a similar level) are un-flagged: a sparse multi-reading
    elevation -- a short spike sampled thinly -- looks exactly like
    isolated glitches to the 3-point filter, but two glitches at the same
    level within days of each other are far less likely than one real
    short event.
    """
    n = len(y)
    s = _smooth3(y)
    flags = [False] * n
    for i in range(n):
        if abs(y[i] - s[i]) <= GLITCH_RESID:
            continue
        left_ok = i == 0 or abs(y[i - 1] - s[i - 1]) <= 0.25
        right_ok = i == n - 1 or abs(y[i + 1] - s[i + 1]) <= 0.25
        if left_ok and right_ok:
            flags[i] = True
    # un-flag clustered flagged readings (a real short event, not glitches)
    flagged = [i for i in range(n) if flags[i]]
    for a in range(len(flagged)):
        for b in range(a + 1, len(flagged)):
            i, j = flagged[a], flagged[b]
            if t[j] - t[i] > 5.0:
                break
            if abs(y[i] - y[j]) <= 0.3:
                flags[i] = False
                flags[j] = False
    return flags


def _noise_sigma(y):
    """Robust noise scale (log units) from 3-point median residuals."""
    n = len(y)
    if n < 3:
        return 0.05
    s = _smooth3(y)
    res = [y[i] - s[i] for i in range(n)]
    med = _median(res)
    mad = _median([abs(r - med) for r in res])
    return max(SIGMA_FLOOR, 1.4826 * mad)


# --- stage 2: change-point scan ------------------------------------------

def _best_split_up(p, a, b, min_pre, min_post, sigma, t=None,
                   min_pre_span=None, min_post_span=None):
    """Best upward split in y[a:b] by mean difference.

    Returns (score, k, delta) with the split between k-1 and k, or None.
    The score is the level move in noise units, weighted by segment sizes.
    """
    nseg = b - a
    if nseg < min_pre + min_post:
        return None
    best = None
    for k in range(a + min_pre, b - min_post + 1):
        if t is not None:
            if min_pre_span is not None and t[k - 1] - t[a] < min_pre_span:
                continue
            if min_post_span is not None and t[b - 1] - t[k] < min_post_span:
                continue
        m1 = (p[k] - p[a]) / (k - a)
        m2 = (p[b] - p[k]) / (b - k)
        d = m2 - m1
        if d <= 0:
            continue
        w = math.sqrt((k - a) * (b - k) / nseg)
        s = d * w / sigma
        if best is None or s > best[0]:
            best = (s, k, d)
    return best


def _refine_onset(t, y, k, sigma):
    """Find the onset by walking back from the change-point split.

    The walk stops where the smoothed curve first drops to the baseline
    (the median of the first 6 readings) plus a noise bar, max(0.10,
    1 sigma).  The baseline is re-estimated from the prefix as the walk
    goes, but capped at 0.20 log above the first-6 median: without the
    cap the re-estimation absorbs a step's post level and the walk
    stops at the split itself; with the cap it can absorb a slow drift
    but not a step.  A pre-onset shoulder (dev-1 sits ~0.25 log above
    its baseline for 12 days before the rise proper) still fools this
    walk -- it reports the shoulder, 13 days early -- and a slope or
    level-jump test was tried and rejected: the slope explodes on the
    final burst and on an unmasked floor reading's recovery, and a jump
    test fires on baseline noise and on the shoulder itself.  The walk
    is the most accurate of the three on the practice set (7/8 dev,
    46/54 synthetic), so it stays; a slow-starting accelerating rise
    is then refit by the knee.
    Returns (j, baseline) where j is the index of the last baseline
    reading (-1 if the series rises from the start).
    """
    n = len(y)
    m1 = _median(y[:6])
    if n < 12:
        return k - 1, m1
    s = _smooth3(y)
    thresh = max(0.10, 1.0 * sigma)
    j = k - 1
    steps = 0
    # Re-estimating the baseline from the prefix at every step is
    # O(n^2 log n) -- a median sort per step -- which takes 12s at
    # n=30000 against a 1.2-second cap.  But the refresh rate matters:
    # refreshing only every 50 steps leaves the baseline at its
    # first-6 value for the whole walk on a short series, so the walk
    # stops at dev-1's pre-onset shoulder (29.3) instead of near the
    # true onset, and the knee can no longer correct it.  So refresh
    # every step while the series is short (n <= 500, where the sorts
    # are cheap) and only every 50 steps on a long one.
    refresh_every = 1 if n <= 500 else 50
    while j >= 0 and s[j] > m1 + thresh:
        j -= 1
        steps += 1
        if steps % refresh_every == 0 and j >= 5:
            m_new = _median(y[:j + 1])
            if m_new < m1 + 0.20:
                m1 = m_new
    return j, m1


def _onset_time(t, j):
    """Onset time for a change whose last baseline reading is index j."""
    if j < 0:
        return t[0]
    if j + 1 >= len(t):
        return t[-1]
    v = 0.5 * (t[j] + t[j + 1])
    if v < t[0]:
        return t[0]
    if v > t[-1]:
        return t[-1]
    return v


# --- stage 3: shape classification ---------------------------------------

def _linfit_slope(t, y):
    """Least-squares slope of y on t, with its standard error.

    Returns (slope, se) or (None, None) when the fit is degenerate.
    """
    n = len(t)
    if n < 3:
        return (None, None)
    mt = sum(t) / n
    my = sum(y) / n
    sxx = sum((x - mt) ** 2 for x in t)
    if sxx <= 0:
        return (None, None)
    sxy = sum((t[i] - mt) * (y[i] - my) for i in range(n))
    slope = sxy / sxx
    sse = sum((y[i] - (my + slope * (t[i] - mt))) ** 2 for i in range(n))
    if n <= 2:
        return (slope, None)
    var = sse / (n - 2)
    if var <= 0:
        return (slope, 0.0)
    return (slope, math.sqrt(var / sxx))


def _classify_change(t, y, j, k, m_pre, sigma):
    """Classify a change whose last baseline reading is index j.

    The spike test works on the post-onset segment (from j): a sustained
    peak in its first half, then a recovery toward the baseline.  The
    peak is the max of the 3-point-smoothed curve, so a short spike is
    not washed out by a median the way a thirds split washes it out; a
    step's brief overshoot fails the sustained-peak test (under 3
    readings, under 3 days).  The rise/step test works on the post-split
    segment (from k, which sits past a step's ramp): a rise if the level
    keeps climbing, either by the thirds ratio or by a significant
    positive slope over the last 75% of the segment.
    """
    n = len(y)
    onset = _onset_time(t, j)
    # --- spike test (post-onset segment) ---
    post = y[j + 1:]
    post_t = t[j + 1:]
    if len(post) >= 3:
        sp = _smooth3(post)
        half = len(post) // 2 + 1
        peak = max(sp[:half])
        if peak - m_pre > SPIKE_PEAK_MIN:
            bar = m_pre + 0.5 * (peak - m_pre)
            pk = [i for i in range(half) if sp[i] > bar]
            if (
                len(pk) >= 2
                and post_t[pk[-1]] - post_t[pk[0]] >= 2.0
            ):
                last = _median(post[2 * len(post) // 3:])
                peak_lin = math.exp(peak)
                base_lin = math.exp(m_pre)
                last_lin = math.exp(last)
                if peak_lin > base_lin:
                    frac = (last_lin - base_lin) / (peak_lin - base_lin)
                else:
                    frac = 1.0
                # a step's brief overshoot is 1-2 readings and only
                # ~0.34 log above its plateau, so it fails the peak-to-
                # last drop; a genuine spike drops much further.
                if frac < SPIKE_RECOVERY_FRAC and peak - last > 0.35:
                    return ("spike_recovery", onset)
    # --- rise vs step (post-split segment) ---
    post_k = y[k:]
    post_k_t = t[k:]
    if len(post_k) < 3:
        return ("step_stable", onset)
    m_post = _median(post_k)
    step_size = m_post - m_pre
    if step_size <= 0:
        return ("step_stable", onset)
    m = len(post_k)
    cut1 = max(1, m // 3)
    cut2 = max(2, 2 * m // 3)
    thirds = [
        _median(post_k[:cut1]),
        _median(post_k[cut1:cut2]),
        _median(post_k[cut2:]),
    ]
    if thirds[2] - thirds[0] > RISE_RATIO * step_size:
        return ("sustained_rise", onset)
    start = m // 4
    late = post_k[start:]
    late_t = post_k_t[start:]
    if len(late) >= 5:
        slope, se = _linfit_slope(late_t, late)
        span = late_t[-1] - late_t[0]
        if (
            slope is not None
            and se is not None
            and se > 0
            and slope / se > RISE_SLOPE_T
            and slope * span > RISE_SLOPE_MIN
        ):
            return ("sustained_rise", onset)
    return ("step_stable", onset)


def _fit_knee(t, y, m_pre, tau):
    """Fit flat-at-m_pre before tau, quadratic after it.

    Returns (a, b, sse) or None when the fit is degenerate or the fitted
    curve would dip below the baseline right after the knee (a < 0) or
    decrease by the end of the series.
    """
    n = len(t)
    s11 = s12 = s22 = r1 = r2 = 0.0
    for i in range(n):
        if t[i] < tau:
            continue
        u = t[i] - tau
        d = y[i] - m_pre
        s11 += u * u
        s12 += u * u * u
        s22 += u * u * u * u
        r1 += u * d
        r2 += u * u * d
    det = s11 * s22 - s12 * s12
    if det <= 0:
        return None
    a = (r1 * s22 - r2 * s12) / det
    b = (s11 * r2 - s12 * r1) / det
    if a < 0:
        # a slightly negative initial slope is usually noise on a
        # slow-starting rise; clamp it to a pure quadratic rather than
        # rejecting the whole knee, which threw away the good fits.
        if s22 <= 0:
            return None
        a = 0.0
        b = r2 / s22
    t_end = t[-1] - tau
    if a + 2 * b * t_end < -0.01:
        return None
    sse = 0.0
    for i in range(n):
        if t[i] < tau:
            sse += (y[i] - m_pre) ** 2
        else:
            u = t[i] - tau
            sse += (y[i] - m_pre - a * u - b * u * u) ** 2
    return (a, b, sse)


def _knee_onset(t, y, m_pre, t_max):
    """Refine a rise's onset by fitting flat-then-quadratic.

    The model is flat at m_pre before the knee tau and a quadratic
    m_pre + a*u + b*u^2 (u = t - tau) after it.  A linear rise is the
    b = 0 case, an accelerating rise the a = 0 case, and a two-stage
    rise sits between them; the walk-back threshold, by contrast, stops
    wherever the early rise first crosses a fixed noise bar, which for
    a slow-starting rise is days or weeks after the true knee.  tau is
    searched over the reading times (and their midpoints) up to t_max,
    the walk's onset, and the tau with the smallest squared error wins.
    Returns (tau, sse); falls back to (t_max, inf) when no fit is
    admissible.
    """
    n = len(t)
    if n < 8:
        return (t_max, float("inf"))
    # A series can hold 30,000 readings, and the fit below is O(n) per
    # candidate tau over O(n) candidates -- O(n^2), minutes at n=30000
    # against a 1.2-second cap.  The knee is a coarse shape feature, so
    # subsample a long series to 900 evenly spaced readings (always
    # keeping the first and last) before fitting; the tau spacing that
    # leaves is ~4 days over a 3650-day range, and the best grid tau
    # sits within half a spacing of the true knee, inside the 4-day
    # onset tolerance.  Short series are fitted exactly as before.
    # The midpoints are dropped for a subsampled series: at 900 points
    # they would double the candidate count for no real gain.
    subsampled = False
    if n > 900:
        step = (n - 1) / 899.0
        idx = [round(i * step) for i in range(900)]
        idx = sorted(set(idx))
        t = [t[i] for i in idx]
        y = [y[i] for i in idx]
        n = len(t)
        subsampled = True
    cands = set()
    for x in t:
        if x <= t_max:
            cands.add(x)
    cands.add(t_max)
    if not subsampled:
        for i in range(n - 1):
            mid = 0.5 * (t[i] + t[i + 1])
            if mid <= t_max:
                cands.add(mid)
    best = None
    for tau in sorted(cands):
        fit = _fit_knee(t, y, m_pre, tau)
        if fit is None:
            continue
        if best is None or fit[2] < best[1]:
            best = (tau, fit[2])
    if best is None:
        return (t_max, float("inf"))
    tau = best[0]
    if tau < t[0]:
        tau = t[0]
    if tau > t[-1]:
        tau = t[-1]
    return (tau, best[1])


# --- stage 4: short spikes and rule C ------------------------------------

def _bump_hunt(t, y, sigma):
    """Catch a short spike the change-point scan dilutes away.

    Looks for a contiguous block of >= 3 readings clearly above the
    baseline that later returns to it.  Returns (label, onset) or None.
    """
    n = len(y)
    if n < 15:
        return None
    s = []
    for i in range(n):
        lo = i - 2 if i >= 2 else 0
        hi = i + 3 if i + 3 <= n else n
        s.append(_median(y[lo:hi]))
    base = _median(y)
    best = None
    i = 0
    while i < n:
        if s[i] > base + 0.3:
            j = i
            while j + 1 < n and s[j + 1] > base + 0.3:
                j += 1
            if best is None or (j - i) > (best[1] - best[0]):
                best = (i, j)
            i = j + 1
        else:
            i += 1
    if best is None:
        return None
    a, b = best
    if b - a + 1 < 3 or t[b] - t[a] < 2:
        return None
    tail = y[max(0, n - 7):]
    if _median(tail) - base > 0.15:
        return None
    if a < 6 or t[a - 1] - t[0] < 10:
        return None
    if n - a < 7 or t[-1] - t[a] < 14:
        return None
    j, m_pre = _refine_onset(t, y, a, sigma)
    return ("spike_recovery", _onset_time(t, j))


def _rule_c_tail(at, gidx, gy, sigma):
    """Rule C: a clear upward departure only in the last 2-5 readings.

    at is the active timestamps (glitches included); gidx maps glitch-free
    indices back to active indices; gy is the glitch-free log values.
    Returns (fired, first_tail_active_index).  The elevated suffix is
    counted against a strict bar (baseline + max(0.3, 3 sigma)) so that
    slightly elevated pre-tail readings and baseline readings in a final
    burst do not inflate the tail past 5 readings.  The pre-tail segment
    must be flat, so a genuine earlier change is never overridden.
    """
    n = len(gy)
    if n < 15:
        return (False, -1)
    base = _median(gy[:max(6, n // 2)])
    bar = base + max(RULE_C_ELEV_MIN, 3 * sigma)
    m = 0
    while m < n and gy[n - 1 - m] > bar:
        m += 1
    if m < RULE_C_TAIL_MIN or m > RULE_C_TAIL_MAX:
        return (False, -1)
    tail = gy[n - m:]
    pre = gy[:n - m]
    if len(pre) < 6:
        return (False, -1)
    b = _median(pre)
    if _median(tail) - b < max(RULE_C_ELEV_MIN, 3 * sigma):
        return (False, -1)
    if tail[-1] - b < 2 * sigma:
        return (False, -1)  # decaying: a restart transient, not a departure
    early = _median(gy[:max(6, n // 3)])
    if abs(_median(tail) - early) < 2 * sigma:
        return (False, -1)  # a return to an earlier high regime
    if _median(pre[-7:]) - b > 0.25 or _median(pre[:max(6, len(pre) // 2)]) - b > 0.25:
        return (False, -1)  # an earlier sustained elevation, not tail-only
    t_first_tail = at[gidx[n - m]]
    t_last_pre = at[gidx[n - m - 1]]
    mid = 0.5 * (t_last_pre + t_first_tail)
    if at[gidx[-1]] - mid >= RULE_C_DAYS:
        return (False, -1)
    return (True, gidx[n - m])


# --- main solve -----------------------------------------------------------

def solve_case(timestamps, values):
    """Classify one series.  Returns (label, onset_time or None)."""
    if len(timestamps) != len(values) or len(timestamps) < 4:
        return ("insufficient_data", None)
    # stage 1a: floor readings off; the rest are "active"
    floor = _floor_mask(timestamps, values)
    at = [timestamps[i] for i in range(len(values)) if not floor[i]]
    av = [values[i] for i in range(len(values)) if not floor[i]]
    n_active = len(at)
    # rules A and B take precedence over any shape
    if n_active < 15:
        return ("insufficient_data", None)
    if at[-1] - at[0] < 14:
        return ("insufficient_data", None)
    # stage 1b: glitches out of the level estimation (kept for counts)
    y = [math.log(v) for v in av]
    flags = _flag_glitches(at, y)
    gidx = [i for i in range(n_active) if not flags[i]]
    gt = [at[i] for i in gidx]
    gy = [y[i] for i in gidx]
    if len(gy) < 8:
        return ("insufficient_data", None)
    sigma = _noise_sigma(gy)
    n = len(gy)
    # stage 1c: rule C first.  A departure confined to the last 2-5
    # readings is insufficient_data even though the change-point scan
    # would read the same tail as a step or a rise; the flat-pre check
    # inside the rule keeps a genuine earlier change from being
    # overridden.
    fired, _tail_idx = _rule_c_tail(at, gidx, gy, sigma)
    if fired:
        return ("insufficient_data", None)
    p = _prefix(gy)
    # stage 2: best upward change point, with the confirmation sizes
    up = _best_split_up(p, 0, n, 6, 7, sigma, t=gt,
                        min_pre_span=10, min_post_span=14)
    if up is not None:
        score, k, _dmean = up
        delta_med = _median(gy[k:]) - _median(gy[:k])
        if score >= SPLIT_SCORE_MIN and delta_med >= SPLIT_DELTA_MIN:
            j, m_pre = _refine_onset(gt, gy, k, sigma)
            pre_n = j + 1
            post_n = n - (j + 1)
            pre_span = gt[j] - gt[0] if j >= 0 else 0.0
            post_span = gt[-1] - gt[j + 1] if j + 1 < n else 0.0
            if pre_n >= 5 and pre_span >= 9 and post_n >= 6 and post_span >= 12:
                label, onset = _classify_change(gt, gy, j, k, m_pre, sigma)
            else:
                # the walk overshot: fall back to the scan split itself
                j2 = k - 1
                m_pre2 = _median(gy[:k])
                label, onset = _classify_change(gt, gy, j2, k, m_pre2, sigma)
                j, m_pre = j2, m_pre2
            if label == "sustained_rise":
                # The walk stops where the early rise first clears a
                # fixed noise bar, which for a slow-starting rise is far
                # after the true knee; refit the knee from the shape.
                # Trust the knee only for a genuinely accelerating rise:
                # the slope of the second half of the post-onset segment
                # must clearly exceed the first half's.  A two-stage rise
                # (flat middle), a linear rise and a decelerating rise do
                # not accelerate, the walk is already accurate for them,
                # and a free quadratic can wander days early by fitting
                # their concavity.  Also require the knee to be far
                # earlier than the walk and its fit clearly better than a
                # fit anchored at the walk's onset.
                base_knee = min(_median(gy[:6]), m_pre)
                t_max = gt[j + 1] if j + 1 < n else gt[-1]
                knee_tau, knee_sse = _knee_onset(gt, gy, base_knee, t_max)
                walk_fit = _fit_knee(gt, gy, base_knee, t_max)
                walk_sse = walk_fit[2] if walk_fit is not None else float("inf")
                # accelerating test: split the post-split segment into 5
                # equal-time parts.  It must start at the change-point
                # split k, not at the jump onset j: the jump fires in
                # the middle of the rise, so the segment after it is
                # only the steep tail (its slope is roughly constant
                # and the test would fail even for a genuinely
                # accelerating rise); the segment from the split sees
                # the whole rise including the slow start, so its
                # parts genuinely steepen.  A two-stage rise has a flat
                # middle part, and a linear or decelerating rise does
                # not steepen.  Only an accelerating rise gets the knee
                # fit: for the others the jump onset above is already
                # accurate, and a free quadratic can wander days early
                # by fitting their concavity or a pre-onset shoulder.
                accel = False
                post_j = gy[k:]
                post_jt = gt[k:]
                if len(post_j) >= 15:
                    t0, t1 = post_jt[0], post_jt[-1]
                    width = (t1 - t0) / 5.0 if t1 > t0 else 0.0
                    part_slopes = []
                    ok = width > 0
                    for p in range(5):
                        lo_t = t0 + p * width
                        hi_t = t0 + (p + 1) * width
                        idx = [
                            m for m in range(len(post_j))
                            if lo_t <= post_jt[m] < hi_t
                            or (p == 4 and post_jt[m] == t1)
                        ]
                        if len(idx) < 3:
                            ok = False
                            break
                        s, _e = _linfit_slope(
                            [post_jt[m] for m in idx],
                            [post_j[m] for m in idx],
                        )
                        if s is None:
                            ok = False
                            break
                        part_slopes.append(s)
                    if ok and len(part_slopes) == 5:
                        avg = sum(part_slopes) / 5.0
                        # compare the average slope of the last two
                        # parts against the first two: a genuinely
                        # accelerating rise steepens overall, a two-stage
                        # rise has a flat middle part, a linear rise is
                        # flat and a decelerating rise flattens.  Do not
                        # require every part to be positive -- a dip in
                        # the middle of a rise (dev-1's third part is
                        # negative) is real data, not a different shape.
                        first2 = (part_slopes[0] + part_slopes[1]) / 2.0
                        last2 = (part_slopes[3] + part_slopes[4]) / 2.0
                        if avg > 0 and last2 > 1.3 * first2:
                            accel = True
                if (
                    accel
                    and knee_tau < onset - 10.0
                    and knee_sse < 0.9 * walk_sse
                ):
                    onset = knee_tau
            return (label, onset)
    # stage 3: short spike the scan diluted away
    bump = _bump_hunt(gt, gy, sigma)
    if bump is not None:
        return bump
    return ("no_change", None)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(
        f for f in os.listdir(in_dir) if f.endswith(".in")
    )
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.load(fh)
        label, onset = solve_case(case["timestamps"], case["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
