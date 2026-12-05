#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one irregularly sampled vibration series (timestamps in elapsed days,
positive amplitudes) and classifies its underlying trend, estimating the
start of any lasting or temporary change.

Method (all in log space, where multiplicative changes are additive):
  * Split off low "floor" readings (inactive periods log a low level) by the
    largest log-gap in the sorted values, with guards so a genuine level
    shift (a step) is not mistaken for a floor.
  * Drop isolated glitches: a reading far from its 7-reading rolling median
    with no locally-elevated reading nearby is a glitch; a spike peak has a
    spike-mate nearby and a step edge has elevated post-step readings, so
    both survive. Low outliers are always dropped.
  * Rules A/B/C for insufficient_data (too few active readings, too short an
    active span, or a departure only in the last few readings).
  * Change detection on the cleaned series: a smoothed rise (max 7-day rise,
    end-vs-start level) gates the smoothed branch; a raw run of >=2
    consecutive elevated readings with a confirmed recovery catches narrow
    spikes the smoothing would dilute.
  * Spike vs step vs rise: a spike peaks well above its end level and
    recovers; a rise keeps climbing (hockey fit beats the step fit, or a
    strong post-kink slope); otherwise it is a step.
  * Onsets: spike = midpoint between the last pre-run reading and the first
    run reading; step = the step-fit changepoint; rise = the kink of a
    continuous two-line fit on the 21-reading smoothed series (the
    pre-onset baseline is allowed its own slope, so a cycle upswing or a
    gentle drift is not mistaken for the rise).
  * A detected change is only confirmed if enough readings span enough days
    on both sides of the onset; an unconfirmed tail departure is
    insufficient_data, an unconfirmed mid-series bump is no_change.

Standard library only. Deterministic: same input bytes give same output
bytes. Fast: O(n log k) rolling medians, O(n) fits; ~0.35 s at n=30000.
"""
import bisect
import json
import math
import os
import statistics
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


# ---------------------------------------------------------------- utilities
def rolling_median(ys, k=7):
    """Centered rolling median via a bisect-maintained sorted window."""
    n = len(ys)
    out = [0.0] * n
    h = k // 2
    win = sorted(ys[:min(n, h + 1)])

    def med():
        m = len(win)
        return win[m // 2] if m % 2 else 0.5 * (win[m // 2 - 1] + win[m // 2])

    for i in range(n):
        lo = i - h
        hi = i + h + 1
        if i > 0:
            if lo - 1 >= 0:
                j = bisect.bisect_left(win, ys[lo - 1])
                del win[j]
            if hi - 1 < n:
                bisect.insort(win, ys[hi - 1])
        out[i] = med()
    return out


def _prefix(ts, ys):
    """Prefix sums of 1, t, t^2, y, t*y, y^2 for O(1) segment sums."""
    P = [[0.0] * 6]
    for t, y in zip(ts, ys):
        p = P[-1][:]
        p[0] += 1
        p[1] += t
        p[2] += t * t
        p[3] += y
        p[4] += t * y
        p[5] += y * y
        P.append(p)
    return P


# ---------------------------------------------------------------- floor split
def floor_split(t, v):
    """Return the indices of the active (non-floor) readings.

    The floor is a low level logged during inactive periods. Split at the
    largest log-gap in the sorted values, but a time-separated level shift
    (a genuine step) must not be split: it has no active reading before the
    low cluster starts, is not interleaved with the active readings, spans
    >= 14 days of active data, and has a modest level ratio (< 6x).
    """
    n = len(v)
    if n < 8:
        return list(range(n))
    lv = sorted(math.log(x) for x in v)
    cands = []
    for j in range(len(lv) - 1):
        if j + 1 >= 0.75 * n:
            break
        g = lv[j + 1] - lv[j]
        if g > 0.4:
            below = lv[:j + 1]
            above = lv[j + 1:]
            ratio = math.exp(statistics.median(above) - statistics.median(below))
            if ratio >= 2.5:
                cands.append((g, j + 1, ratio))
    cands.sort(reverse=True)
    for g, cnt, ratio in cands:
        thr = math.exp((lv[cnt - 1] + lv[cnt]) / 2)
        act = [i for i, x in enumerate(v) if x >= thr]
        low = [i for i, x in enumerate(v) if x < thr]
        if len(low) < 3:
            continue  # isolated lows are glitches, not a floor; try next gap
        if low and act:
            # A pre-step low level starts at the series start (no active
            # reading before it) and is confined to the early part. A floor
            # is either a block with active readings before it, or
            # interleaved with the active readings throughout.
            low_min_t = min(t[i] for i in low)
            act_before_low = any(t[i] < low_min_t for i in act)
            act_t = sorted(t[i] for i in act)
            act_p25 = act_t[len(act_t) // 4]
            frac_low_late = sum(1 for i in low if t[i] > act_p25) / len(low)
            interleaved = frac_low_late >= 0.3
            if not act_before_low and not interleaved:
                hi_t = sorted(t[i] for i in act)
                t_bulk = hi_t[min(2, len(hi_t) - 1)]
                span_hi = hi_t[-1] - t_bulk
                if span_hi >= 14 and len(act) >= 7 and ratio < 6.0:
                    return list(range(n))  # level shift = a step, not a floor
        return act
    return list(range(n))


# ---------------------------------------------------------------- glitches
def remove_glitches(ts, ys):
    """Drop isolated outliers from the log series (indices to keep).

    A reading deviating > 0.8 ln from its 7-reading rolling median is a
    glitch unless it is a spike peak or step edge: a spike peak has a
    spike-mate (another reading locally elevated > 0.2 ln) within +-5 days,
    and a step edge has elevated post-step readings nearby. Low outliers
    are never a spike peak or step edge, so they are always dropped.
    """
    sm = rolling_median(ys, 7)
    dev = [abs(y - s) for y, s in zip(ys, sm)]
    elevated = [ys[i] - sm[i] > 0.2 for i in range(len(ys))]
    keep = []
    n = len(ys)
    for j in range(n):
        if dev[j] <= 0.8:
            keep.append(j)
            continue
        if ys[j] < sm[j]:
            continue  # low outlier: never a spike peak or step edge
        has_mate = False
        k = j - 1
        while k >= 0 and ts[j] - ts[k] <= 5:
            if elevated[k]:
                has_mate = True
                break
            k -= 1
        if not has_mate:
            k = j + 1
            while k < n and ts[k] - ts[j] <= 5:
                if elevated[k]:
                    has_mate = True
                    break
                k += 1
        if has_mate:
            keep.append(j)
    return keep


# ---------------------------------------------------------------- fits
def step_fit(ts, ys):
    """Best two-constant fit; returns (tau, level_before, level_after, sse)."""
    n = len(ts)
    sy = [0.0]
    syy = [0.0]
    for y in ys:
        sy.append(sy[-1] + y)
        syy.append(syy[-1] + y * y)

    def sse_seg(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        s = sy[b] - sy[a]
        ss = syy[b] - syy[a]
        return ss - s * s / m

    best = None
    for k in range(2, n - 1):
        s = sse_seg(0, k) + sse_seg(k, n)
        if best is None or s < best[0]:
            best = (s, k)
    s, k = best
    return ts[k], sy[k] / k, (sy[n] - sy[k]) / (n - k), s


def hockey_fit(ts, ys):
    """Best constant-then-line fit; returns (tau, level, slope, sse)."""
    n = len(ts)
    P = _prefix(ts, ys)

    def seg(a, b):
        return [P[b][j] - P[a][j] for j in range(6)]

    def sse_const(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        s = seg(a, b)
        return s[5] - s[3] * s[3] / m

    def sse_line(a, b):
        m = b - a
        if m < 2:
            return 0.0
        s = seg(a, b)
        sxx = s[2] - s[1] * s[1] / m
        if sxx <= 1e-12:
            return sse_const(a, b)
        sxy = s[4] - s[1] * s[3] / m
        return s[5] - s[3] * s[3] / m - sxy * sxy / sxx

    best = None
    for k in range(2, n - 2):
        s = sse_const(0, k) + sse_line(k, n)
        if best is None or s < best[0]:
            best = (s, k)
    s, k = best
    p = seg(k, n)
    m = n - k
    sxx = p[2] - p[1] * p[1] / m
    sxy = p[4] - p[1] * p[3] / m
    slope = sxy / sxx if sxx > 1e-12 else 0.0
    return ts[k], seg(0, k)[3] / k, slope, s


def twoline_kink(ts, ys):
    """Continuous piecewise-linear fit: line before tau, line after tau,
    meeting at tau. Returns (tau, slope_before, slope_after, sse).
    O(n) via prefix sums; the 3x3 normal system is solved in closed form
    (its matrix has a block structure)."""
    n = len(ts)
    P = _prefix(ts, ys)

    def seg(a, b):
        return [P[b][j] - P[a][j] for j in range(6)]

    tot = seg(0, n)
    tot_y = tot[3]
    tot_y2 = tot[5]
    best = None
    for k in range(3, n - 2):
        tau = ts[k]
        pre = seg(0, k)
        post = seg(k, n)
        m1 = pre[0]
        su1 = pre[1] - tau * m1
        su21 = pre[2] - 2 * tau * pre[1] + tau * tau * m1
        suy1 = pre[4] - tau * pre[3]
        m2 = post[0]
        su2 = post[1] - tau * m2
        su22 = post[2] - 2 * tau * post[1] + tau * tau * m2
        suy2 = post[4] - tau * post[3]
        if su21 <= 1e-12 or su22 <= 1e-12:
            continue
        den = n - su1 * su1 / su21 - su2 * su2 / su22
        if abs(den) < 1e-9:
            continue
        a = (tot_y - su1 * suy1 / su21 - su2 * suy2 / su22) / den
        b1 = (suy1 - a * su1) / su21
        b2 = (suy2 - a * su2) / su22
        sse = tot_y2 - (a * tot_y + b1 * suy1 + b2 * suy2)
        if best is None or sse < best[0]:
            best = (sse, tau, b1, b2)
    if best is None:
        # Degenerate series (all times identical): fall back to mid-span.
        return ts[n // 2], 0.0, 0.0, float("inf")
    return best[1], best[2], best[3], best[0]


def max_rise_over_window(ts, sm, days=7):
    """Largest rise of the smoothed series over any window of `days`."""
    best = 0.0
    n = len(ts)
    j = 0
    for i in range(n):
        if j <= i:
            j = i + 1
        while j < n and ts[j] - ts[i] < days:
            j += 1
        if j < n:
            r = sm[j] - sm[i]
            if r > best:
                best = r
    return best


# ---------------------------------------------------------------- classifier
def _change_shape(ct, cy):
    """Detect a change on the clean log series. Returns a dict or None."""
    n = len(ct)
    if n < 15:
        return None
    sm7 = rolling_median(cy, 7)
    span_c = ct[-1] - ct[0]
    if span_c < 14:
        return None

    def win(sm, frac0, frac1):
        vals = [s for tt, s in zip(ct, sm)
                if frac0 * span_c <= tt - ct[0] <= frac1 * span_c]
        return statistics.median(vals) if vals else sm[0]

    early7 = win(sm7, 0, 0.25)
    late7 = win(sm7, 0.75, 1.0)
    peak7 = max(sm7)
    d_end = late7 - early7
    d_peak = peak7 - early7
    m7 = max_rise_over_window(ct, sm7, 7)
    # Raw spike run FIRST (before the smoothed gate, which dilutes narrow
    # spikes): >= 2 consecutive clean readings, median >= base + 0.35 ln,
    # spanning >= 1 day, no internal gap > 7 days, with a real recovery
    # (>= 5 readings spanning >= 7 days) back near the baseline afterwards.
    base_l = statistics.median(cy)
    j = 0
    best_run = None
    while j < n:
        if cy[j] > base_l + 0.15:
            k = j
            while k < n and cy[k] > base_l + 0.15:
                k += 1
            run_med = statistics.median(cy[j:k])
            max_gap = max((ct[q + 1] - ct[q] for q in range(j, k - 1)),
                          default=0)
            if (k - j >= 2 and ct[k - 1] - ct[j] >= 1 and max_gap <= 7
                    and run_med >= base_l + 0.35):
                after = cy[k:]
                if len(after) >= 5 and ct[-1] - ct[k] >= 7:
                    rec_med = statistics.median(after[:max(3, len(after) // 2)])
                    if abs(rec_med - base_l) < 0.35:
                        if best_run is None or run_med > best_run[0]:
                            best_run = (run_med, j, k)
            j = k
        else:
            j += 1
    if best_run is not None:
        _, j, k = best_run
        pre_t = ct[j - 1] if j > 0 else ct[j]
        onset = (pre_t + ct[j]) / 2
        return {"label": "spike_recovery", "onset": onset,
                "d_end": d_end, "d_peak": d_peak}
    is_change = (m7 >= 0.14 and d_peak >= 0.12) or (d_end >= 0.30)
    if not is_change:
        return None
    # Smoothed spike: peak well above the end level, with recovery after it.
    if d_peak >= 0.12 and d_end < 0.6 * d_peak:
        pk_i = sm7.index(peak7)
        after = cy[pk_i + 1:]
        rec = False
        if len(after) >= 3:
            rec_med = statistics.median(
                after[-min(len(after), max(3, len(after) // 2)):])
            rec = abs(rec_med - early7) < 0.35
        if rec:
            cthr = early7 + 0.25 * (peak7 - early7)
            onset = None
            for tt, s in zip(ct, sm7):
                if s > cthr:
                    onset = tt
                    break
            return {"label": "spike_recovery", "onset": onset,
                    "d_end": d_end, "d_peak": d_peak}
    tau_s, _, _, sse_s = step_fit(ct, cy)
    _, _, slope, sse_h = hockey_fit(ct, cy)
    # Rise vs step: the hockey fit must beat the step fit clearly, or
    # moderately with a strong post-kink slope. Slope alone cannot decide:
    # a ramped step also has a positive post slope. One two-line call on
    # the 21-reading smoothed series gives both the post-kink slope and
    # the kink (onset).
    sm21 = rolling_median(cy, 21)
    tau_tl, _, slope2, _ = twoline_kink(ct, sm21)
    if slope > 0 and (sse_h < 0.7 * sse_s
                      or (sse_h < 0.9 * sse_s and slope2 > 0.02)):
        return {"label": "sustained_rise", "onset": tau_tl,
                "d_end": d_end, "d_peak": d_peak}
    return {"label": "step_stable", "onset": tau_s,
            "d_end": d_end, "d_peak": d_peak}


def _validated(shape, ct, cy, series_end=None):
    """A detected change needs enough pre/post data (the generator's own
    confirmed-change requirements, loosened for onset error).
    Returns 'ok', 'thin_post' (change at the very end -> insufficient_data)
    or 'thin_pre' (change at the very start, or a mid-series bump whose
    post data ends well before the series end -> no_change)."""
    if shape is None or shape["onset"] is None:
        return 'thin_pre'
    on = shape["onset"]
    pre = [tt for tt in ct if tt < on]
    post = [tt for tt in ct if tt >= on]
    if len(post) < 6 or (post and post[-1] - post[0] < 10):
        if series_end is not None and post and post[-1] < series_end - 2:
            return 'thin_pre'
        return 'thin_post'
    if len(pre) < 4 or (pre and pre[-1] - pre[0] < 7):
        return 'thin_pre'
    return 'ok'


def classify(t, v):
    """Classify one series. Returns (label, onset_or_None, reason)."""
    act = floor_split(t, v)
    at = [t[j] for j in act]
    av = [v[j] for j in act]
    if len(at) == 0:
        return ("insufficient_data", None, "no active readings")
    span = at[-1] - at[0]
    if len(at) < 15:
        return ("insufficient_data", None, "rule A count=%d" % len(at))
    if span < 14:
        return ("insufficient_data", None, "rule B span=%.1fd" % span)
    ly = [math.log(x) for x in av]
    keep = remove_glitches(at, ly)
    ct = [at[j] for j in keep]
    cy = [ly[j] for j in keep]
    n = len(ct)
    # Rule C: a departure only in the last 2-5 elevated readings, with the
    # midpoint between the last pre-departure reading and the first tail
    # reading < 7 days before the last active reading.
    base = statistics.median(cy[:max(3, int(0.7 * n))])
    diffs = [abs(cy[i + 1] - cy[i]) for i in range(n - 1)]
    mad = statistics.median(diffs) if diffs else 0.1
    thr = base + max(0.15, 3 * mad * 1.4826 / math.sqrt(2))
    run = 0
    for j in range(n - 1, -1, -1):
        if cy[j] > thr:
            run += 1
        else:
            break
    if 2 <= run <= 5:
        first_tail = n - run
        t_first_tail = ct[first_tail]
        pre = [x for x in at if x < t_first_tail]
        t_pre = pre[-1] if pre else ct[0]
        mid = (t_pre + t_first_tail) / 2
        gap_before = t_first_tail - t_pre
        tail_level = statistics.median(cy[first_tail:])
        sm7 = rolling_median(cy, 7)
        earlier_max = max(sm7[:first_tail]) if first_tail > 0 else -1e9
        is_restart = gap_before > 14
        is_return = earlier_max >= tail_level - 0.1
        if at[-1] - mid < 7 and not is_restart and not is_return:
            pre_shape = _change_shape(ct[:first_tail], cy[:first_tail])
            if (pre_shape is not None
                    and _validated(pre_shape, ct[:first_tail],
                                   cy[:first_tail], at[-1]) == 'ok'):
                return (pre_shape["label"], pre_shape["onset"],
                        "earlier confirmed change before rule-C tail")
            return ("insufficient_data", None,
                    "rule C tail=%d mid-gap=%.1fd" % (run, at[-1] - mid))
    shape = _change_shape(ct, cy)
    if shape is None:
        return ("no_change", None, "no significant departure")
    val = _validated(shape, ct, cy, at[-1])
    if val == 'thin_post':
        return ("insufficient_data", None,
                "unconfirmed change %s (post too thin)" % shape["label"])
    if val == 'thin_pre':
        return ("no_change", None,
                "unconfirmed change %s (pre too thin)" % shape["label"])
    return (shape["label"], shape["onset"],
            "d_end=%.2f d_peak=%.2f" % (shape["d_end"], shape["d_peak"]))


# ---------------------------------------------------------------- entry point
def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    if not os.path.isdir(in_dir):
        return 0
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        with open(os.path.join(in_dir, fn), "r", encoding="utf-8") as f:
            data = json.load(f)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset, _why = classify(t, v)
        if onset is not None:
            onset = min(max(onset, t[0]), t[-1])
            if not math.isfinite(onset):
                onset = None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
