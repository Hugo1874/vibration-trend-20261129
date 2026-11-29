"""Vibration trend classification and onset estimation.

Reads every .in file in MAKEFUN_INPUT_DIR (default /input): one JSON line with
keys "timestamps" and "values". Writes the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output): one JSON line {"label", "onset_time"}.

Method (robust statistics throughout):
  1. Split off inactive "floor" readings: a low cluster separated from the
     active levels by a large multiplicative gap in the sorted values.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data regardless of shape.
  3. Drop isolated single-reading glitches for shape analysis (their
     timestamps still count as active readings).
  4. Persistent change: scan for the first split whose following windows sit
     at least 15% above the preceding median and stay up through the end.
     Confirmable splits (>=6 pre readings spanning >=10 days, >=7 post
     readings spanning >=14 days) become step_stable or sustained_rise
     (post-onset segment still rising in its last third). An end departure
     that cannot be confirmed (rule C / ambiguous zone) is
     insufficient_data.
  5. Otherwise look for a spike: an episode whose smoothed level clears the
     baseline envelope, then recovers toward the baseline.
  6. Nothing found: no_change.
Onset is the midpoint between the last baseline-level reading and the first
reading of the departure, so it may fall inside a sampling gap.
"""

import json
import os
import sys
from bisect import insort
from statistics import median

CHANGE_LABELS = ("sustained_rise", "step_stable", "spike_recovery")


def split_floor(values):
    """Return the floor cutoff: values <= cutoff are inactive readings.

    Finds the largest multiplicative gap between consecutive sorted values
    whose lower side stays well below the upper side's median. Returns None
    when no such gap exists (every reading is active).
    """
    s = sorted(values)
    best = None
    for i in range(len(s) - 1):
        if s[i] <= 0:
            continue
        ratio = s[i + 1] / s[i]
        if ratio < 3.5:
            continue
        upper_med = median(s[i + 1:])
        if s[i] <= 0.35 * upper_med and (best is None or ratio > best[0]):
            best = (ratio, s[i])
    return best[1] if best else None


def drop_glitches(t, v):
    """Remove isolated single readings more than 5x away from both immediate
    neighbours, when those neighbours agree with each other. (A reading that
    is merely one phase of a cycle, or the edge of a low run, is kept: its
    neighbours do not both sit on the far side.)"""
    n = len(v)
    if n < 3:
        return t, v
    keep = []
    for i in range(n):
        if 0 < i < n - 1:
            a, b, x = v[i - 1], v[i + 1], v[i]
            if a > 0 and b > 0 and max(a, b) <= 2.0 * min(a, b):
                if x > 5.0 * max(a, b) or x < min(a, b) / 5.0:
                    continue
        keep.append(i)
    return [t[i] for i in keep], [v[i] for i in keep]


def rolling_median(v, w=5):
    """Trailing rolling median with window w."""
    out = []
    win = []
    for i, x in enumerate(v):
        insort(win, x)
        if len(win) > w:
            win.pop(win.index(v[i - w]))
        out.append(win[len(win) // 2] if len(win) % 2 else win[len(win) // 2 - 1])
    return out


def quantile(sorted_v, q):
    if not sorted_v:
        return 0.0
    pos = q * (len(sorted_v) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_v) - 1)
    return sorted_v[lo] + (sorted_v[hi] - sorted_v[lo]) * (pos - lo)


def walk_back_onset(t, v, start, low_mark):
    """First index of the departure at/before start: walk back while the
    previous reading is still above low_mark. Onset time is the midpoint
    between that reading and its predecessor."""
    o = start
    while o > 0 and v[o - 1] > low_mark:
        o -= 1
    if o == 0:
        return 0, t[0]
    return o, (t[o - 1] + t[o]) / 2.0


def refine_onset(t, v, k, low_mark):
    """Departure point at/after candidate k: the first reading above
    low_mark whose following readings stay at that level, then walked back
    over any readings still above the mark. Detection windows look ahead,
    so the candidate itself can sit a few readings before the departure."""
    n = len(v)
    o = k
    for i in range(k, n):
        if v[i] > low_mark:
            nxt = v[i:i + 5]
            if len(nxt) < 3 or median(nxt) >= low_mark:
                o = i
                break
    while o > 0 and v[o - 1] > low_mark:
        o -= 1
    if o == 0:
        return 0, t[0]
    return o, (t[o - 1] + t[o]) / 2.0


def classify(t, v):
    """t, v: active readings with glitches removed. Returns (label, onset)."""
    n = len(v)
    if n < 8:
        return "no_change", None

    end_seg = v[n - max(7, n // 5):]
    end_med = median(end_seg)

    # ---- stage 1: persistent change (step / rise) ----
    end_unconfirmed = False
    k = 6
    while k < n:
        pre = v[max(0, k - 30):k]
        pre_med = median(pre)
        w1 = v[k:k + 7]
        w2 = v[k + 7:k + 14]
        if len(w1) < 4:
            break
        post_level = median(v[k:k + 12])
        # the departure must clear the pre segment's own envelope: its 90th
        # percentile and the best 7-reading rolling median it ever reached
        # (a cycle phase or a baseline wobble must not pass as a change)
        ok = post_level >= quantile(sorted(pre), 0.90)
        if ok:
            ok = post_level >= 1.08 * max(rolling_median(pre, 7))
        if ok:
            ok = median(w1) >= 1.15 * pre_med
        if ok and w2:
            ok = median(w2) >= 1.15 * pre_med
        if ok:
            ok = post_level >= 1.15 * pre_med
        if ok:
            ok = end_med >= 0.8 * post_level and end_med >= 1.12 * pre_med
        if ok:
            pre_ok = k >= 6 and (t[k - 1] - t[0]) >= 10.0
            post_n = n - k
            post_span = t[-1] - t[k]
            if pre_ok and post_n >= 7 and post_span >= 14.0:
                far = v[k + 10:k + 24]
                far_level = median(far) if len(far) >= 4 else post_level
                low_mark = pre_med + 0.4 * (far_level - pre_med)
                o, onset = refine_onset(t, v, k, low_mark)
                # persistence at the departed level itself: if the series
                # ends well below the level just after onset, the episode
                # was temporary (a spike), not a step or a rise
                level_after = median(v[o:o + 10])
                if end_med >= 0.72 * level_after:
                    post = v[o:]
                    if len(post) >= 9:
                        third = max(1, len(post) // 3)
                        mid_med = median(post[third:2 * third])
                        last_med = median(post[2 * third:])
                        if last_med >= 1.18 * mid_med:
                            return "sustained_rise", onset
                    return "step_stable", onset
            if post_n >= 2:
                end_unconfirmed = True
        k += 1

    # ---- stage 2: spike with recovery ----
    spike = find_spike(t, v)
    if spike is not None:
        return "spike_recovery", spike

    if end_unconfirmed:
        return "insufficient_data", None

    # ---- stage 3: unconfirmed end departure (rule C / ambiguous zone) ----
    # the tail must clear the preceding series' own envelope, so a cycle's
    # high phase at the end of the series does not count as a departure
    if n >= 20:
        base = v[:-5]
        base_med = median(base)
        if base_med > 0:
            mark = max(1.15 * base_med, 1.15 * quantile(sorted(base), 0.90))
            cnt = 0
            j = n - 1
            dips = 0
            while j >= 0:
                if v[j] > mark:
                    cnt += 1
                    j -= 1
                elif dips == 0 and cnt >= 1:
                    dips += 1
                    j -= 1
                else:
                    break
            if cnt >= 2:
                return "insufficient_data", None

    return "no_change", None


def find_spike(t, v):
    """Onset time of a confirmed spike episode, or None."""
    n = len(v)
    m = rolling_median(v, 5)
    side = max(8, (2 * n) // 5)
    first, last = v[:side], v[n - side:]
    base_raw = first if median(first) <= median(last) else last
    b0 = median(base_raw)
    env = quantile(sorted(base_raw), 0.90)
    if b0 <= 0:
        return None
    theta = max(1.3 * env, 1.55 * b0)

    i = 0
    while i < n - 1:
        if m[i] > theta and m[i + 1] > theta:
            j = i
            while j + 1 < n and m[j + 1] > b0 + 0.45 * (theta - b0):
                j += 1
            # episode occupies roughly [i, j]; analyse it
            onset = spike_onset(t, v, m, i, b0, theta)
            if onset is not None:
                return onset
            i = j + 1
        else:
            i += 1
    return None


def spike_onset(t, v, m, cross_i, b0, theta):
    n = len(v)
    low_mark = b0 + 0.45 * (theta - b0)
    o, onset = walk_back_onset(t, v, cross_i, low_mark)
    # pre-onset confirmation: >=6 readings spanning >=10 days
    if o < 6 or (t[o - 1] - t[0]) < 10.0:
        return None
    # episode extent on raw values above theta (up to two consecutive
    # readings at/below theta allowed: a cycle's low phase can cut through
    # a spike, but the recovery level cannot sustain it)
    e = o
    dips = 0
    while e + 1 < n:
        if v[e + 1] > theta:
            e += 1
            dips = 0
        elif dips < 2:
            dips += 1
            e += 1
        else:
            break
    while e > o and v[e] <= theta:
        e -= 1
    elevated = [x for x in v[o:e + 1] if x > theta]
    if len(elevated) < 4:
        return None  # glitch cluster, not a genuine multi-reading spike
    spike_level = median(elevated)
    # restart transient: peaks immediately and decays monotonically away
    seg = v[o:o + 6]
    if len(seg) >= 3 and all(seg[i + 1] <= seg[i] * 1.05
                             for i in range(1, len(seg) - 1)):
        if seg[-1] <= low_mark or e - o < len(seg):
            return None
    # recovery: readings after the episode sit back near the baseline
    post = v[e + 1:]
    if len(post) < 2:
        return None  # no recovery observed: not a spike
    if median(post) > min(b0 + 0.65 * (spike_level - b0), 0.8 * spike_level):
        return None
    # post-onset group (elevation + recovery) must span >=14 days, >=7 readings
    if (n - o) < 7 or (t[-1] - t[o]) < 14.0:
        return None
    return onset


def solve(timestamps, values):
    n = len(values)
    cutoff = split_floor(values)
    active = [(t, x) for t, x in zip(timestamps, values)
              if cutoff is None or x > cutoff]
    # rule A: fewer than 15 active readings
    if len(active) < 15:
        return "insufficient_data", None
    # rule B: active span under 14 days
    if active[-1][0] - active[0][0] < 14.0:
        return "insufficient_data", None
    t = [a[0] for a in active]
    v = [a[1] for a in active]
    t, v = drop_glitches(t, v)
    label, onset = classify(t, v)
    if label in CHANGE_LABELS:
        onset = min(max(onset, timestamps[0]), timestamps[-1])
    else:
        onset = None
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = solve(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
