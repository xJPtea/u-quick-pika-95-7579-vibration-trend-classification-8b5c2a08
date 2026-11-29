"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input),
writes one JSON line {"label", "onset_time"} per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13, standard library only.

Method, in short:
  1. Split floor (inactive) readings from active ones: the floor is a low
     cluster separated from the rest by a large multiplicative gap and far
     below the bulk of the series.
  2. Rules A / B on the active set (count < 15, or span < 14 days).
  3. Drop isolated single-reading glitches (timestamps kept for A / B / C).
  4. Smooth with a centred rolling median; estimate the early level, the
     end level and the peak level, then classify the shape.
  5. Onset: walk back from the departure run to the last reading still at
     baseline, cross-checked against a piecewise least-squares change
     point (flat / flat-then-linear); a slow rise is caught by the scan,
     a steep one by the walk-back.
  6. Rule C: a clear upward departure only at the very end, with 2-5
     elevated readings and under 7 days from the departure midpoint.
  7. Otherwise no_change.
"""

import json
import math
import os
import sys
from statistics import median


def _med(xs):
    return median(xs)


def floor_threshold(values):
    """Value above which readings count as active, or None.

    The floor is a low cluster separated from the next values by a large
    multiplicative gap, with the cluster itself well below the bulk of the
    series (at most a quarter of the 90th percentile).
    """
    s = sorted(values)
    n = len(s)
    if n < 4:
        return None
    cap = s[int(0.9 * (n - 1))] / 4.0
    best = None
    for i in range(n - 1):
        lo, hi = s[i], s[i + 1]
        if lo <= 0 or hi <= lo:
            continue
        if lo > cap:
            break
        if i + 1 < 2:
            continue
        r = hi / lo
        if r >= 1.4 and (best is None or r > best[0]):
            best = (r, lo, hi)
    if best is None:
        return None
    return math.sqrt(best[1] * best[2])


def remove_glitches(t, v):
    """Drop isolated single-reading spikes (high only)."""
    m = len(v)
    keep = []
    for i in range(m):
        nb = [v[j] for j in (i - 2, i - 1, i + 1, i + 2) if 0 <= j < m]
        if len(nb) >= 2 and v[i] > 3.0 * _med(nb):
            continue
        keep.append(i)
    return [t[i] for i in keep], [v[i] for i in keep]


def smooth(v, w=5):
    """Centred rolling median (window w)."""
    m = len(v)
    h = w // 2
    return [_med(v[max(0, i - h):min(m, i + h + 1)]) for i in range(m)]


def _runs(s, level):
    """Maximal index runs where the smoothed series is at/above level."""
    runs = []
    a = None
    for i, x in enumerate(s):
        if x >= level and a is None:
            a = i
        elif x < level and a is not None:
            runs.append((a, i - 1))
            a = None
    if a is not None:
        runs.append((a, len(s) - 1))
    return runs


def _walkback(ct, cv, a, thr):
    """Last reading at/below thr before run start a; onset after it.

    A lone dip inside the climb is skipped: the reading only counts when
    its 3-reading neighbourhood is at baseline too.
    """
    i = a - 1
    while i >= 0:
        if cv[i] <= thr and _med(cv[max(0, i - 2):i + 1]) <= thr * 1.05:
            return 0.5 * (ct[i] + ct[i + 1]), i
        i -= 1
    return None, -1


def _scan(ct, yn):
    """Best flat/flat and flat/linear change points on (ct, yn).

    yn is the smoothed series normalised by the early level. Returns
    (step_cost, step_k, rise_cost, rise_k, base_cost); k is -1 if none.
    """
    n = len(ct)
    pu = [0.0] * (n + 1)
    pu2 = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    py2 = [0.0] * (n + 1)
    puy = [0.0] * (n + 1)
    for i in range(n):
        u = ct[i] - ct[0]
        y = yn[i]
        pu[i + 1] = pu[i] + u
        pu2[i + 1] = pu2[i] + u * u
        py[i + 1] = py[i] + y
        py2[i + 1] = py2[i] + y * y
        puy[i + 1] = puy[i] + u * y

    def sse_const(a, b):
        c = b - a
        if c <= 0:
            return 0.0
        s = py[b] - py[a]
        return (py2[b] - py2[a]) - s * s / c

    def sse_lin(a, b):
        c = b - a
        if c <= 1:
            return 0.0
        su = pu[b] - pu[a]
        su2 = pu2[b] - pu2[a]
        sy = py[b] - py[a]
        sy2 = py2[b] - py2[a]
        suy = puy[b] - puy[a]
        den = c * su2 - su * su
        base = sy2 - sy * sy / c
        if den <= 1e-12:
            return base
        num = c * suy - su * sy
        return max(0.0, base - num * num / (c * den))

    base = sse_const(0, n)
    bs_c, bs_k = float("inf"), -1
    br_c, br_k = float("inf"), -1
    for k in range(6, n - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[n - 1] - ct[k] < 14.0:
            continue
        c1 = sse_const(0, k) + sse_const(k, n)
        if c1 < bs_c:
            bs_c, bs_k = c1, k
        c2 = sse_const(0, k) + sse_lin(k, n)
        if c2 < br_c:
            br_c, br_k = c2, k
    return bs_c, bs_k, br_c, br_k, base


def _confirmed(ct, j):
    """A change at onset index j meets the confirmation requirements."""
    m = len(ct)
    return (j + 1 >= 6 and ct[j] - ct[0] >= 10.0
            and m - j - 1 >= 7 and ct[-1] - ct[j + 1] >= 14.0)


def _pick_onset(ct, cv, s, lb, q85, a, scan):
    """Choose between the walk-back onset and the scan onset.

    The walk-back is late on slow rises (cycle troughs) and early when a
    high operating level runs right up to the departure; the scan is late
    on accelerating rises. Reconcile them with the readings in between.
    """
    wb, jw = _walkback(ct, cv, a, 1.10 * q85)
    bs_c, bs_k, br_c, br_k, _base = scan
    k = br_k if br_c < 0.8 * bs_c and br_k > 0 else bs_k
    sc = None
    js = -1
    if k > 0:
        sc = 0.5 * (ct[k - 1] + ct[k])
        js = k - 1
    if wb is None:
        return sc, js
    if sc is None:
        return wb, jw
    if abs(wb - sc) <= 4.0:
        return wb, jw
    if wb > sc:
        return sc, js  # walk-back is late (slow rise): trust the scan
    between = [cv[i] for i in range(len(ct))
               if wb < ct[i] < sc]
    if between and _med(between) > 1.10 * q85:
        return wb, jw  # departure already underway: walk-back is right
    return sc, js  # still at baseline: the scan onset is the departure


def _rule_c(t, v, lb):
    """Rule C: departure only at the very end, 2-5 elevated readings."""
    n = len(v)
    j = n
    while j > 0 and v[j - 1] > 1.2 * lb:
        j -= 1
    c = n - j
    if c < 2 or c > 5 or j == 0:
        return False
    mid = 0.5 * (t[j - 1] + t[j])
    if t[n - 1] - mid >= 7.0:
        return False
    tail = v[j:]
    h = (c + 1) // 2
    # A restart transient decays instead of holding the departure; the
    # drop must beat what a daily cycle alone can do (about 25%).
    if _med(tail[h:]) < 0.7 * _med(tail[:h]):
        return False
    tm = _med(tail)
    # A return to an earlier high regime is not a new departure.
    for a in range(0, max(0, j - 4)):
        w = v[a:a + 5]
        if len(w) == 5:
            wm = _med(w)
            if 0.85 * tm <= wm <= 1.18 * tm:
                return False
    return True


def classify(t, v):
    """Return (label, onset_time) for one series."""
    thr = floor_threshold(v)
    if thr is None:
        at, av = list(t), list(v)
    else:
        pairs = [(ti, vi) for ti, vi in zip(t, v) if vi > thr]
        at = [p[0] for p in pairs]
        av = [p[1] for p in pairs]
    # Rules A and B: glitch timestamps still count, so check before removal.
    if len(at) < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    ct, cv = remove_glitches(at, av)
    m = len(cv)
    if m < 15:
        return "insufficient_data", None
    s = smooth(cv)
    early = s[:max(6, m // 4)]
    lb = _med(early)
    q85 = sorted(early)[int(0.85 * (len(early) - 1))]
    le = _med(s[-max(6, m // 6):])
    if lb <= 0:
        return "no_change", None

    # --- spike: a real multi-reading, multi-day elevation that recovers.
    cand = [r for r in _runs(s, 1.3 * lb)
            if r[1] - r[0] + 1 >= 3 and ct[r[1]] - ct[r[0]] >= 1.5]
    if cand:
        a, b = max(cand, key=lambda r: max(s[r[0]:r[1] + 1]))
        pk = _med(sorted(s[a:b + 1], reverse=True)[:5])
        nxt = s[b + 1:b + 1 + max(6, m // 6)]
        rec = _med(nxt) if len(nxt) >= 6 else None
        if (rec is not None and pk >= 1.35 * lb and pk >= 1.3 * rec
                and pk - rec >= 0.5 * (pk - lb)):
            onset, j = _walkback(ct, cv, a, 1.10 * q85)
            if onset is not None and _confirmed(ct, j):
                return "spike_recovery", round(onset, 4)

    # --- step or sustained rise: the end level has clearly moved.
    if le >= 1.15 * lb:
        mid = lb + 0.5 * (le - lb)
        runs = [r for r in _runs(s, mid) if r[1] - r[0] + 1 >= 3]
        if runs:
            a = runs[-1][0]
            scan = _scan(ct, [x / lb for x in s])
            onset, j = _pick_onset(ct, cv, s, lb, q85, a, scan)
            if onset is None:
                onset, j = _walkback(ct, cv, a, 1.10 * q85)
            if onset is not None and _confirmed(ct, j):
                # Anchor the shape tests at the first post-onset reading.
                k = j + 1
                # Still climbing after reaching half the move: a rise.
                early_post = _med(s[k:k + max(3, (m - k) // 3)])
                # Least-squares slope over the post-transition stretch.
                st = k + (m - k) // 4
                seg_t = ct[st:]
                seg_s = s[st:]
                n2 = len(seg_t)
                mt = sum(seg_t) / n2
                ms = sum(seg_s) / n2
                den = sum((x - mt) ** 2 for x in seg_t)
                slope = (sum((x - mt) * (y - ms) for x, y in
                             zip(seg_t, seg_s)) / den) if den > 0 else 0.0
                rel = slope * (ct[-1] - ct[st]) / ms if ms > 0 else 0.0
                if le >= 1.15 * early_post or rel >= 0.12:
                    return "sustained_rise", round(onset, 4)
                return "step_stable", round(onset, 4)

    # --- rule C, then no change.
    if _rule_c(ct, cv, lb):
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as fh:
                data = json.load(fh)
            label, onset = classify(data["timestamps"], data["values"])
        except Exception as exc:  # a crash loses the case; guess instead
            print("error on %s: %r" % (name, exc), file=sys.stderr)
            label, onset = "no_change", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
