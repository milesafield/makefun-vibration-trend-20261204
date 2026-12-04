"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from MAKEFUN_INPUT_DIR (default /input)
and writes one UTF-8 JSON line per case to MAKEFUN_OUTPUT_DIR (default
/output), using the same stem. Input keys: timestamps, values (equal-length
arrays). Output keys: label, onset_time (null when there is no change).

Method (all in log space, on the active readings only):
  1. Separate the low "floor" readings (inactive stretches log a tight low
     cluster) from the active readings with the largest log-gap.
  2. Rules A/B: fewer than 15 active readings, or an active span under 14
     days, means insufficient_data.
  3. Median-filter (window 5) to kill single-reading glitches, then scan
     for edges: a window-median jump of more than 0.15 log.
  4. For each candidate edge, grow an episode of elevated readings. A
     single-reading episode is a blip, not a change. An episode that reaches
     the end of the series is a sustained change unless the level fell well
     below its peak (a spike that recovered). An episode that returns to
     baseline is a spike if it was big and long enough, else a transient.
  5. Rule C: a clear upward departure only at the very end (2-5 elevated
     active readings, last-active minus the midpoint of the last
     pre-departure and first elevated tail reading under 7 days) means
     insufficient_data.
  6. Onset = the first crossing above the highest pre-onset smoothed level
     (+4%), refined to the midpoint of the bracketing active readings.
  7. A sustained change is a rise if the post-onset level keeps climbing,
     else a step onto a plateau.
  8. Confirmed changes need >= 6 pre-onset readings spanning >= 10 days
     and >= 7 post-onset readings spanning >= 14 days; otherwise the tail
     level decides between no_change and insufficient_data.

Deterministic: no randomness, no wall clock, no network. Pure stdlib.
"""

import json
import math
import os
from statistics import median

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def medfilt(y, w=5):
    """Running median, window w (odd). Kills single-reading glitches."""
    h = w // 2
    out = []
    for i in range(len(y)):
        lo = max(0, i - h)
        hi = min(len(y), i + h + 1)
        out.append(median(y[lo:hi]))
    return out


def floor_mask(vs):
    """True for active readings. Floor readings form a tight low cluster:
    find the largest ratio gap between consecutive sorted values in the
    lower 70%, requiring ratio >= 1.4 and the lower value <= 0.25, so a
    bimodal ACTIVE distribution (two operating levels) is not mistaken
    for floor."""
    srt = sorted(vs)
    n = len(srt)
    best_ratio, best_i = 1.0, -1
    for i in range(n - 1):
        if srt[i] <= 0:
            continue
        r = srt[i + 1] / srt[i]
        if i < int(0.7 * n) and r > best_ratio:
            best_ratio, best_i = r, i
    if best_i >= 0 and best_ratio >= 1.4 and srt[best_i] <= 0.25:
        thr = math.sqrt(srt[best_i] * srt[best_i + 1])
        return [v > thr for v in vs]
    return [True] * n


def classify(ts, vs):
    """Return (label, onset_time_or_None)."""
    act = floor_mask(vs)
    at = [ts[i] for i in range(len(ts)) if act[i]]
    av = [vs[i] for i in range(len(ts)) if act[i]]
    na = len(at)
    # Rules A / B take precedence regardless of shape.
    if na < 15 or (at[-1] - at[0]) < 14:
        return ("insufficient_data", None)
    y = [math.log(max(v, 1e-12)) for v in av]
    s = medfilt(y, 5)
    W = max(3, min(10, na // 5))
    L = min(25, max(6, na // 3))
    # Edge scan: d[k] = median(s[k:k+W]) - median(s[k-W:k]).
    d = []
    for k in range(na):
        lo_b = max(0, k - W)
        hi_a = min(na, k + W)
        mb = median(s[lo_b:k]) if k > lo_b else s[k]
        ma = median(s[k:hi_a]) if hi_a > k else s[k]
        d.append(ma - mb)
    found = None  # (kind, edge_k, ep_start, pre)
    # Start where the before-window is full and at least 6 pre readings
    # exist; earlier k are spurious (empty before-window).
    k = max(W, 6)
    while k < na:
        if d[k] <= 0.15:
            k += 1
            continue
        lo = max(0, k - L)
        pre = median(s[lo:k]) if k > lo else s[0]
        ep_start = None
        for j in range(k, min(na, k + W + 1)):
            if s[j] > pre + 0.15:
                ep_start = j
                break
        if ep_start is None:
            k += 1
            continue
        # Episode: extend while not 3 consecutive below pre + 0.12.
        # (0.12, not 0.20: the smallest step is +26%, and noise dips below
        # pre+0.20 break the episode. Spike-vs-step is decided by the
        # fall test, not by this threshold.)
        ep_end = ep_start
        run = 0
        for j in range(ep_start, na):
            if s[j] >= pre + 0.12:
                ep_end = j
                run = 0
            else:
                run += 1
                if run >= 3:
                    break
        n_elev = sum(1 for j in range(ep_start, ep_end + 1)
                     if s[j] >= pre + 0.12)
        span = at[ep_end] - at[ep_start] if ep_end >= ep_start else 0.0
        # A single-reading / zero-span episode is a blip, not a change.
        # Advance by 1 only: jumping to ep_end+1 would skip a genuine
        # edge whose k lies inside the blip's range.
        if n_elev < 3 or span < 1.0:
            k += 1
            continue
        peak = max(s[ep_start:ep_end + 1])
        if ep_end >= na - 3:
            # Episode reaches the end: fall test (did the level drop well
            # below the peak? -> spike, not a sustained change).
            # post_level = median of the LAST 5 readings (near the peak
            # for a rise; the recovered level for a spike).
            post_level = median(s[-5:]) if na >= 5 else median(s[ep_end:])
            if (peak - post_level) > 0.30 and (peak - pre) >= math.log(1.6) \
                    and n_elev >= 6 and span >= 2.5:
                found = ("spike_recovery", k, ep_start, pre)
                break
            found = ("sustained", k, ep_start, pre)
            break
        # Returned? >= 5 consecutive below pre+0.12 within next 40 readings.
        returned = False
        run = 0
        for j in range(ep_end + 1, min(na, ep_end + 41)):
            if s[j] < pre + 0.12:
                run += 1
                if run >= 5:
                    returned = True
                    break
            else:
                run = 0
        if returned:
            if n_elev >= 6 and span >= 2.5 and (peak - pre) >= math.log(1.6):
                found = ("spike_recovery", k, ep_start, pre)
                break
            k = ep_end + 1
            continue
        found = ("sustained", k, ep_start, pre)
        break
    if found is None:
        # Rule C (exact): a clear upward departure only at the very end
        # (2-5 elevated active readings). t_last - midpoint(t_pre,
        # t_first) < 7 days, where t_pre is the last pre-departure active
        # reading and t_first the first elevated tail reading. The tail
        # must be a clear jump above the local pre-tail level.
        if na >= 8:
            base = median(s[:-5])
            j = na - 1
            while j >= 0 and s[j] > base + 0.20:
                j -= 1
            n_tail = na - 1 - j
            if 2 <= n_tail <= 5 and j >= 0:
                pre_tail = median(s[max(0, j - 4):j + 1])
                tail_med = median(s[j + 1:])
                if tail_med > pre_tail + 0.20:
                    t_pre, t_first, t_last = at[j], at[j + 1], at[-1]
                    if t_last - (t_pre + t_first) / 2.0 < 7:
                        return ("insufficient_data", None)
        return ("no_change", None)
    kind, edge_k, ep_start, pre = found
    # Onset refinement around the elevation start. Threshold = the highest
    # pre-onset smoothed level (the operating highs) + 4%: the first
    # crossing above it is the genuine departure, not an operating level.
    pre_seg = s[max(0, ep_start - L):ep_start] if ep_start > 0 else [s[0]]
    pre_max = max(pre_seg) if pre_seg else s[0]
    thr_r = pre_max + math.log(1.04)
    onset_idx = ep_start
    for j in range(max(0, ep_start - W), min(na, ep_start + W + 1)):
        if s[j] > thr_r and j + 3 < na and all(
                s[q] > pre_max + math.log(1.01)
                for q in range(j, min(na, j + 3))):
            onset_idx = j
            break
    # Confirmation: a confirmed change needs >= 6 pre-onset readings
    # spanning >= 10 days and >= 7 post-onset readings spanning >= 14 days.
    pre_n = onset_idx
    pre_span = at[onset_idx - 1] - at[0] if onset_idx > 0 else 0
    post_n = na - onset_idx
    post_span = at[-1] - at[onset_idx]
    if pre_n < 6 or pre_span < 10 or post_n < 7 or post_span < 14:
        tail_med = median(s[onset_idx:])
        if abs(tail_med - pre) < 0.15:
            return ("no_change", None)
        return ("insufficient_data", None)
    onset = (at[onset_idx - 1] + at[onset_idx]) / 2.0 if onset_idx > 0 else at[0]
    # Clamp into the input time range.
    onset = max(ts[0], min(ts[-1], onset))
    if kind == "spike_recovery":
        return ("spike_recovery", onset)
    # Rise vs step: does the post-onset level keep climbing?
    post = s[onset_idx:]
    early = post[3:9] if len(post) > 9 else post[1:]
    late = post[-5:] if len(post) >= 5 else post
    em, lm = median(early), median(late)
    px = at[onset_idx:]
    py = post
    npx = len(px)
    mx = sum(px) / npx
    my = sum(py) / npx
    num = sum((px[q] - mx) * (py[q] - my) for q in range(npx))
    den = sum((px[q] - mx) ** 2 for q in range(npx))
    slope = num / den if den > 0 else 0.0
    if (lm - em) > 0.25 or (slope * post_span > 0.25 and slope > 0.004):
        return ("sustained_rise", onset)
    return ("step_stable", onset)


def solve_case(data):
    """data: {"timestamps": [...], "values": [...]} -> output dict."""
    ts = data["timestamps"]
    vs = data["values"]
    try:
        label, onset = classify(ts, vs)
    except Exception:
        label, onset = "no_change", None
    if label not in LABELS:
        label, onset = "no_change", None
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            label, onset = "no_change", None
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    # Never remove / rename / chmod the output directory itself (the
    # grader mounts it root-owned and the program runs as uid 65534, so
    # touching it fails). Only manage the entries inside it: drop stale
    # .out files from an earlier run, best-effort.
    os.makedirs(out_dir, exist_ok=True)
    try:
        for old in os.listdir(out_dir):
            if old.endswith(".out"):
                try:
                    os.remove(os.path.join(out_dir, old))
                except OSError:
                    pass
    except OSError:
        pass
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return 0
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as f:
                data = json.loads(f.readline())
        except Exception:
            data = None
        if data is None:
            result = {"label": "no_change", "onset_time": None}
        else:
            result = solve_case(data)
        # Write the answer, then make it world-readable (never rely on
        # the umask). Best-effort: a failed chmod must not fail the run.
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps(result, sort_keys=True) + "\n")
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
