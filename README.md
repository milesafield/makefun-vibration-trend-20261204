[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/milesafield/makefun-vibration-trend-20261204/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/milesafield/makefun-vibration-trend-20261204/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.13, standard library only) reads one irregularly sampled
vibration series and reports what its baseline did: kept rising, stepped to a
higher plateau, spiked and recovered, stayed flat, or cannot be judged from
the data — plus the onset time when the baseline first departed.

## How it works

All analysis runs in log space, on the active readings only:

1. **Floor separation.** Inactive stretches log a tight low cluster. The
   largest log-gap between consecutive sorted values (ratio ≥ 1.4, lower
   value ≤ 0.25) splits floor from active — so a bimodal *active*
   distribution (two operating levels) is never mistaken for floor.
2. **Rules A / B.** Fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`, whatever the shape.
3. **Edge scan.** A median filter (window 5) kills single-reading glitches,
   then a window-median jump over 0.15 log marks candidate edges.
4. **Episodes.** Each candidate grows an episode of elevated readings. A
   single-reading episode is a blip. An episode reaching the end is a
   sustained change unless the level fell well below its peak (a spike that
   recovered). An episode that returns to baseline is a spike when it was
   big and long enough, else a transient or operating level.
5. **Rule C.** A clear upward departure only at the very end (2–5 elevated
   active readings, last-active minus the midpoint of the last
   pre-departure and first elevated tail reading under 7 days) means
   `insufficient_data`.
6. **Onset.** The first crossing above the highest pre-onset smoothed level
   (+4%), refined to the midpoint of the bracketing active readings.
7. **Rise vs step.** A sustained change is a rise when the post-onset level
   keeps climbing, else a step onto a plateau.
8. **Confirmation.** A confirmed change needs ≥ 6 pre-onset readings
   spanning ≥ 10 days and ≥ 7 post-onset readings spanning ≥ 14 days.

## Results

Dev set (the kit's 8 public examples): **8/8 labels correct, all onsets
within tolerance** — sustained_rise 41.27 (ref 42.09), step_stable 73.96
(ref 74.09) and 50.39 (ref 50.99), spike_recovery 38.71 (ref 38.99).
Deterministic (two runs byte-identical), 0.21 s on a 30,000-reading series
(cap 1.2 s).

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads every `*.in` file in the input dir (one UTF-8 JSON line:
`{"timestamps": [...], "values": [...]}`) and writes the matching `*.out`
(`{"label": ..., "onset_time": ...}` — `null` when there is no change).
Never touches the output directory itself; only writes `.out` files inside
it (mode 0644).

<sub>Entered on [make.fun](https://make.fun/?ref=01yssyge&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
