# Vibration Trend Classification

[![bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun&ref=brisk-lark-63-4025)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/3840633835/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun&ref=brisk-lark-63-4025)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/3840633835/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun&ref=brisk-lark-63-4025)

Entry for the [make.fun competition](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun&ref=brisk-lark-63-4025) ($20, winner takes all): classify an irregularly sampled vibration series and estimate when its baseline changes.

## What it does

`main.py` (Python 3.13, standard library only) reads one UTF-8 JSON line per case from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one UTF-8 JSON line per case to `MAKEFUN_OUTPUT_DIR` (default `/output`), same stem, `{"label": ..., "onset_time": ...}`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`. `onset_time` is a number inside the input time range for a change, otherwise `null`.

The classifier works in log space with robust medians throughout. It separates inactive-period floor readings from the active level (a bimodal gap test), flags isolated sensor glitches, applies the insufficient-data rules A, B and C first, then finds the change point by binary segmentation, refines the onset by walking back to the baseline, refits an accelerating rise as the knee of a flat-then-quadratic curve, and tells a spike from a step by its recovery. See [METHODOLOGY.md](METHODOLOGY.md) for the full method and the measured results.

## Run

```sh
python3 -P -s main.py
```

No third-party packages, no network, no clock reads, no randomness: the same input always produces byte-identical output. Check it with:

```sh
sh test_determinism.sh
```

## Measured results

- Kit practice set (house checker): **8/8 pass** — every dev example, label and onset, including dev-1's accelerating rise with a pre-onset shoulder (onset 42.0869, exact).
- Own synthetic stress suite (54 cases, harsher than the real generator in places): **47/54 pass**. Remaining misses are slow-starting accelerating rises whose onset is 16–26 days late, one decelerating rise read as a step, one two-stage rise 9 days late, and one sparse spike read as a step.
- Largest case (30,000 readings, the kit maximum): **0.62 s** per case, inside the 1.2-second cap.
