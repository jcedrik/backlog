# Changelog

## Unreleased

- `python/google_stream.py --accuracy` and `make google-stream-accuracy`: the
  cost of windowing where it shows best. Per distance, the shortest
  experiment of Google's dataset that still holds 8 window periods, every
  shot, no timing: after 250 rounds the error fraction is close to one half
  and the comparison loses its resolution. Measured on 50, 90 and 130 rounds
  (d = 3, 5, 7): windowing raises the logical error per round, relative to
  whole-shot decoding, by +0.29% ± 0.05%, +1.09% ± 0.16% and +0.76% ± 0.28%
  for plain Union-Find, and by +0.95% ± 0.08%, +1.22% ± 0.16% and
  +1.20% ± 0.28% for correlated decoding. The 250-round run had detected
  none for plain Union-Find, with standard errors of 0.8 to 1.2%.

## 0.7.0 (2026-12-24)

- `python/google_stream.py` and `make google-stream`: the 250-round
  experiments of Google's dataset through the real-time path. Parallel
  windows, plain and correlated, against whole-shot decoding on the same
  shots; the decoding work per round of real syndromes; the cores that keep
  up with Willow's 1.1 µs cycle and the delay they leave, from a scheduling
  model checked against real threads. Measured on the 28 experiments of 250
  rounds: 0.61, 2.13 and 4.04 µs of work per round at d = 3, 5, 7 (1.30,
  4.96 and 10.02 µs correlated), so 1, 3 and 5 cores by the model (3, 7 and
  11), lower bounds: at 4 threads the model is 17 to 24% under the measured
  time. No cost of windowing detected for plain Union-Find at a resolution
  of about 1%; +1.35% ± 0.50% in logical error per round for correlated
  decoding at d = 5. A 4-core laptop keeps up at d = 3 and falls behind at
  d = 7.
- `backlog.circuit_layers`: the time layer of every detector from the
  circuit's measurements, with no coordinates. `SlidingWindowDecoder` and
  `ParallelWindowDecoder.from_circuit` fall back on it, so they work on
  circuits without Stim's coordinates. Their `from_dem` takes `layers=` for
  models without coordinates.
- `python/google_data.py` and `make google-data`: decode Google's Willow
  surface code experiments (Nature 2025, Zenodo 13273331) with PyMatching and
  backlog, plain and correlated, on Google's SI1000 model and on edge
  probabilities measured from the detection events (the p_ij method); logical
  error per round, Λ and decoding time per shot
  ([docs/google-data.md](docs/google-data.md)). The CSV is written after
  every experiment and `--resume` carries an interrupted run on;
  `--rescore-google` scores the predictions Google shipped with the data in
  minutes. The repository ships the results for all 420 experiments
  (21 million shots): Union-Find is 8% behind matching at d = 7 and 10%
  behind Google's own correlated matching on the same model, 20 to 30% faster
  per shot, and the pipeline reproduces Google's fits within 3% at every
  distance (Λ = 2.04 for the shipped Libra predictions, as in the paper).
  Both READMEs have the section.
- `python/noise_study.py --mass`: why the decomposition gap depends on the
  noise model. The same errors are mis-split under uniform noise and SI1000;
  what differs is the probability they carry (6.1% vs 3.0% at d = 3 with CX
  gates), because SI1000 puts its weight on measurement and reset errors,
  which touch one basis. The write-up has the table.
- `backlog.detector_basis`: X or Z type of every detector from the decomposed
  model alone, so `decompose_by_basis` (and correlated decoding) works on
  circuits without Stim's coordinates, Google's included, and on the
  unrotated surface code.

## 0.6.0 (2026-11-05)

- Browser demo (`docs/demo`, GitHub Pages): place bit flips on a surface code
  and watch the decoder grow clusters, merge them and peel out a correction,
  round by round, at d = 3 to 11. It runs the reference decoder ported to
  JavaScript; `tests/test_demo.py` checks it edge for edge against the C++
  and on every set of up to (d - 1) / 2 flips at d = 3, 5 and 7.
- `scripts/server_scaling.sh`: one command that builds backlog on a fresh
  Ubuntu machine, runs `make scaling` and packs the results, with a guide to
  measuring on 16 to 32 physical cores (`docs/server-scaling.md`).
- Predecoder in front of Union-Find: `predecode="lazy"` settles a shot whose
  defects are all isolated pairs or lone defects next to the boundary, as
  Delfosse's lazy decoder, and `predecode="partial"` settles the isolated
  defects of every shot and decodes the rest. Lazy never changed an answer on
  9,000,000 shots and is up to 1.9 times faster at small distance; partial is
  faster at p = 0.1% and below but costs accuracy at p = 0.3%. Sinter decoder
  `backlog-uf-pre`, `make predecoder`, C++ fuzzing of both modes, and a check
  on every pair of faults at d = 5.
- VHDL core: cluster parity and boundary contact from a Kogge-Stone parallel
  prefix scan instead of ripple chains (`PARALLEL => true`, the default). Same
  outputs bit for bit, now checked from N = 8 to 128; on the iCE40, Fmax at
  N = 128 goes from 9.8 to 41 MHz for twice the LUTs. `run_hw.sh` measures
  both versions behind a serial I/O harness, best of 3 placement seeds, and
  writes `hardware/fmax.csv` and `hardware/fmax.png`.
- `make noise-study`: Stim's decomposition against the X/Z split with CX or CZ
  gates, under uniform or SI1000 noise. The X/Z split wins in all eight
  settings; the gap is smallest with CZ gates and SI1000.
- `make faults` and `make correlated` work again after a plain `make install`.

## 0.5.0 (2026-11-05)

- Correlated (two-pass) decoding in the whole-shot, sliding-window and
  parallel-window decoders, exact against the reference decoder on the
  reweighted graph. `correlated=True`, `alpha=`, `dem_correlations`,
  `regularization_strength`, sinter decoder `backlog-uf-corr`.
- The regularized reweighting rule of Hernando de la Fuente et al.
  (arXiv:2610.26785), and an exhaustive check of what it buys: every pair of
  faults at d = 5 decoded by every decoder.
- `decompose_by_basis`: every error split into its X part and its Z part.
  Correlated decoding needs it: on Stim's own decomposition it is worse than
  plain decoding at d = 3, for PyMatching too (reported upstream as
  [PyMatching#193](https://github.com/oscarhiggott/PyMatching/issues/193)).
- Parallel windows: a seam starts as soon as its two cores are done (no
  barrier), PAUSE in spin loops, no spinning on hyperthreads, exceptions on
  worker threads carried back to the caller. `make scaling` splits the
  speedup into work inflation and idle time.
- Benchmarks: correlated accuracy and speed against PyMatching (same shots),
  error suppression factor, fault enumeration, laptop scaling analysis.
- Quickstart notebook, wheels workflow for PyPI, citation file, contributing
  notes, related-work survey, 26 mutants.
- Builds with Apple Clang and MSVC as well as GCC, and CI runs the C++ and
  Python test suites on macOS and Windows on every push.

## 0.4.0 (2026-11-04)

- Parallel window decoding (core windows, then seams) on a thread pool, same
  answer for any number of threads, clean under ThreadSanitizer.
- Scheduling model and projection of the cores needed for real time; real
  speedup measured on 2 cores, then up to 8 threads (`make scaling`).

## 0.3.0 (2026-11-04)

- Sliding-window decoder for streaming, windows with the same structure
  sharing one decoder; the backlog measured with 1 µs rounds.

## 0.2.0 (2026-11-04)

- Weighted, event-driven Union-Find (exact equivalent of synchronous rounds),
  a reference decoder and differential fuzzing between them.
- Python package (pybind11), Stim error model conversion, sinter decoders.
- Accuracy gates and benchmarks against PyMatching, mutation testing.

## 0.1.0 (2026-11-04)

- Stim + PyMatching baseline and threshold plot, a first C++ Union-Find
  decoder with a command-line tool, a 1D Union-Find core in VHDL checked bit
  for bit, CI.
