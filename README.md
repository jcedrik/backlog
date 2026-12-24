# backlog

[![CI](https://github.com/jcedrik/backlog/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/jcedrik/backlog/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/backlog-qec)](https://pypi.org/project/backlog-qec/)
[![Reproduces arXiv:2610.26785](https://img.shields.io/badge/reproduces-arXiv%3A2610.26785-b31b1b)](#effective-distance-every-pair-of-faults-decoded)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24015235.svg)](https://doi.org/10.5281/zenodo.24015235)

**A real-time quantum error correction decoder, built from scratch: from
simulation to FPGA.**

Weighted Union-Find for the surface code, as fast as PyMatching on one core;
correlated decoding within a few percent of PyMatching's correlated matching,
and faster at large distance; streaming and parallel window decoders; Stim
and sinter integration; a VHDL core checked bit for bit against the C++.

[Live demo](https://jcedrik.github.io/backlog/demo/) · [Version française](README.fr.md) ·
[Quickstart notebook](examples/quickstart.ipynb) · [How it works](docs/decoder.md) ·
[State of the art](docs/related-work.md) · [Changelog](CHANGELOG.md)

<a href="https://jcedrik.github.io/backlog/demo/"><img src="docs/demo/preview.svg" width="280" alt="The Union-Find playground: bit flips on a distance-5 surface code, and the clusters the decoder grows around the lit checks"></a>

**[Try it in your browser](https://jcedrik.github.io/backlog/demo/):** flip qubits
on a surface code, then watch Union-Find grow clusters around the lit checks,
merge them and peel out a correction, one round at a time. It runs backlog's
reference decoder, checked edge for edge against the C++.

```bash
pip install backlog-qec   # wheels for Linux, macOS (Apple Silicon) and Windows
```

```python
import backlog, stim

circuit = stim.Circuit.generated("surface_code:rotated_memory_z", distance=5, rounds=5,
                                 after_clifford_depolarization=0.003)
dets, obs = circuit.compile_detector_sampler().sample(100_000, separate_observables=True)

decoder = backlog.UnionFindDecoder.from_circuit(circuit, correlated=True)
print("logical error rate:", (decoder.decode_batch(dets) != obs).any(axis=1).mean())
```

## New in v0.7

- **Decoded on a real quantum computer.** Every experiment of Google's
  Willow surface code dataset (Nature 2025, 21 million shots, d = 3, 5, 7),
  decoded by backlog next to PyMatching and next to Google's own decoders.
  Correlated Union-Find is 1 to 10% behind Google's correlated matching on
  the same noise model (d = 3 to 7), 30% faster per shot than PyMatching's
  at d = 7, and Λ goes from 1.5 to 1.8 with correlations.
  [Details](#real-data-googles-willow-surface-code-experiments).
- **And in real time.** The same syndromes streamed through parallel windows
  at Willow's pace, a round every 1.1 µs. A 4-core laptop keeps up at d = 3,
  about five times faster than the syndromes arrive, and falls behind at d = 7,
  where the scheduling model asks for at least 5 cores (11 with
  correlations). Windowing raises the logical error per round by about 1%
  (0.3% for plain Union-Find at d = 3).
  [Details](#real-time-on-real-data-would-it-keep-up-with-willow).
- **Circuits without coordinates.** `detector_basis` and `circuit_layers`
  read the X or Z type and the time layer of every detector from the model
  and the circuit, so correlated and windowed decoding work on circuits that
  carry no Stim coordinates, Google's included.
- **Why the noise model changes the decomposition gap.** Uniform noise and
  SI1000 mis-split the same errors; those errors carry 6.1% of the
  probability under uniform noise and 3.0% under SI1000 (d = 3, CX gates).
  [Details](docs/correlated-decoding-decomposition.md#noise-model-or-gates).

<details>
<summary>New in v0.6: the browser demo, the predecoder, the scalable FPGA scan, the noise study, the server kit</summary>

- **A browser demo.** [Flip qubits on a surface code](https://jcedrik.github.io/backlog/demo/)
  and step through Union-Find: growth rounds, merges, peeling, and whether
  the correction holds. It runs the reference decoder, checked edge for edge
  against the C++.
- **A predecoder.** `predecode="lazy"` settles shots made only of isolated,
  easy defects before Union-Find runs: 90% of shots at d = 5 and p = 0.1%,
  without changing a single answer on 9,000,000 shots. `"partial"` is faster
  at low error rates but costs accuracy at p = 0.3%.
  [Details](#predecoder-easy-shots-without-union-find).
- **The FPGA core scales.** A Kogge-Stone parallel prefix scan replaces the
  ripple chains: at N = 128, Fmax on the iCE40 goes from 9.8 to 41 MHz, with
  the same outputs bit for bit. [Details](hardware/README.md).
- **Noise model or gates?** Stim's decomposition costs correlated decoding
  with CX or CZ gates and with uniform or SI1000 noise; the gap is smallest
  on the setup of arXiv:2610.26785. [Details](docs/correlated-decoding-decomposition.md#noise-model-or-gates).
- **One command for a many-core server.** `scripts/server_scaling.sh`
  measures the parallel decoder on 16 to 32 cores ([guide](docs/server-scaling.md)).

</details>

<details>
<summary>New in v0.5: correlated decoding, the distance loss, the decomposition finding</summary>

- **Correlated Union-Find.** Two passes, as PyMatching's
  `enable_correlations`: the edges of the first correction make their
  partners in decomposed errors (the X and Z halves of a Y error) cheaper,
  then the decoder runs again. On the same shots, it makes 7 to 12% fewer
  logical errors than plain Union-Find at d = 3, 21 to 38% fewer at d = 5,
  32 to 67% fewer at d = 7, and fewer than plain PyMatching everywhere. The
  error suppression factor Λ goes from 3.3 to 5.2 at p = 0.3%.
- **A result from October 2026, reproduced on a Union-Find decoder.**
  Standard correlated decoding loses a unit of distance deep below threshold
  ([Hernando de la Fuente et al., arXiv:2610.26785](https://arxiv.org/abs/2610.26785),
  Leiden and Riverlane). Decoding all 1.9 million pairs of faults of the
  d = 5 circuit: plain Union-Find and PyMatching get none wrong; correlated
  Union-Find gets 284 to 425 wrong, PyMatching's correlated matching 281 to
  440; the paper's regularized rule brings that to zero.
- **A practical finding: the decomposition matters.** With Stim's own
  decomposition, correlated decoding at d = 3 and p = 0.1% makes 44% *more*
  logical errors than plain decoding, for PyMatching and backlog alike.
  Splitting every error into exactly its X part and its Z part
  (`backlog.decompose_by_basis`, now the default) turns that into a gain and
  takes the gain at d = 5 from 28% to 46%. With SI1000 noise or CZ gates the
  gap shrinks, but the X/Z split still wins in all eight settings tested.
  Reported upstream:
  [PyMatching#193](https://github.com/oscarhiggott/PyMatching/issues/193);
  why it happens and how to check your own setup:
  [the write-up](docs/correlated-decoding-decomposition.md).
- **Parallel windows without a barrier.** A seam starts as soon as its two
  cores have committed, idle threads pause instead of hammering a
  hyperthread, and `make scaling` now splits the speedup into work inflation
  and idle time.
- **Easy to pick up.** `pip install backlog-qec` (wheels for Linux, macOS
  and Windows), a [quickstart notebook](examples/quickstart.ipynb),
  [contributing notes](CONTRIBUTING.md) and a [citation file](CITATION.cff).

![Correlated decoding against plain decoding, same shots; logical error per round, backlog and PyMatching](results/correlated.png)

</details>

## Why "backlog"

A fault-tolerant quantum computer has to decode errors faster than they
appear. If the decoder is slower than the stream of syndrome data, the backlog
grows and the computation slows down exponentially. On superconducting chips a
QEC cycle lasts about 1 microsecond, so the decoder has a hard real-time
budget. This project builds a decoder for that problem, measures it honestly
at every step, shows the backlog appearing when one core falls behind, and
makes it disappear with parallel windows. Where it stands among published
decoders (Google, Riverlane, Micro Blossom, Helios, NVIDIA, AlphaQubit 2):
[docs/related-work.md](docs/related-work.md).

## Results

All experiments: rotated surface code memories from Stim, d rounds unless
stated, every noise channel at p (uniform circuit-level noise). Error bars are
one standard deviation.

### Accuracy and speed against PyMatching

Through sinter on the same circuits: 12.8 million shots, 96 data points, at
least 68 logical errors per point.

| | PyMatching 2 (MWPM) | backlog UF, weighted | backlog UF, unweighted |
|---|---|---|---|
| crossing of d = 7 and d = 9 | 0.75 ± 0.02% | 0.77 ± 0.03% | 0.66 ± 0.04% |
| logical error rate vs PyMatching, d = 3 and 5 | 1 | 0.96 to 1.11 | 1.16 to 2.08 |
| logical error rate vs PyMatching, d = 7 and 9 | 1 | 1.05 to 1.20 | 1.61 to 3.66 |
| speed vs PyMatching, d = 3 | 1 | 0.82 to 0.87 | |
| speed vs PyMatching, d = 5 to 13, p = 0.1% | 1 | 1.02 to 1.19 | |
| speed vs PyMatching, d = 5 to 13, p = 0.3% | 1 | 0.98 to 1.04 | |

- **Weighting is what makes Union-Find competitive.** Growing each edge in
  proportion to its log-likelihood brings Union-Find from up to 3.7 times
  PyMatching's logical error rate to within 0 to 20%, with the same threshold
  within error bars.
- **Speed: parity with PyMatching 2, not a blowout.** On one core, this
  decoder is 15 to 19% faster at p = 0.1% from d = 9, level at p = 0.3%, and
  slower at d = 3 (repeat runs agree within about 5%).

![Union-Find logical error rate relative to PyMatching](results/accuracy_vs_pymatching.png)

### Correlated decoding

Every decoder sees the same shots (up to 6 million per point, at least 32
logical errors for every decoder), so the ratios carry paired error bars.
Logical errors of correlated Union-Find divided by those of plain Union-Find:

| | p = 0.1% | 0.2% | 0.3% | 0.5% | 0.7% |
|---|---|---|---|---|---|
| d = 3 | 0.88 ± 0.03 | 0.89 ± 0.03 | 0.93 ± 0.03 | 0.89 ± 0.02 | 0.93 ± 0.01 |
| d = 5 | 0.64 ± 0.04 | 0.62 ± 0.03 | 0.68 ± 0.03 | 0.72 ± 0.03 | 0.79 ± 0.02 |
| d = 7 | 0.33 ± 0.05 | 0.36 ± 0.03 | 0.44 ± 0.03 | 0.60 ± 0.03 | 0.68 ± 0.02 |

PyMatching's correlated matching gains about the same against plain
PyMatching. Correlated Union-Find ends 1 to 22% above correlated PyMatching
(6% at the median point), about the same gap as between the plain decoders. Error suppression, Λ = logical error per round at d = 5 / at d = 7:

| p | Union-Find | correlated UF | PyMatching | correlated PyMatching |
|---|---|---|---|---|
| 0.1% | 9.9 | 19 | 10.1 | 22 |
| 0.2% | 5.1 | 8.7 | 6.0 | 8.5 |
| 0.3% | 3.3 | 5.2 | 3.5 | 5.3 |
| 0.5% | 1.8 | 2.2 | 1.9 | 2.4 |

(At p = 0.1%, the d = 7 points rest on 32 to 119 logical errors, so those Λ
are good to 10 to 20%.) Correlated decoding costs about 3 times the time of
one pass, for both decoders; correlated Union-Find is within 10% of
correlated PyMatching at d = 5 and 9 and faster from d = 13 (4.2 against
5.8 µs per round at d = 17, p = 0.1%). [How it works](docs/decoder.md#9-correlated-decoding).

### Effective distance: every pair of faults, decoded

A distance-d code must correct every set of (d-1)/2 faults. Hernando de la
Fuente et al. found that standard correlated decoding does not: a first-pass
edge can discount several partner edges at once, as if their joint
occurrence were free. `make faults` checks it exhaustively, on every pair of
faults of the d = 5 circuit (1,906,128 pairs):

| d = 5, pairs decoded wrongly | p = 10⁻⁴ | 3·10⁻⁴ | 10⁻³ | 3·10⁻³ |
|---|---|---|---|---|
| Union-Find, PyMatching | 0 | 0 | 0 | 0 |
| correlated Union-Find, α = 1 | 425 | 367 | 320 | 284 |
| correlated PyMatching | 440 | 361 | 311 | 281 |
| correlated Union-Find, α = 0.1 | 11 | 4 | 2 | 2 |
| correlated Union-Find, α = 0.05 | 2 | 0 | 0 | 0 |

![Pairs of faults decoded wrongly vs reweighting strength; leading order at d = 3](results/fault_distance.png)

The regularized rule multiplies every conditional probability by α ≤ 1. A
small α restores the distance but gives up some of the real correlation, so
the best α depends on p: the Monte Carlo runs and the exact d = 3 enumeration
both follow the paper's form α*(p) = 1 / (1 + 10⁻³/p)
(`backlog.regularization_strength(p)`): about 0.5 at p = 0.1%, falling toward
0.1 at 10⁻⁴, where the lost distance would dominate.

### Streaming: the backlog, measured

![Sliding-window decoding: what the window costs, and whether one core keeps up with 1 µs rounds](results/streaming.png)

A real-time decoder cannot wait for the end of the experiment.
`SlidingWindowDecoder` decodes `commit + buffer` rounds at a time, keeps the
correction of the oldest `commit` rounds, carries its effect forward and
slides ([how it works](docs/decoder.md#7-sliding-windows-decoding-as-the-rounds-arrive)).

- **Left: a buffer of d rounds is enough.** On the same shots, it gives 0.7
  to 2.3% more logical errors than decoding the whole experiment at once
  (d = 3 to 9, p = 0.5%, 10 d rounds). Without a buffer: 1.4 to 2.1 times
  more.
- **Middle and right: does one core keep up?** Rounds arrive every
  microsecond, and one core decodes the windows in order, each measured in
  C++. Solid lines stay bounded: the decoder keeps up. Dashed lines grow
  without limit: that is the backlog.

| p | keeps up to | work per committed round | first to fall behind |
|---|---|---|---|
| 0.1% | d = 9 | 0.73 µs | d = 11 (1.20 µs) |
| 0.3% | d = 5 | 0.74 µs | d = 7 (1.64 µs) |

Streaming costs about twice the whole-shot work per round, since every round
is decoded once in a buffer and once in a commit region. Keeping up on
average is not the whole story either: at d = 9 and p = 0.1% the core is busy
73% of the time, and a burst of hard windows pushed one delay to 1.3 ms.

### Parallel windows: more cores, no backlog

![Parallel window decoding: accuracy, real 2-core speedup, cores needed, backlog vs cores](results/parallel.png)

`ParallelWindowDecoder` decodes core windows (commit d rounds, buffer d on
both sides) in parallel, and each seam between two cores as soon as both
have committed ([how it works](docs/decoder.md#8-parallel-windows-more-cores-no-backlog)).

- **Top left: about 1% of accuracy.** 0.8 to 1.3% more logical errors than
  whole-shot decoding on the same shots, like sliding windows.
- **Top right: real speedup.** 2 threads are 1.54 to 1.79 times faster than
  one on this 2-core machine (d = 5 to 17). A scheduling model built from the
  measured time of every window predicts the 2-thread time within 1 to 13%
  (it ignores synchronization, so it is a little optimistic).
- **Bottom: how many cores for real time.** The model on a stream of 1 µs
  rounds, with 15% headroom for its optimism:

| d | 9 | 11 | 13 | 15 | 17 |
|---|---|---|---|---|---|
| cores, p = 0.1% | 1 | 2 | 2 | 3 | 4 |
| cores, p = 0.3% | 4 | 6 | 9 | 11 | 15 |

With fewer cores the delay grows without bound (bottom right, d = 17); with
these, it stays under about a millisecond. The cost is latency: a seam's
oldest round waits about 3 d rounds of data before its commit can start.

**Measured on a real 4-core laptop** (Intel i7-8665U, 15 W, Ubuntu on WSL2,
`make scaling`), the model falls apart past 2 threads, and the new counters
say why:

![Speedup, work inflation and busy fraction vs threads on a 4-core laptop](results/scaling-i7-8665U-v0.5/scaling.png)

| threads | speedup | model | work inflation | busy |
|---|---|---|---|---|
| 2 | 1.48 to 1.66 | 1.68 to 1.80 | 1.11 to 1.21 | 88 to 96% |
| 4 | 1.61 to 2.09 | 2.60 to 2.88 | 1.57 to 1.72 | 67 to 84% |
| 8 | 0.57 to 2.18 | 3.50 to 4.07 | 2.17 to 2.56 | 18 to 65% |

Speedup is threads × busy fraction / work inflation. With 4 threads, one per
physical core, the same windows take 1.6 to 1.7 times longer than with one:
that alone caps the speedup at 2.3 to 2.5, before any waiting. The inflation does
not grow with the window size (a d = 17 window has 7 times the detectors of a
d = 9 one), which points at the clock of a 15 W chip with four busy cores
rather than at the caches, so sharing window graphs between threads would not
lift it. Threads are busy 67 to 84% of the time, which is what the schedule
of a whole shot allows (the model, with no overhead at all, gets 65 to 72%):
the scheduler itself costs nothing measurable. With 8
threads, two hyperthreads share each core and every window takes 2.2 to 2.6
times longer: no gain over 4. Compared with v0.4 on the same laptop, 8 threads
went from 0.92-1.99x to 1.21-2.18x at d ≥ 13; 4 threads stayed within the
run-to-run spread (1.6 to 2.1 both times). So the core counts above are lower
bounds for this kind of machine: real time at scale needs cores that keep
their clock under load (a server, one pinned thread per physical core) or
dedicated hardware.

### Throughput on whole experiments

![Decoding time per round of syndrome data, backlog UF vs PyMatching](results/latency.png)

One thread, Intel Xeon at 2.1 GHz (2-core cloud VM), 20,000 shots per point,
whole memory experiments of d rounds:

| d | p | UF p50 | UF p99 | UF mean | PyMatching mean |
|---|---|---|---|---|---|
| 5 | 0.1% | 0.32 µs | 3.1 µs | 0.46 µs | 0.49 µs |
| 9 | 0.1% | 2.3 µs | 11.4 µs | 2.9 µs | 3.5 µs |
| 13 | 0.1% | 8.2 µs | 26.1 µs | 9.5 µs | 11.0 µs |
| 5 | 0.3% | 1.1 µs | 8.1 µs | 1.6 µs | 1.6 µs |
| 9 | 0.3% | 11.3 µs | 41.9 µs | 11.8 µs | 12.2 µs |
| 13 | 0.3% | 38.4 µs | 97.6 µs | 40.0 µs | 40.7 µs |

### Predecoder: easy shots without Union-Find

![Work taken off Union-Find and decoding time, lazy and partial predecoders, d = 3 to 13](results/predecoder.png)

A predecoder settles every isolated defect (no other defect within two edges)
that pairs with an adjacent defect or sits next to the boundary.
`predecode="lazy"`, after Delfosse's lazy decoder
([arXiv:2001.11427](https://arxiv.org/abs/2001.11427)), settles a shot only if
all its defects are settled, and leaves any other shot to Union-Find unchanged.
`predecode="partial"` settles the isolated defects of every shot and runs
Union-Find on the rest. Both decode every single fault and every pair of faults
of the d = 5 circuit correctly. On the same 500,000 shots per point:

- **Lazy never changed an answer**, 0 out of 9,000,000. At p = 0.1% it settles
  99% of shots at d = 3, 90% at d = 5 and 66% at d = 7: in hardware, those
  shots never reach the main decoder. In software it is up to 1.9 times
  faster at small distance, and up to 8% slower once it settles few shots.
- **Partial** takes 54 to 97% of the defects off Union-Find at p = 0.1% and
  below, and is 1.1 to 1.9 times faster there. But it changes answers: at
  p = 0.3% it makes up to 12% more logical errors, and from d = 9 it is
  slower.
- **Why so little time for so many defects:** the defects a local rule can
  settle are the ones Union-Find already handles cheaply. The time goes into
  the dense clusters, which a predecoder has to leave alone.

### Real data: Google's Willow surface code experiments

![Logical error per round on Google's Willow data, d = 3, 5, 7: backlog, PyMatching and Google's shipped decoders](results/google/google_data.png)

Everything above is measured on simulated noise. Google Quantum AI published
the detection events of its below-threshold surface code memory
([Nature 638, 920 (2025)](https://doi.org/10.1038/s41586-024-08449-y), data on
[Zenodo](https://doi.org/10.5281/zenodo.13273331)): nine distance-3 codes,
four distance-5 codes and the distance-7 code, X and Z bases, 1 to 250
rounds, 50,000 shots each. `make google-data` decodes all 420 experiments
with PyMatching and backlog, plain and correlated, on Google's own SI1000
noise model of each circuit and on edge probabilities measured from the data
(the p_ij method), and scores the predictions Google shipped with the data on
the same shots ([how it works](docs/google-data.md)). Logical error per round,
fitted per code across durations and averaged per distance as the paper does:

| Decoder, on Google's SI1000 model | d = 3 | d = 5 | d = 7 | Λ |
|---|---|---|---|---|
| PyMatching | 0.976% | 0.655% | 0.411% | 1.54 |
| backlog Union-Find | 0.979% | 0.682% | 0.445% | 1.48 |
| PyMatching, correlated | 0.835% | 0.439% | 0.228% | 1.91 |
| backlog, correlated, α = 0.5 | 0.822% | 0.452% | 0.247% | 1.82 |
| Google's correlated matching, same model (shipped predictions) | 0.811% | 0.433% | 0.224% | 1.90 |
| Google's Libra, RL-tuned prior (shipped predictions) | 0.704% | 0.348% | 0.169% | 2.04 |

- **The pipeline reproduces Google's numbers.** PyMatching with correlations
  on the shipped SI1000 model lands within 3% at every distance of the
  predictions Google's own correlated matching decoder shipped with the data
  (0.228% vs 0.224% at d = 7), and the shipped Libra predictions score
  ε₇ = 0.169% and Λ = 2.04 with this fit, against the paper's
  0.171% ± 0.003% and 2.04 ± 0.02 for that decoder. Google's headline
  (ε₇ = 0.143%, Λ = 2.14) is its neural network decoder, which is not shipped.
- **Union-Find on real hardware:** equal to matching at d = 3, 4% behind at
  d = 5, 8% behind at d = 7, plain and correlated alike. Correlated decoding
  removes 16% of the logical errors at d = 3, 34% at d = 5 and 45% at d = 7,
  and the regularized rule (α = 0.5) is as good as or better than α = 1 at
  every distance.
- **Speed on real syndromes**, d = 7, 110 to 250 rounds, one laptop core:
  backlog 3.2 µs per shot per round against PyMatching's 4.0; correlated,
  7.6 against 11.1. The gap it gives up in accuracy (8 to 10%) it gets back
  in time (20 to 30%).
- **Measured edge probabilities** help the plain decoders by 3 to 4% and the
  correlated ones not at all: the correlations stay those of the SI1000
  model, and the two no longer match.

### Real time on real data: would it keep up with Willow?

![Decoding work per round of Willow syndromes against the 1.1 µs cycle at d = 3, 5, 7, and the backlog in the model at d = 7 with 1, 9, 10, 11 and 22 cores](results/google/google_stream.png)

The table above decodes a whole shot at once. A decoder attached to the
processor cannot: Willow produces a round of syndromes every 1.1 µs, and a
decoder slower than that falls behind for good. `make google-stream` puts the
28 experiments of 250 rounds through the real-time path, parallel windows
that commit d rounds with d rounds of buffer and seams of d rounds: 20,000
shots each for accuracy, 2,000 for timing, every time the best of three
passes ([details](docs/google-data.md#streaming-would-it-keep-up)):

| | d = 3 | d = 5 | d = 7 |
|---|---|---|---|
| Union-Find: decoding work per round | 0.61 µs | 2.13 µs | 4.04 µs |
| Union-Find: cores by the model (lower bound) | 1 | 3 | 5 |
| Union-Find: measured on a 4-core laptop | 0.23 µs per round, 18 of 18 experiments keep up | 0.90 µs, 6 of 8 keep up | 1.82 µs, 0 of 2 keep up |
| Correlated, α = 0.5: decoding work per round | 1.30 µs | 4.96 µs | 10.02 µs |
| Correlated, α = 0.5: cores by the model (lower bound) | 3 | 7 | 11 |
| Correlated, α = 0.5: measured on a 4-core laptop | 0.49 µs, 18 of 18 keep up | 2.11 µs, 0 of 8 keep up | 4.16 µs, 0 of 2 keep up |

- **Windowing raises the logical error per round by about 1%.** Relative
  to whole-shot decoding of the same shots, on the experiments of 50, 90 and
  130 rounds (d = 3, 5, 7), 50,000 shots each: +0.29% ± 0.05%,
  +1.09% ± 0.16% and +0.76% ± 0.28% for plain Union-Find, +0.95% ± 0.08%,
  +1.22% ± 0.16% and +1.20% ± 0.28% for correlated decoding, with more
  errors in every experiment. The ± is over shots; d = 7 is a single patch.
  The 250-round experiments resolve this poorly: their error fraction is
  close to one half and the same comparison has standard errors of 0.5 to
  1.2%.
- **On a laptop** (i7-8665U, 4 cores; throughput of batch decoding, not a
  delay), four threads decode d = 3 about five times faster than Willow
  produces syndromes, keep up at d = 5 in 6 experiments of 8 with plain
  Union-Find, and fall behind beyond: 1.82 µs per round at d = 7.
- **The model's core counts are lower bounds.** Where a count could be tried
  on the laptop's 4 cores it held in 42 cases of 44; the two misses are
  d = 5 experiments the model gives 3 cores, behind even on 4 threads. At 4
  threads the model is 17 to 24% under the measured time (median per
  distance), more than its 15% headroom. The counts of 5, 7 and 11 have not
  been run on real cores.
- **In the model**, those counts keep the delay from data complete to commit
  under a millisecond (p99 at most 541 µs). With one core at d = 7,
  correlated, the decoder is 3.8 s behind after 0.46 s of syndromes; with 9
  cores it still drifts; from 10 on the delay is flat.

### Hardware (v0: 1D, unweighted)

Union-Find core in VHDL, bit-exact against its golden model on 10,000+
vectors (N = 8 to 128). Cluster parity comes from a Kogge-Stone parallel
prefix scan, so the clock holds up as the chain grows: after place and route
on an iCE40 HX8K, 101 MHz at N = 8 and still 41 MHz at N = 128, where the
first version's ripple chains fall to 9.8 MHz. [Details](hardware/README.md).

## Use it

```bash
pip install backlog-qec   # or the latest: pip install git+https://github.com/jcedrik/backlog
```

```python
import stim
import backlog

p = 0.003
circuit = stim.Circuit.generated(
    "surface_code:rotated_memory_z", distance=5, rounds=50,
    after_clifford_depolarization=p, before_round_data_depolarization=p,
    before_measure_flip_probability=p, after_reset_flip_probability=p)
dets, obs = circuit.compile_detector_sampler().sample(20_000, separate_observables=True)

decoder = backlog.UnionFindDecoder.from_circuit(circuit)  # weighted by default
print("plain:", (decoder.decode_batch(dets) != obs).any(axis=1).mean())

# Correlated (two passes); alpha < 1 is the regularized rule of arXiv:2610.26785
corr = backlog.UnionFindDecoder.from_circuit(
    circuit, correlated=True, alpha=backlog.regularization_strength(p))
print("correlated:", (corr.decode_batch(dets) != obs).any(axis=1).mean())

# Streaming: 5 rounds committed per window, 5 rounds of buffer
window = backlog.SlidingWindowDecoder.from_circuit(circuit, commit=5, buffer=5, correlated=True)
print("windowed:", (window.decode_batch(dets) != obs).any(axis=1).mean())

# A predecoder in front: shots made only of isolated, easy defects skip Union-Find
lazy = backlog.UnionFindDecoder.from_circuit(circuit, predecode="lazy")
print("with predecoder:", (lazy.decode_batch(dets) != obs).any(axis=1).mean())

# Parallel windows on 2 threads (same answer for any number of threads)
parallel = backlog.ParallelWindowDecoder.from_circuit(circuit, commit=5, buffer=5, threads=2)
print("parallel:", (parallel.decode_batch(dets) != obs).any(axis=1).mean())
```

As sinter decoders (`backlog-uf`, `backlog-uf-corr`, `backlog-uf-pre`, `backlog-uf-unweighted`),
from Python:

```python
stats = sinter.collect(
    num_workers=4, tasks=tasks, decoders=["backlog-uf-corr", "uf-window"], max_shots=10**6,
    custom_decoders={**backlog.sinter_decoders(),
                     "uf-window": backlog.SinterSlidingWindowDecoder(commit=5, buffer=5)})
```

or from the command line:

```bash
sinter collect --circuits circuit.stim --decoders backlog-uf-corr pymatching \
    --custom_decoders_module_function "backlog:sinter_decoders" \
    --max_shots 100000 --processes 4 --save_resume_filepath stats.csv
```

Using PyMatching's correlated matching on a Stim circuit? Decompose the
model with `backlog.decompose_by_basis(dem)` rather than Stim's
`decompose_errors=True`: that is the decomposition that makes correlations
pay (see above, and [PyMatching#193](https://github.com/oscarhiggott/PyMatching/issues/193)).

## Reproduce

```bash
pip install -r requirements.txt && make install   # in a virtualenv
make test        # C++ tests and fuzzing, pytest, command-line checks
make mutants     # mutation testing, about ten minutes
make tsan        # C++ tests under ThreadSanitizer
make faults      # every pair of faults at d = 3 and 5, every decoder (~6 min)
make correlated  # correlated vs plain vs PyMatching, same shots (~15 min on 2 cores)
make noise-study # the decomposition gap with CX or CZ gates, uniform or SI1000 noise (~3 min)
make predecoder  # lazy and partial predecoders: work, accuracy, time (~10 min, idle machine)
make google-data # decode Google's Willow surface code data, backlog vs PyMatching (needs the data, see docs)
make google-stream # the same data through parallel windows: cores that keep up with a 1.1 µs cycle (~1 h, idle machine)
make google-stream-accuracy # what windowing costs in logical error, on the shorter experiments (~15 min)
make demo        # the browser demo at http://localhost:8000/demo/
make compare     # PyMatching vs Union-Find sweep with sinter (long, resumable)
make streaming   # sliding windows: accuracy, latency, backlog (a few minutes)
make parallel    # parallel windows: accuracy, speedup, cores needed (a few minutes)
make scaling     # speedup, work inflation and idle time with 1, 2, 4, ... threads
make latency     # whole-shot decoding time, on an idle machine
make hw-sim      # VHDL simulation, bit-exact (needs ghdl)
make hw          # VHDL synthesis, place and route (needs yosys, nextpnr-ice40)
make help        # everything else
```

## How correctness is checked

1. **Every correction is valid.** It must reproduce the observed syndrome.
   This is checked on every decode in every test, and the command-line
   decoder exits non-zero if it fails once.
2. **Fast equals reference.** `ReferenceDecoder` is a short, synchronous,
   obviously correct version of the algorithm. The fast event-driven decoder
   must return the same correction, edge for edge: 75,000 fuzzed cases on
   random graphs (parallel edges included), plus real surface code models.
3. **Correlated decoding is the decoder on the reweighted graph.** On 75,000
   fuzzed cases with random reweighting rules, the second pass must equal the
   reference decoder run on the explicitly reweighted graph, edge for edge,
   with one decoder reused across shots (so weights and adjacency must come
   back after every shot).
4. **Windows are checked the same way.** On 75,000 fuzzed layered graphs for
   each window decoder, half of them correlated, the committed corrections
   always reproduce the syndrome, and one window covering every round gives
   exactly the whole-shot answer. The parallel decoder must give the same
   correction with 1 and 3 threads, and the suite runs clean under
   ThreadSanitizer.
5. **The tests catch bugs.** `make mutants` injects 26 realistic bugs one at
   a time (wrong growth rate, lost radius on merge, flips not carried
   forward, a seam started before both its cores, weights not restored after
   a correlated shot, a lowered edge left out of place in the sorted
   adjacency...) and requires the suite to fail on each. It does, 26 out of 26.
6. **Accuracy and distance are gated.** pytest fails if weighted Union-Find
   exceeds 1.35 times PyMatching's logical error rate at d = 5, p = 0.5%, if
   correlated decoding does not remove at least 15% of the errors at d = 5 or
   strays more than 15% from correlated PyMatching, if a buffer of d rounds
   costs more than 5%, or if, among all 1.9 million pairs of faults at d = 5,
   plain Union-Find or the regularized rule gets a single one wrong.
7. **Hardware.** The VHDL testbench compares every output to the golden model
   bit for bit, and checks the syndrome invariant independently.

All of it runs in CI on every push, and the C++ and Python suites also run
on macOS (Apple Clang) and Windows (MSVC).

## Layout

```
src/backlog/   Python package: error model conversion, correlations, decoders, sinter plugin
cpp/           C++17 core (no dependencies): fast, reference, correlated, sliding-window and
               parallel-window decoders, tests, CLI, bindings
tests/         pytest: accuracy gates, correlated decoding, windows, sinter integration
python/        experiments: sweeps, benchmarks, fault enumeration, figures
examples/      quickstart notebook
hardware/      VHDL 1D core: golden model, RTL, testbench, synthesis, place and route
scripts/       command-line checks, mutation testing
results/       data and figures produced by the scripts
docs/          how the decoder works, related work, roadmap
```

## Limitations

- **Scaling measured on a laptop only.** On a 4-core, 15 W laptop the speedup
  tops out around 2x at 4 threads, mostly because each core slows down when
  the others are busy; the core counts above are lower bounds until
  `make scaling` runs on a server with pinned cores ([one command, about half
  an hour](docs/server-scaling.md)). The stream replays chain
  windows measured on independent shots, an approximation of one long
  experiment. On Google's data too: the model's 3 cores at d = 5 fall short
  on 4 real threads in two experiments of eight, and its 5, 7 and 11 cores
  have not been run on real cores.
- **One noise model, mostly.** The simulated numbers are for uniform
  circuit-level noise; the regularization constants in particular should be
  refitted for another model. The Google data is the exception, and there
  α = 0.5 was a guess from `regularization_strength`, not a fit.
- **α is a parameter.** The decoder does not know the physical error rate;
  `regularization_strength(p)` gives the value these benchmarks support.
- **Accuracy.** Union-Find, plain or correlated, still makes 1 to 22% more
  logical errors than the matching decoder of the same kind on simulated
  noise, 8% more on Google's distance-7 data, and 46% more than Google's best
  shipped decoder there.
- **Shared machine.** Timings come from a 2-core cloud VM. Repeat runs agree
  within about 5%, but absolute times will differ on your machine.
- **Scope.** Graphlike error models only (Stim decomposes hyperedges), up to
  64 logical observables, memory experiments (no lattice surgery yet).
- **Hardware is v0.** The VHDL core is 1D, unweighted, code capacity. Its
  numbers are not comparable to 2D surface code decoders like Helios, and
  there is no board run yet: Fmax comes from place and route.

## Roadmap

Done: Stim + PyMatching baseline, weighted event-driven Union-Find with
sinter integration, sliding-window streaming with the backlog measured,
parallel windows, correlated decoding with the regularized rule and an exact
check of the effective distance, a predecoder, a browser demo, and Google's
Willow data decoded whole and in real time. Next: measure the new scheduler on a machine
with many physical cores, correlated decoding at d = 7 and beyond by
enumerating triples of faults, then a 2D surface code core in VHDL, so one
small FPGA can do the work of many CPU cores. Details in
[docs/roadmap.md](docs/roadmap.md).

## Citing

If backlog helps your work, cite it with [CITATION.cff](CITATION.cff) (GitHub's
"Cite this repository" button), and the papers below that it builds on. Every
release is archived on Zenodo; the DOI
[10.5281/zenodo.24015235](https://doi.org/10.5281/zenodo.24015235) covers all
versions and resolves to the latest.

## References

- C. Gidney, *Stim: a fast stabilizer circuit simulator*, Quantum 5, 497 (2021)
- O. Higgott and C. Gidney, *Sparse Blossom: correcting a million errors per
  core second with minimum-weight matching*, Quantum 9, 1600 (2025)
- N. Delfosse and N. H. Nickerson, *Almost-linear time decoding algorithm for
  topological codes*, Quantum 5, 595 (2021)
- N. Delfosse and G. Zemor, *Linear-time maximum likelihood decoding of
  surface codes over the quantum erasure channel*, Phys. Rev. Research 2,
  033042 (2020)
- S. Huang, M. Newman and K. R. Brown, *Fault-tolerant weighted union-find
  decoding on the toric code*, Phys. Rev. A 102, 012419 (2020)
- A. G. Fowler, *Optimal complexity correction of correlated errors in the
  surface code*, arXiv:1310.0863 (2013)
- C. Hernando de la Fuente, J. Majaniemi, E. van Nieuwenburg and F. Frohnert,
  *Correlated decoding loses the surface code's effective distance below
  threshold*, arXiv:2610.26785 (2026)
- L. Skoric, D. E. Browne, K. M. Barnes, N. I. Gillespie and E. T. Campbell,
  *Parallel window decoding enables scalable fault tolerant quantum
  computation*, Nat. Commun. 14, 7040 (2023)
- X. Tan, F. Zhang, R. Chao, Y. Shi and J. Chen, *Scalable surface-code
  decoders with parallelization in time*, PRX Quantum 4, 040344 (2023)
- N. Liyanage, Y. Wu, S. Tagare and L. Zhong, *FPGA-based distributed
  Union-Find decoder for surface codes*, IEEE TQE (2024)
- B. M. Terhal, *Quantum error correction for quantum memories*, Rev. Mod.
  Phys. 87, 307 (2015)

## License

MIT
