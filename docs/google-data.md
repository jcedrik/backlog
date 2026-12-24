# Decoding Google's surface code experiments

Everything else in this repository is measured on simulated noise. Google
Quantum AI published the raw detection events of its below-threshold surface
code experiment on the Willow processor ([Nature 638, 920 (2025)](https://doi.org/10.1038/s41586-024-08449-y),
data on [Zenodo](https://doi.org/10.5281/zenodo.13273331), CC-BY-4.0), so
backlog can be run on a real machine's syndromes, next to PyMatching, with
one command. This page is how.

## The data

The Zenodo record holds four archives (112 GB). Only one is needed:

| archive | size | md5 | content |
|---|---|---|---|
| `google_105Q_surface_code_d3_d5_d7.zip` | 5.7 GB | `21fa6ad35b395d838ebcdbc92e364a12` | the 105-qubit processor: nine distance-3 codes, four distance-5 codes, one distance-7 code, 10 to 250 rounds each |

Download it from the record page (the download link is a plain HTTP file, so
`wget -c` resumes), check it, and unzip it into `data/google/` (ignored by
git):

```bash
mkdir -p data/google
md5sum google_105Q_surface_code_d3_d5_d7.zip     # 21fa6ad35b395d838ebcdbc92e364a12
unzip -q google_105Q_surface_code_d3_d5_d7.zip -d data/google
find data/google -name detection_events.b8 | head -3
```

Every experiment is a folder `<patch>/<basis>/r<rounds>/`, for instance
`d5_at_q4_7/Z/r50/`, with the circuit that ran (`circuit_ideal.stim`),
Google's noise model of it (`circuit_noisy_si1000_p1.stim`), the detection
events (`detection_events.b8`, Stim's bit-packed format) and the measured
logical flips (`obs_flips_actual.b8`). The script finds the experiments by
these names, so if the archive unzips into a subfolder, point `DATA` at it.

## Running

```bash
make google-data                          # all patches, all durations, about an hour
make google-data DATA=/path/to/unzipped   # the data elsewhere
python python/google_data.py data/google --patches d7_at_q6_7 --rounds 50 250   # a subset
make google-data-plot                     # redraw the figure, print the table
```

Results go to `results/google/google_data.csv` (one row per experiment,
decoding graph and decoder) and `results/google/google_data.png`. The terminal
gets a running log and, at the end, the table of logical errors per round and
the error suppression factor Λ. The CSV is rewritten after every experiment,
so a run stopped with Ctrl-C keeps what it did, and `--resume` decodes only
the experiments the CSV does not hold yet:

```bash
python python/google_data.py data/google --resume --patches d7_at_q6_7   # the distance-7 code, hours
```

The distance-3 and distance-5 experiments take about two hours on a laptop;
the distance-7 code, with 48 detectors per round and up to 250 rounds, takes
several more.

## What is decoded, and how

Two decoding graphs, both with the X/Z split of
[the decomposition write-up](correlated-decoding-decomposition.md):

- **si1000**: Google's noise model of each circuit, as shipped. Every edge
  probability comes from the device's calibrated error rates through the
  SI1000 model.
- **pij**: the same graph, with every edge probability measured from the
  detection events themselves. For detectors *i* and *j*, the correlation of
  their events gives the probability of the edge between them,
  p_ij = ½ − ½ √(1 − 4 (⟨x_i x_j⟩ − ⟨x_i⟩⟨x_j⟩) / (1 − 2⟨x_i⟩ − 2⟨x_j⟩ + 4⟨x_i x_j⟩)),
  and each detector's marginal then fixes its boundary edge (the p_ij method
  of Google's 2021 repetition code paper). Correlated decoding on this graph
  keeps the si1000 model's conditional probabilities between edges, since
  pairwise statistics cannot see them.

Five decoders on each: PyMatching, PyMatching with correlations (si1000 only,
it needs the hyperedges), backlog's Union-Find, correlated Union-Find (α = 1)
and the regularized rule (α = 0.5, the value of α*(p) around Google's error
rates). All of them decode the same shots, bit-packed, and the decoding time
per shot is recorded with the errors.

If an experiment folder carries predictions from Google's own decoders
(a `decoding_results/` folder with `*predicted*.b8` or `.01` files), they are
scored on the same shots and listed with `dem = google`;
`--rescore-google` does only that step, in minutes.

Telling X checks from Z checks needs no coordinates: `backlog.detector_basis`
reads it off the model (the graphlike pieces of a decomposed model never join
the two types), which is what lets `decompose_by_basis` work on Google's
circuits as it does on Stim's.

## Results

All 420 experiments, 21 million shots, decoded on one laptop core
(`results/google/google_data.csv`, `results/google/google_data.png`).
Logical error per round, fitted per code and basis across durations, then
averaged per distance:

| Decoding graph | Decoder | d = 3 | d = 5 | d = 7 | Λ (fit) |
|---|---|---|---|---|---|
| SI1000 | PyMatching | 0.976% | 0.655% | 0.411% | 1.54 |
| SI1000 | PyMatching, correlated | 0.835% | 0.439% | 0.228% | 1.91 |
| SI1000 | backlog Union-Find | 0.979% | 0.682% | 0.445% | 1.48 |
| SI1000 | backlog, correlated, α = 1 | 0.838% | 0.459% | 0.248% | 1.84 |
| SI1000 | backlog, correlated, α = 0.5 | 0.822% | 0.452% | 0.247% | 1.82 |
| p_ij | PyMatching | 0.932% | 0.619% | 0.393% | 1.54 |
| p_ij | backlog Union-Find | 0.955% | 0.654% | 0.433% | 1.49 |
| p_ij | backlog, correlated, α = 1 | 0.836% | 0.454% | 0.255% | 1.81 |
| p_ij | backlog, correlated, α = 0.5 | 0.826% | 0.467% | 0.264% | 1.77 |

Google ships the predictions of five of its decoders with every experiment
(`decoding_results/`, 2,044 files), scored here on the same shots:

| Google's decoder (shipped predictions) | d = 3 | d = 5 | d = 7 | Λ (fit) |
|---|---|---|---|---|
| correlated matching, SI1000 prior | 0.811% | 0.433% | 0.224% | 1.90 |
| correlated matching, RL-optimized prior | 0.740% | 0.397% | 0.206% | 1.90 |
| Harmony (ensemble), SI1000 prior | 0.759% | 0.398% | 0.207% | 1.92 |
| Harmony, RL-optimized prior | 0.714% | 0.375% | 0.197% | 1.90 |
| Libra (ensembled matching synthesis), RL-optimized prior | 0.704% | 0.348% | 0.169% | 2.04 |

Three checks that the pipeline measures what it should:

- PyMatching with correlations on the shipped SI1000 model is within 3% at
  every distance of Google's own correlated matching decoder with the same
  prior (0.835 / 0.439 / 0.228% against 0.811 / 0.433 / 0.224%): the graph,
  the X/Z split and the fit agree with Google's.
- The shipped Libra predictions give ε₇ = 0.169% and Λ = 2.04 with this fit;
  the paper reports 0.171% ± 0.003% and Λ = 2.04 ± 0.02 for that decoder.
  The paper's headline, ε₇ = 0.143% and Λ = 2.14, is its neural network
  decoder, not shipped.
- The X/Z split (`detector_basis`) worked on every one of the 420 circuits,
  with no hyperedge left undecomposed.

What it says about backlog: Union-Find is equal to matching at d = 3, 4%
behind at d = 5 and 8% behind at d = 7, plain and correlated alike, and
correlated Union-Find is 1%, 4% and 10% behind Google's correlated matching
on the same model;
correlated decoding removes 16%, 34% and 45% of the logical errors at
d = 3, 5, 7, and α = 0.5 is as good as or better than α = 1 throughout. On
the d = 7 experiments of 110 rounds and more, backlog decodes in 3.2 µs per
shot per round against PyMatching's 4.0 (7.6 against 11.1 with correlations),
batch decoding on one laptop core, so not a real-time latency. Measured edge
probabilities help the plain decoders by 3 to 4% but not the correlated ones,
whose conditional probabilities still come from the SI1000 model.

## Streaming: would it keep up?

The numbers above decode a whole shot at once. A decoder attached to the
processor cannot: syndromes arrive one round per cycle, 1.1 µs on Willow, and
if corrections do not follow at that pace the delay grows without bound (the
backlog problem this repository is named after). `make google-stream` puts the
250-round experiments through the real-time path instead:

```bash
make google-stream                      # about an hour, on an idle machine
make google-stream DATA=/path/to/unzipped
python python/google_stream.py data/google --resume   # carry on a stopped run
make google-stream-plot
make google-stream-accuracy             # the cost of windowing alone, about 15 minutes
```

Each shot is decoded with parallel windows (core windows that commit d rounds
with d rounds of buffer on each side, seams of d rounds; `--window` changes
the shape), plain and correlated, and three things are recorded in
`results/google/google_stream.csv`:

- **Accuracy.** Logical errors of windowed and whole-shot decoding on the
  same shots, and how many shots each gets wrong alone, so the cost of
  windowing on real syndromes is a paired comparison.
- **Work, and cores.** The work time of every window, measured in C++, gives
  the decoding work per committed round. A scheduling model then replays the
  shots end to end as one stream (a round every 1.1 µs, a window starts when
  its last round is in, N cores take ready windows in order) and reports the
  cores that keep up with 15% headroom and the delay from "the data a window
  needs is complete" to "its period is committed".
- **The model against real threads.** Wall time per shot with 1, 2, 4, ...
  threads on the machine at hand, next to the model's prediction for each
  count (`google_stream_threads.csv`), and the measured decoding time per
  round next to the cycle.

Time layers come from the circuit itself (`backlog.circuit_layers`: a
detector belongs to the readout block of its latest measurement), so no
coordinate convention is assumed.

### What came out

![Decoding work per round of Willow syndromes against the 1.1 µs cycle at d = 3, 5, 7, and the backlog in the model at d = 7 with 1, 9, 10, 11 and 22 cores](../results/google/google_stream.png)

The 28 experiments of 250 rounds (18 at d = 3, 8 at d = 5, 2 at d = 7),
20,000 shots each for accuracy and 2,000 for timing, on a laptop (Intel
i7-8665U, 4 cores, 8 hardware threads, under WSL 2). Every time is the best
of three passes.

| d | Decoder | ε cost of windowing | z | Work per round | Cores, model (lower bound) | Delay p99, model | Measured on the laptop |
|---|---|---|---|---|---|---|---|
| 3 | Union-Find | +0.20% ± 1.18% | +0.17 | 0.61 µs | 1 | 83 µs | 0.23 µs per round on 4 threads, 18 of 18 keep up |
| 3 | correlated, α = 0.5 | −0.75% ± 1.02% | −0.75 | 1.30 µs | 3 | 105 µs | 0.49 µs on 4 threads, 18 of 18 keep up |
| 5 | Union-Find | +0.59% ± 0.98% | +0.60 | 2.13 µs | 3 | 245 µs | 0.90 µs on 4 threads, 6 of 8 keep up |
| 5 | correlated, α = 0.5 | +1.35% ± 0.50% | +2.68 | 4.96 µs | 7 | 541 µs | 2.11 µs on 4 threads, 0 of 8 keep up |
| 7 | Union-Find | −0.50% ± 0.82% | −0.61 | 4.04 µs | 5 | 124 µs | 1.82 µs on 4 threads, 0 of 2 keep up |
| 7 | correlated, α = 0.5 | +0.87% ± 0.55% | +1.58 | 10.02 µs | 11 | 450 µs | 4.16 µs on 8 threads, 0 of 2 keep up |

How to read the columns:

- **ε cost** is the logical error per round of windowed decoding over that
  of whole-shot decoding, minus one, with its standard error; z is the paired
  test on the shots only one of the two gets wrong.
- **Cores** and **delay** come from the scheduling model, each the highest
  among the experiments of the distance, cores with 15% headroom. The delay
  runs from the moment the last round a window needs has arrived to the
  commit of its period, so it leaves out the wait for that data (up to 3 d
  rounds: 9.9, 16.5 and 23.1 µs at d = 3, 5, 7). The model is fed with
  best-of-three work times, so its tails say nothing about the jitter of a
  real machine.
- **Measured on the laptop** is throughput, not delay: the wall time to
  decode a batch of shots with that many threads, per round, at the thread
  count with the best average, and the number of experiments where it is
  under the 1.1 µs a round takes to arrive. No arrival clock is involved.

What the numbers say:

- **Windowing raises the logical error per round by about 1%.** That is
  relative to whole-shot decoding: ε goes from 0.80% to 0.81% for plain
  Union-Find at d = 5, not to 1.8%. The 250-round column above resolves it
  poorly: after 250 rounds the error fraction, pooled per distance, is
  between 34% and 49%, close to a coin flip, where counts hardly move
  whatever the decoder does (177,844 errors against 177,825 at d = 3), and
  its standard errors are 0.5 to 1.2%. So the cost is measured apart
  (`make google-stream-accuracy`, in
  `results/google/google_stream_accuracy.csv`) where it shows best: per
  distance, the shortest experiment that still holds 8 window periods, all
  50,000 shots, windowed against whole-shot decoding of the same shots.

  | d | Rounds | Experiments | Union-Find | z | Correlated, α = 0.5 | z |
  |---|---|---|---|---|---|---|
  | 3 | 50 | 18 | +0.29% ± 0.05% | +6.27 | +0.95% ± 0.08% | +12.20 |
  | 5 | 90 | 8 | +1.09% ± 0.16% | +6.74 | +1.22% ± 0.16% | +7.81 |
  | 7 | 130 | 2 | +0.76% ± 0.28% | +2.65 | +1.20% ± 0.28% | +4.29 |

  Windowed decoding makes more errors than whole-shot decoding in every
  experiment, for both decoders. The cost is at or below what these windows
  cost on simulated noise (0.8 to 1.3% more logical errors); plain Union-Find
  at d = 3 pays clearly less, 0.3%. Correlated decoding pays more than plain
  Union-Find at d = 3; at d = 5 and 7 the two are not told apart. The ± is
  over the shots of these experiments, not over patches, and d = 7 is a
  single patch. From experiment to experiment the estimates go from 0.0% to
  0.6% for plain Union-Find at d = 3, which is what shot noise alone gives
  (χ² = 11.3 on 17 degrees of freedom), and from 0.3% to 2.1% for correlated
  decoding, a little more than shot noise (χ² = 28.9 on 17). The 250-round
  column agrees within 1.7 standard errors. The cost is per round, from
  1 − 2P = (1 − 2ε)^rounds on the pooled shots; an inverse-variance weighted
  average of the experiments one by one gives the same numbers within 0.02%.
  Why 8 periods: the windows at the two ends of a shot are not bulk windows,
  and 8 keeps them a minority while the error fraction stays far from one
  half (22% to 42% here). The length was set before the run. A long stream
  may still pay a little differently.
- **Work.** A round of Willow syndromes takes 0.61 µs of decoding at d = 3,
  2.13 µs at d = 5 and 4.04 µs at d = 7; correlated decoding takes 2.2 to 2.5
  times that. Windows redo the rounds of their buffers, so this is 1.6 to 2.3
  times the work of decoding the whole shot at once.
- **Cores, by the model.** One core has 1.1 µs per round. The model gives 1
  core for plain Union-Find at d = 3, 3 at d = 5 and 5 at d = 7, and 3, 7 and
  11 for correlated decoding. In the model those counts keep the delay under
  a millisecond (p99 at most 541 µs, worst period 756 µs). The right panel
  is the hardest d = 7 experiment, correlated: with one core the decoder is
  3.8 s behind after 0.46 s of syndromes; with 9 cores, one below the model's
  bare minimum, it ends 9.7 ms behind and still drifts; from 10 cores on the
  delay is flat. Each point of a trace is the worst delay of a stretch of the
  stream (300 stretches), not the typical one.
- **The model's counts on real threads.** Where the count could be tried on
  the laptop's 4 cores (all of d = 3, and plain Union-Find at d = 5: 44
  cases), it held in 42. Every d = 3 experiment keeps up on no more threads
  than the model's count. At d = 5 the four experiments given 2 cores keep up on 2 threads,
  barely (1.02 to 1.09 µs per round for a 1.1 µs budget), and of the four
  given 3 cores two fall behind even on 4 threads (`d5_at_q4_7` X at 1.34 µs
  and `d5_at_q8_7` Z at 1.21 µs). The counts of 5, 7 and 11 could not be
  tried at all.
- **Why they are lower bounds.** Model over measured wall time, lowest,
  median and highest run:

  | Threads | d = 3 (36 runs) | d = 5 (16 runs) | d = 7 (4 runs) |
  |---|---|---|---|
  | 1 | +2%, +6%, +20% | +1%, +5%, +7% | +4%, +5%, +5% |
  | 2 | −16%, −3%, +11% | −11%, −4%, +3% | −17%, −10%, −7% |
  | 4 | −31%, −17%, +21% | −32%, −20%, −10% | −26%, −24%, −22% |
  | 8 | −91%, −83%, −72% | −73%, −62%, −44% | −59%, −53%, −47% |

  With one thread the windows timed one by one add up to more than the shot
  timed whole, so the work above is overstated by about 5%. From 2 threads on
  the model is optimistic, and more so as the distance grows: at 4 threads
  the measured time is more than 15% above the model in 40 runs of 56, and in
  all 4 at d = 7 (28 to 36% above), so the 15% headroom is too small on this
  machine. Four threads give 2.5 times the speed of one in the median run
  (2.0 to 3.2) where the model expects 3.1 (2.6 to 3.3), and 8 hardware
  threads on these 4 cores are slower than 4 threads in 54 runs of 56, up to
  5.6 times at d = 3. The same laptop fell short of the model on simulated
  noise too ([decoder.md](decoder.md), "Checked on a real 4-core laptop"),
  where the cause was mostly its clock dropping as cores wake up; whether a
  server with pinned cores does better is not measured here.
- **A floor that cores do not buy back.** At d = 7 the median delay in the
  model is about 56 µs for plain Union-Find and about 145 µs for correlated
  decoding, and the trace with 22 cores sits on the one with 11. Cores keep
  the queue empty; a window still has to be decoded by one of them, so only
  a faster core or a smaller window brings that down.
- **On the laptop.** Four threads decode d = 3 at 0.23 µs per round, about
  five times faster than Willow produces syndromes (0.49 µs correlated,
  twice faster), in all 18 experiments. At d = 5 plain Union-Find keeps up
  in 6 experiments of 8 (0.66 to 1.34 µs per round; one of the six is at
  1.06 µs, 96% of the budget). Beyond that it falls behind: 2.11 µs per round
  for correlated decoding at d = 5, 1.82 µs for plain Union-Find at d = 7.

The whole-shot times of this run (2.55 µs per round at d = 7, 6.33 µs
correlated) are the best of three passes over 2,000 shots on an idle machine.
The 3.2 and 7.6 µs of the section above are another measurement: one pass
over every shot of the experiments of 110 rounds and more, during the full
run.

For scale: on its 72-qubit processor Google ran a real-time decoder at
distance 5 with an average latency of 63 µs, measured on the running system
from the last round received to the correction returned
([arXiv:2408.13687](https://arxiv.org/abs/2408.13687)). The delays above are
not comparable with it: they come from a model fed with laptop timings.

What this does not measure: the syndromes come from a file, not from a control
system, so there is no network or readout latency, and the cores are those of
a laptop, not of hardware next to the fridge. Its clock ticks every 100 ns
under WSL, several percent of a window at d = 3 and negligible at d = 7. No
delay is measured on real threads: the laptop column is batch throughput. The
stream is made of the bulk windows of an experiment's shots laid end to end
(the first window of a shot and its last two are left out), not one long run.
Only the 250-round experiments are streamed. And the core counts come from a
scheduling model that real threads follow to 2 threads and that is 24% under
the measured time at 4 threads at d = 7 (median).

## Reading the numbers

The logical error per round is ε = (1 − (1 − 2 P_L)^(1/rounds)) / 2 for one
experiment; the table fits ε for each patch across its durations
(1 − 2 P_L(t) = (1 − 2ε)^t), averages the patches of each distance as the
paper does, and reports Λ = ε_d / ε_(d+2) from a fit over d = 3, 5, 7.

One thing to keep in mind when comparing with the paper: Google's best
numbers come from priors tuned on the data (reinforcement learning on the
matching graph weights) and from ensembles or a neural network. Everything
here uses the shipped noise model or plain pairwise statistics. The fair
comparison is backlog against PyMatching on the same graph, and against
Google's shipped correlated matching with the same prior, which is what the
figure shows.
