"""Would backlog keep up with Willow? Streaming decoding of Google's data.

python/google_data.py decodes every experiment of Google's surface code
dataset a whole shot at a time, which no real-time decoder can do: the
syndromes of a running computer arrive one round every cycle, 1.1 µs on the
Willow processor (Nature 638, 920, 2025), and corrections have to follow at
the same pace or the delay grows without bound. This script decodes the
longest experiments of the dataset (250 rounds) the way a real-time decoder
would, with parallel windows (core windows committing d rounds with d rounds
of buffer on each side, seams of d rounds), and asks three things of the very
syndromes the processor produced:

accuracy   Does windowing cost logical errors? Whole-shot and windowed
           decoding of the same shots, plain and correlated (alpha = 0.5),
           paired: only the shots where the two disagree matter. After 250
           rounds the error fraction is close to one half, so the cost is
           reported per round (see summarize).
work       How much decoding work does a round of real syndromes take, and
           so how many cores keep up with a round every 1.1 µs? Every
           window's work time is measured in C++; a scheduling model replays
           the shots as one long stream (rounds arrive on the clock, a window
           starts when its data is in, N cores take ready windows in order)
           and gives the delay between a round's data being complete and its
           correction being committed.
threads    Is the model right? Wall time per shot with 1, 2, 4, ... threads
           on this machine against the model's prediction for each count, and
           the measured decoding time per round next to the 1.1 µs cycle.

    python python/google_stream.py data/google          # on an idle machine
    python python/google_stream.py data/google --resume # carry on a stopped run
    python python/google_stream.py --plot
    python python/google_stream.py data/google --accuracy   # the cost of windowing alone, on the
                                                            # shorter experiments (about 15 minutes)

Results: results/google/google_stream.csv (one row per experiment and mode),
google_stream_threads.csv (one per thread count), google_stream_backlog.csv
(delay traces at the largest distance) and google_stream.png; --accuracy
writes google_stream_accuracy.csv. Timing wants an idle machine; the accuracy
columns do not care.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import platform
from pathlib import Path

import numpy as np

import backlog
from backlog.dem import dem_correlations, dem_to_edges
from google_data import ALPHA_REG, RESULTS, discover, load, si1000_dem, split_by_basis
from parallel_benchmark import HEADROOM, dataflow_makespan, simulate_stream, thread_counts

CYCLE_US = 1.1      # one error correction cycle of the Willow processor
REPS = 3            # interleaved timing passes, best of
MODES = ("plain", "correlated")
CSV = RESULTS / "google_stream.csv"
THREADS_CSV = RESULTS / "google_stream_threads.csv"
BACKLOG_CSV = RESULTS / "google_stream_backlog.csv"
PNG = RESULTS / "google_stream.png"
FIELDS = ["patch", "distance", "basis", "rounds", "layers", "mode", "commit", "buffer", "seam",
          "shots", "errors_whole", "errors_window", "window_only_wrong", "whole_only_wrong",
          "timing_shots", "whole_us_per_round", "work_us_per_round", "cores_minimum", "cores_needed",
          "utilization", "delay_p50_us", "delay_p99_us", "delay_max_us", "machine"]
THREAD_FIELDS = ["patch", "distance", "basis", "rounds", "mode", "threads", "wall_us_per_shot",
                 "us_per_round", "model_us_per_shot", "model_error"]
BACKLOG_FIELDS = ["patch", "distance", "basis", "mode", "cores", "stream_ms", "delay_us"]
ACCURACY_CSV = RESULTS / "google_stream_accuracy.csv"
ACCURACY_FIELDS = FIELDS[:FIELDS.index("timing_shots")]
# The accuracy run takes experiments of at least this many window periods: the
# windows at the two ends of a shot are not bulk windows, and 8 keeps them a
# minority while the error fraction stays far from one half.
PERIODS = 8


def key(row) -> tuple:
    return row["patch"], row["basis"], int(row["rounds"])


def read_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def write_rows(path: Path, fields, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def machine() -> str:
    name = platform.processor() or platform.machine()
    try:
        with open("/proc/cpuinfo") as fh:
            name = next(line.split(":", 1)[1].strip() for line in fh if line.startswith("model name"))
    except (OSError, StopIteration):
        pass
    return f"{name}, {os.cpu_count()} threads"


def cores_for(work_us: float, period_rounds: int, cycle_us: float) -> tuple[int, int]:
    """(bare minimum, with headroom) cores for work_us of decoding per period."""
    capacity = period_rounds * cycle_us
    return (max(1, math.ceil(work_us / capacity * 1.0001)),
            max(1, math.ceil(work_us * (1 + HEADROOM) / capacity)))


def prepare(exp, shots, shape=(1.0, 1.0, 1.0), log=print):
    """What both runs need from an experiment, or None when it cannot be windowed:
    (edges, correlations, layers, (commit, buffer, seam), layer count, events, observable flips)."""
    _, noisy, events, obs = load(exp, shots)
    if noisy is None:
        log(f"  {exp.path}: no circuit_noisy*.stim, skipped")
        return None
    d = exp.distance
    dem_split, _ = split_by_basis(si1000_dem(noisy))
    edges = dem_to_edges(dem_split)
    corr = dem_correlations(dem_split, edges)
    layers = backlog.circuit_layers(noisy)
    if len(layers) != edges.num_detectors:
        raise ValueError(f"{exp.path}: {len(layers)} detector layers for {edges.num_detectors} detectors")
    pairs = edges.b < edges.num_detectors
    span = int(np.max(np.abs(layers[edges.b[pairs]] - layers[edges.a[pairs]]))) if pairs.any() else 0
    commit, buffer, seam = (max(1, math.ceil(x * d)) for x in shape)
    if span > seam:
        raise ValueError(f"{exp.path}: an edge spans {span} layers, more than the seam of {seam}")
    num_layers = int(layers.max()) + 1
    if num_layers < 4 * (commit + seam):
        log(f"  {exp.patch} {exp.basis} r{exp.rounds}: too short for a stream of windows, skipped")
        return None
    return edges, corr, layers, (commit, buffer, seam), num_layers, events, obs


def errors(whole, window, events, obs) -> dict:
    """Whole-shot and windowed decoding of the same shots, paired."""
    bad_whole = (whole.decode_batch_bit_packed(events)[:, 0] & 1).astype(bool) != obs
    bad_window = (window.decode_batch_bit_packed(events)[:, 0] & 1).astype(bool) != obs
    return dict(shots=len(obs), errors_whole=int(bad_whole.sum()), errors_window=int(bad_window.sum()),
                window_only_wrong=int((bad_window & ~bad_whole).sum()),
                whole_only_wrong=int((bad_whole & ~bad_window).sum()))


def stream_experiment(exp, *, shots, timing_shots, threads, cycle_us, traces, shape=(1.0, 1.0, 1.0), log=print):
    """Rows for one experiment: (main rows, thread rows, backlog trace rows)."""
    ready = prepare(exp, shots, shape, log)
    if ready is None:
        return [], [], []
    edges, corr, layers, (commit, buffer, seam), num_layers, events, obs = ready
    d = exp.distance
    timing = np.ascontiguousarray(events[:timing_shots])
    base = dict(patch=exp.patch, distance=d, basis=exp.basis, rounds=exp.rounds, layers=num_layers)
    rows, thread_rows, trace_rows = [], [], []
    for mode in MODES:
        kw = dict(correlations=corr, alpha=ALPHA_REG) if mode == "correlated" else {}
        whole = backlog.UnionFindDecoder(edges, **kw)
        window = {n: backlog.ParallelWindowDecoder(edges, layers, commit=commit, buffer=buffer, seam=seam,
                                                   threads=n, **kw) for n in threads}
        one = window[1]
        # accuracy, on every shot
        counts = errors(whole, one, events, obs)
        # timing: interleaved passes, best of REPS per shot (the same syndromes
        # cost the same work every time, so the minimum only strips noise)
        for dec in window.values():
            dec.decode_batch_bit_packed(timing[:10])
        whole_us = np.full(len(timing), np.inf)
        wall = {n: np.full(len(timing), np.inf) for n in threads}
        work = np.full((len(timing), one.num_windows), np.inf)
        for _ in range(REPS):
            whole_us = np.minimum(whole_us, whole.latency_ns(timing) / 1000.0)
            for n in threads:
                wall[n] = np.minimum(wall[n], window[n].shot_latency_ns(timing) / 1000.0)
            work = np.minimum(work, one.window_latency_ns(timing) / 1000.0)
        kinds = [w[0] for w in one.windows]
        core_idx = [i for i, k in enumerate(kinds) if k == "core"]
        seam_idx = [i for i, k in enumerate(kinds) if k == "seam"]
        serial = np.maximum(wall[1] - work.sum(axis=1), 0.0)
        for n in threads:
            model = np.array([dataflow_makespan(work[s, core_idx], work[s, seam_idx], n)
                              for s in range(len(timing))]) + serial
            thread_rows.append(dict(
                patch=exp.patch, distance=d, basis=exp.basis, rounds=exp.rounds, mode=mode, threads=n,
                wall_us_per_shot=float(wall[n].mean()), us_per_round=float(wall[n].mean() / exp.rounds),
                model_us_per_shot=float(model.mean()),
                model_error=float(model.mean() / wall[n].mean() - 1.0)))
        # the stream: bulk periods of every shot, end to end (the first period
        # and the last two have other shapes)
        bulk = [(core_idx[i], seam_idx[i]) for i in range(1, len(core_idx) - 2)]
        cores = work[:, [c for c, _ in bulk]].reshape(-1)
        seams = work[:, [s for _, s in bulk]].reshape(-1)
        period = commit + seam
        per_period = float(cores.mean() + seams.mean())
        minimum, needed = cores_for(per_period, period, cycle_us)
        _, delay = simulate_stream(cores, seams, needed, commit, buffer, seam, cycle_us)
        rows.append(dict(
            base, mode=mode, commit=commit, buffer=buffer, seam=seam, **counts,
            timing_shots=len(timing), whole_us_per_round=float(whole_us.mean() / exp.rounds),
            work_us_per_round=per_period / period, cores_minimum=minimum, cores_needed=needed,
            utilization=per_period / (needed * period * cycle_us),
            delay_p50_us=float(np.percentile(delay, 50)), delay_p99_us=float(np.percentile(delay, 99)),
            delay_max_us=float(delay.max()), machine=machine()))
        r = rows[-1]
        best = min(thread_rows[-len(threads):], key=lambda t: t["us_per_round"])
        log(f"  {exp.patch} {exp.basis} r{exp.rounds} {mode:10} window {r['errors_window']}/{r['shots']} "
            f"vs whole {r['errors_whole']}  work {r['work_us_per_round']:.2f} us/round  "
            f"{needed} cores keep up (delay p99 {r['delay_p99_us']:.0f} us)  "
            f"here: {best['us_per_round']:.2f} us/round on {best['threads']} threads")
        if traces:
            for n in sorted({1, max(1, minimum - 1), minimum, needed, 2 * needed}):
                t, delay_n = simulate_stream(cores, seams, n, commit, buffer, seam, cycle_us)
                for b in np.array_split(np.arange(delay_n.size), min(300, delay_n.size)):
                    j = b[np.argmax(delay_n[b])]
                    trace_rows.append(dict(patch=exp.patch, distance=d, basis=exp.basis, mode=mode, cores=n,
                                           stream_ms=float(t[j] / 1000.0), delay_us=float(delay_n[j])))
    return rows, thread_rows, trace_rows


def run(root: Path, *, patches=None, bases=None, rounds=None, shots=20000, timing_shots=2000,
        threads=None, cycle_us=CYCLE_US, shape=(1.0, 1.0, 1.0), resume=False, out=CSV, log=print) -> list[dict]:
    exps = discover(root, patches, bases, None)
    if not exps:
        raise SystemExit(f"no experiments under {root}")
    longest = rounds or max(e.rounds for e in exps)
    exps = [e for e in exps if e.rounds == longest]
    threads = threads or thread_counts()
    if 1 not in threads:
        threads = [1] + list(threads)
    threads_csv = out.with_name(out.stem + "_threads.csv")
    backlog_csv = out.with_name(out.stem + "_backlog.csv")
    rows, thread_rows, trace_rows = [], [], []
    if resume:
        done = {}
        for r in read_rows(out):
            done.setdefault(key(r), set()).add(r["mode"])
        complete = {k for k, modes in done.items() if set(MODES) <= modes}
        rows = [r for r in read_rows(out) if key(r) in complete]
        thread_rows = [r for r in read_rows(threads_csv) if key(r) in complete]
        trace_rows = [r for r in read_rows(backlog_csv)
                      if (r["patch"], r["basis"], longest) in complete]
        exps = [e for e in exps if (e.patch, e.basis, e.rounds) not in complete]
        log(f"{len(complete)} experiments already in {out}, {len(exps)} to go")
    else:
        log(f"{len(exps)} experiments of {longest} rounds under {root}; threads {threads}; "
            f"a round every {cycle_us} us")
    top = max((e.distance for e in discover(root, patches, bases, [longest])), default=0)
    for exp in exps:
        a, b, c = stream_experiment(exp, shots=shots, timing_shots=timing_shots, threads=threads,
                                    cycle_us=cycle_us, traces=exp.distance == top, shape=shape, log=log)
        rows += a
        thread_rows += b
        trace_rows += c
        write_rows(out, FIELDS, rows)
        write_rows(threads_csv, THREAD_FIELDS, thread_rows)
        write_rows(backlog_csv, BACKLOG_FIELDS, trace_rows)
    log(f"wrote {out}")
    return read_rows(out)


# ----------------------------------------------------------- accuracy run

def accuracy_lengths(exps, shape=(1.0, 1.0, 1.0), periods: int = PERIODS) -> dict[int, int]:
    """Per distance, the shortest experiment with at least `periods` window
    periods. The paired comparison is sharpest when the error fraction is far
    from one half, so short experiments beat long ones, as long as they still
    hold a stream of windows."""
    out = {}
    for d in sorted({e.distance for e in exps}):
        commit, _, seam = (max(1, math.ceil(x * d)) for x in shape)
        fit = [e.rounds for e in exps if e.distance == d and e.rounds + 1 >= periods * (commit + seam)]
        if fit:
            out[d] = min(fit)
    return out


def run_accuracy(root: Path, *, patches=None, bases=None, shots=50000, shape=(1.0, 1.0, 1.0),
                 periods=PERIODS, resume=False, out=ACCURACY_CSV, log=print) -> list[dict]:
    """Windowed against whole-shot decoding where it shows best: no timing, every shot."""
    exps = discover(root, patches, bases, None)
    if not exps:
        raise SystemExit(f"no experiments under {root}")
    lengths = accuracy_lengths(exps, shape, periods)
    exps = [e for e in exps if lengths.get(e.distance) == e.rounds]
    if not exps:
        raise SystemExit(f"no experiment under {root} holds {periods} window periods")
    log(f"{len(exps)} experiments under {root}; rounds per distance {lengths}")
    rows = []
    if resume:
        done = {}
        for r in read_rows(out):
            done.setdefault(key(r), set()).add(r["mode"])
        complete = {k for k, modes in done.items() if set(MODES) <= modes}
        rows = [r for r in read_rows(out) if key(r) in complete]
        exps = [e for e in exps if (e.patch, e.basis, e.rounds) not in complete]
        log(f"{len(complete)} experiments already in {out}, {len(exps)} to go")
    wrote = False
    for exp in exps:
        ready = prepare(exp, shots, shape, log)
        if ready is None:
            continue
        edges, corr, layers, (commit, buffer, seam), num_layers, events, obs = ready
        for mode in MODES:
            kw = dict(correlations=corr, alpha=ALPHA_REG) if mode == "correlated" else {}
            whole = backlog.UnionFindDecoder(edges, **kw)
            window = backlog.ParallelWindowDecoder(edges, layers, commit=commit, buffer=buffer, seam=seam,
                                                   threads=max(1, (os.cpu_count() or 2) // 2), **kw)
            r = dict(patch=exp.patch, distance=exp.distance, basis=exp.basis, rounds=exp.rounds,
                     layers=num_layers, mode=mode, commit=commit, buffer=buffer, seam=seam,
                     **errors(whole, window, events, obs))
            rows.append(r)
            log(f"  {exp.patch} {exp.basis} r{exp.rounds} {mode:10} window {r['errors_window']}/{r['shots']} "
                f"vs whole {r['errors_whole']}  (only window wrong {r['window_only_wrong']}, "
                f"only whole wrong {r['whole_only_wrong']})")
        write_rows(out, ACCURACY_FIELDS, rows)
        wrote = True
    if wrote:
        log(f"wrote {out}")
    return read_rows(out) if rows else []


def accuracy_summary(rows: list[dict]) -> list[dict]:
    """One line per distance and mode: the cost of windowing per round."""
    out = []
    for d in sorted({int(r["distance"]) for r in rows}):
        for mode in MODES:
            sel = [r for r in rows if int(r["distance"]) == d and r["mode"] == mode]
            if sel:
                out.append(dict(distance=d, mode=mode, experiments=len(sel),
                                rounds=sorted({int(r["rounds"]) for r in sel}), **windowing_cost(sel)))
    return out


def accuracy_table(summary: list[dict]) -> str:
    lines = ["Windowed vs whole-shot decoding of the same shots; eps cost = windowed over whole-shot logical "
             "error per round, with its standard error and z.",
             " d  mode        rounds  experiments     shots   errors window / whole     eps cost              z"]
    for s in summary:
        cost = (f"{s['eps_cost'] * 100:+6.2f}% +- {s['eps_cost_se'] * 100:.2f}%  {s['z']:+5.2f}"
                if math.isfinite(s["eps_cost"]) else "       n/a              ")
        lines.append(f"{s['distance']:2d}  {s['mode']:10}  {','.join(map(str, s['rounds'])):>6}  "
                     f"{s['experiments']:11d}  {s['shots']:8d}  {s['errors_window']:8d} / {s['errors_whole']:<8d} "
                     f"{cost}")
    return "\n".join(lines)


# ---------------------------------------------------------------- analysis

def windowing_cost(sel: list[dict]) -> dict:
    """Windowed against whole-shot decoding over experiments of one length, pooled.

    After hundreds of rounds the error fraction P sits close to one half, where
    counts barely move whatever the decoder does, so the cost of windowing is
    given per round: 1 - 2P = (1 - 2 eps)^rounds on the pooled shots, windowed
    over whole-shot. Its standard error comes from the shots only one of the
    two gets wrong (the others cancel in a paired comparison).
    """
    shots = sum(int(r["shots"]) for r in sel)
    whole = sum(int(r["errors_whole"]) for r in sel)
    window = sum(int(r["errors_window"]) for r in sel)
    b = sum(int(r["window_only_wrong"]) for r in sel)
    c = sum(int(r["whole_only_wrong"]) for r in sel)
    rounds = {int(r["rounds"]) for r in sel}
    cost = cost_se = math.nan
    s_whole = 1 - 2 * whole / shots if shots else 0.0
    s_window = 1 - 2 * window / shots if shots else 0.0
    if len(rounds) == 1 and whole > 0 and s_whole > 0 and s_window > 0:
        n_rounds = rounds.pop()
        eps_whole = (1 - s_whole ** (1 / n_rounds)) / 2
        eps_window = (1 - s_window ** (1 / n_rounds)) / 2
        cost = eps_window / eps_whole - 1.0
        cost_se = math.sqrt(b + c) / shots * s_whole ** (1 / n_rounds - 1) / n_rounds / eps_whole
    return dict(shots=shots, errors_whole=whole, errors_window=window,
                window_vs_whole=window / whole - 1.0 if whole else math.nan,
                z=(b - c) / math.sqrt(b + c) if b + c else 0.0, eps_cost=cost, eps_cost_se=cost_se)


def summarize(rows: list[dict], thread_rows: list[dict], cycle_us: float = CYCLE_US) -> list[dict]:
    """One line per distance and mode, over its experiments (see windowing_cost)."""
    out = []
    for d in sorted({int(r["distance"]) for r in rows}):
        for mode in MODES:
            sel = [r for r in rows if int(r["distance"]) == d and r["mode"] == mode]
            if not sel:
                continue
            exps = {(r["patch"], r["basis"]) for r in sel}
            tsel = [t for t in thread_rows if int(t["distance"]) == d and t["mode"] == mode
                    and (t["patch"], t["basis"]) in exps]
            by_threads, by_exp = {}, {}
            for row in tsel:
                by_threads.setdefault(int(row["threads"]), []).append(row)
                k = (row["patch"], row["basis"])
                by_exp[k] = min(by_exp.get(k, math.inf), float(row["us_per_round"]))
            best_n, best = min(((n, float(np.mean([float(t["us_per_round"]) for t in ts])))
                                for n, ts in by_threads.items()), key=lambda x: x[1], default=(0, math.nan))
            errs = [abs(float(t["model_error"])) for t in tsel if int(t["threads"]) > 1]
            out.append(dict(
                distance=d, mode=mode, experiments=len(sel), **windowing_cost(sel),
                work_us_per_round=float(np.mean([float(r["work_us_per_round"]) for r in sel])),
                whole_us_per_round=float(np.mean([float(r["whole_us_per_round"]) for r in sel])),
                cores_minimum=max(int(r["cores_minimum"]) for r in sel),
                cores_needed=max(int(r["cores_needed"]) for r in sel),
                delay_p99_us=max(float(r["delay_p99_us"]) for r in sel),
                delay_max_us=max(float(r["delay_max_us"]) for r in sel),
                best_threads=best_n, best_us_per_round=best,
                keeping_up=sum(v <= cycle_us for v in by_exp.values()), measured=len(by_exp),
                model_error_max=max(errs) if errs else math.nan))
    return out


def model_check(thread_rows: list[dict]) -> list[dict]:
    """The scheduling model against measured wall time (model / measured - 1):
    lowest, median and highest run per thread count, over every distance
    (distance 0) and per distance."""
    out = []
    for n in sorted({int(t["threads"]) for t in thread_rows}):
        for d in [0] + sorted({int(t["distance"]) for t in thread_rows}):
            errs = sorted(float(t["model_error"]) for t in thread_rows
                          if int(t["threads"]) == n and d in (0, int(t["distance"])))
            if errs:
                out.append(dict(threads=n, distance=d, runs=len(errs), low=errs[0],
                                median=float(np.median(errs)), high=errs[-1]))
    return out


def table(summary: list[dict], cycle_us: float = CYCLE_US, check: list[dict] | None = None) -> str:
    lines = [f"A round of Willow every {cycle_us} us. Windowed vs whole-shot decoding of the same shots; "
             "eps cost = windowed over whole-shot logical error per round, with its standard error and z; "
             "work = decoding per committed round; cores (model, 15% headroom) and delay p99 (model): the "
             "highest among the experiments; measured here = wall time per round, best thread count.",
             " d  mode        errors window / whole     eps cost              z   work/round  cores  delay p99   "
             "measured here"]
    for s in summary:
        cost = (f"{s['eps_cost'] * 100:+6.2f}% +- {s['eps_cost_se'] * 100:.2f}%  {s['z']:+5.2f}"
                if math.isfinite(s["eps_cost"]) else "       n/a              ")
        if s["measured"] == 0:
            here = "not measured"
        else:
            if s["keeping_up"] == s["measured"] == s["experiments"]:
                keeps = "keeps up"
            elif s["keeping_up"] == 0 and s["measured"] == s["experiments"]:
                keeps = "falls behind"
            else:
                keeps = f"{s['keeping_up']} of {s['measured']} keep up"
            here = f"{s['best_us_per_round']:.2f} us/round on {s['best_threads']} threads, {keeps}"
        lines.append(
            f"{s['distance']:2d}  {s['mode']:10}  {s['errors_window']:8d} / {s['errors_whole']:<8d} "
            f"{cost}  {s['work_us_per_round']:7.2f} us  "
            f"{s['cores_needed']:5d}  {s['delay_p99_us']:7.0f} us   {here}")
    if check:
        distances = sorted({c["distance"] for c in check})
        lines.append("Scheduling model against measured wall time, model / measured - 1 "
                     "(lowest, median, highest run):")
        lines.append("  threads  " + "".join(f"{'all' if d == 0 else f'd = {d}':^22}" for d in distances))
        for n in sorted({c["threads"] for c in check}):
            cells = {c["distance"]: c for c in check if c["threads"] == n}
            lines.append(f"  {n:7d}  " + "".join(
                f"{cells[d]['low'] * 100:+5.0f}% {cells[d]['median'] * 100:+5.0f}% {cells[d]['high'] * 100:+5.0f}%  "
                if d in cells else " " * 22 for d in distances))
    return "\n".join(lines)


def plot(out: Path = CSV, png: Path | None = None, cycle_us: float = CYCLE_US) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    rows = read_rows(out)
    thread_rows = read_rows(out.with_name(out.stem + "_threads.csv"))
    traces = read_rows(out.with_name(out.stem + "_backlog.csv"))
    if not rows:
        print(f"no rows in {out}: nothing to plot")
        return
    summary = summarize(rows, thread_rows, cycle_us)
    print(table(summary, cycle_us, model_check(thread_rows)))
    png = png or out.with_suffix(".png")
    surface, ink, ink2, muted, grid = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
    colors = {"plain": "#86b6ef", "correlated": "#123f7a"}
    labels = {"plain": "Union-Find", "correlated": f"correlated, α = {ALPHA_REG}"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.6, 5.0), dpi=200)
    fig.patch.set_facecolor(surface)
    for a in (ax, bx):
        a.set_facecolor(surface)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
        a.tick_params(axis="both", which="both", length=0, colors=muted)
        a.grid(axis="y", color=grid, linewidth=0.8, zorder=0)

    # left: decoding work per round of real syndromes, against the cycle
    distances = sorted({s["distance"] for s in summary})
    for mode in MODES:
        sel = [s for s in summary if s["mode"] == mode]
        xs = [s["distance"] for s in sel]
        for r in rows:
            if r["mode"] == mode:
                ax.plot([int(r["distance"])], [float(r["work_us_per_round"])], "o", color=colors[mode],
                        alpha=0.25, markersize=4, zorder=2)
        ax.plot(xs, [s["work_us_per_round"] for s in sel], "o-", color=colors[mode], linewidth=2,
                markersize=6, zorder=3)
        for i, s in enumerate(sel):
            n = s["cores_needed"]
            text = f"≥ {n} core{'s' if n > 1 else ''}"  # the model's count is a lower bound
            if i == len(sel) - 1:  # the series is named where its line ends
                ax.annotate(f"{labels[mode]}\n{text} (model)", (s["distance"], s["work_us_per_round"]), xytext=(10, 0),
                            textcoords="offset points", ha="left", va="center", color=colors[mode], fontsize=9.5)
            elif mode == "plain":
                ax.annotate(text, (s["distance"], s["work_us_per_round"]), xytext=(9, -7),
                            textcoords="offset points", ha="left", va="top", color=colors[mode], fontsize=9.5)
            else:
                ax.annotate(text, (s["distance"], s["work_us_per_round"]), xytext=(-9, 7),
                            textcoords="offset points", ha="right", va="bottom", color=colors[mode], fontsize=9.5)
    ax.axhline(cycle_us, color=ink, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if f"{v:e}"[0] in "25" else ""))
    ax.set_xticks(distances)
    ax.set_xlim(distances[0] - 1.6, distances[-1] + 2.6)
    low, high = ax.get_ylim()
    ax.set_ylim(low / 1.5, high * 1.25)
    ax.annotate(f"one core's budget: a round every {cycle_us} µs", (ax.get_xlim()[1], cycle_us),
                xytext=(0, 4), textcoords="offset points", ha="right", va="bottom", color=ink2, fontsize=9.5)
    ax.set_xlabel("code distance d", color=ink2)
    ax.set_ylabel("decoding work per round (µs)", color=ink2)
    ax.set_title("Work per round, and the model's core count", color=ink, fontsize=11.5, loc="left")

    # right: the backlog at the largest distance, correlated decoding
    top = max((int(t["distance"]) for t in traces), default=None)
    sel = [t for t in traces if int(t["distance"]) == top and t["mode"] == "correlated"]
    if sel:
        shown = {(t["patch"], t["basis"]) for t in sel}
        hardest = max((r for r in rows if r["mode"] == "correlated" and (r["patch"], r["basis"]) in shown),
                      key=lambda r: (int(r["cores_needed"]), float(r["work_us_per_round"])))
        first = (hardest["patch"], hardest["basis"])
        sel = [t for t in sel if (t["patch"], t["basis"]) == first]
        counts = sorted({int(t["cores"]) for t in sel})
        needed = int(hardest["cores_needed"])
        shades = plt.get_cmap("Blues")(np.linspace(0.35, 1.0, len(counts)))
        ends = []
        for n, shade in zip(counts, shades):
            pts = sorted(((float(t["stream_ms"]), float(t["delay_us"])) for t in sel if int(t["cores"]) == n))
            x, y = zip(*pts)
            bx.plot(x, y, color=shade, linewidth=2 if n == needed else 1.4, zorder=3)
            ends.append((y[-1], x[-1], n, shade))
        ends.sort()
        groups = []  # curves that end within a fifth of a decade share one label
        for y, x, n, shade in ends:
            if groups and math.log10(max(y, 1e-3)) - math.log10(max(groups[-1][0], 1e-3)) < 0.2:
                groups[-1][2].append(n)
                groups[-1][3] = shade
            else:
                groups.append([y, x, [n], shade])
        for y, x, ns, shade in groups:
            ns = sorted(ns)
            text = (f"{ns[0]} core{'s' if ns[0] > 1 else ''}" if len(ns) == 1
                    else ", ".join(map(str, ns[:-1])) + f" and {ns[-1]} cores")
            if y > 0:  # nothing to point at on a log axis otherwise
                bx.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points", va="center",
                            color=shade, fontsize=9.5)
        # a window quicker than a tick of the clock is timed at zero, and so is its delay
        low = min((float(t["delay_us"]) for t in sel if float(t["delay_us"]) > 0), default=None)
        if low is not None:
            bx.set_yscale("log")
            bx.set_ylim(bottom=10 ** math.floor(math.log10(low)) * 0.8)
        bx.yaxis.set_major_formatter(FuncFormatter(
            lambda v, _: f"{v / 1e6:g} s" if v >= 1e6 else f"{v / 1e3:g} ms" if v >= 1e3 else f"{v:g} µs"))
        bx.set_xlim(0, max(float(t["stream_ms"]) for t in sel) * 1.32)
        bx.set_xlabel("time into the stream (ms)", color=ink2)
        bx.set_ylabel("worst delay in each stretch of the stream", color=ink2)
        bx.set_title(f"The backlog in the model: d = {top}, correlated, {first[0]} {first[1]}", color=ink,
                     fontsize=11.5, loc="left")
    shots = sum(int(r["timing_shots"]) for r in rows if r["mode"] == "plain")
    fig.suptitle(f"Streaming Google's Willow syndromes through backlog: a round every {cycle_us} µs, "
                 f"{len(rows) // 2} experiments, {shots:,} timed shots", color=ink, fontsize=12, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, facecolor=surface)
    print(f"wrote {png}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("root", nargs="?", help="unzipped dataset folder (holds the d*_at_q* patches)")
    ap.add_argument("--out", help=f"CSV to write (default {CSV})")
    ap.add_argument("--patches", nargs="*", help="only these patches, e.g. d7_at_q6_7")
    ap.add_argument("--bases", nargs="*", help="only these bases, X or Z")
    ap.add_argument("--rounds", type=int, help="experiment length to stream (default: the longest)")
    ap.add_argument("--shots", type=int, help="shots per experiment for the accuracy columns (default 20000)")
    ap.add_argument("--timing-shots", type=int, default=2000, help="shots per experiment for the timing")
    ap.add_argument("--threads", nargs="*", type=int, help="thread counts to measure (default 1, 2, 4, ... all)")
    ap.add_argument("--cycle-us", type=float, default=CYCLE_US, help="time between rounds, in microseconds")
    ap.add_argument("--window", nargs=3, type=float, default=(1.0, 1.0, 1.0), metavar=("COMMIT", "BUFFER", "SEAM"),
                    help="rounds a core window commits, its buffer on each side and the seam, in units of d "
                         "(default 1 1 1)")
    ap.add_argument("--resume", action="store_true", help="keep the experiments already in --out")
    ap.add_argument("--accuracy", action="store_true",
                    help="only the cost of windowing, where it shows best: per distance the shortest experiment "
                         f"of at least --periods window periods, no timing, 50,000 shots unless --shots is given "
                         f"(default CSV {ACCURACY_CSV.name}); with --plot, print its table")
    ap.add_argument("--periods", type=int, default=PERIODS,
                    help=f"window periods an experiment must hold for --accuracy (default {PERIODS})")
    ap.add_argument("--plot", action="store_true", help="draw the figure and print the table from --out")
    args = ap.parse_args()
    if args.accuracy:
        if args.rounds is not None or args.threads is not None:
            ap.error("--accuracy picks its own experiment lengths and measures no timing: "
                     "drop --rounds and --threads (see --periods)")
        out = Path(args.out or ACCURACY_CSV)
        if not args.plot:
            if not args.root:
                ap.error("give the dataset folder, or --plot")
            run_accuracy(Path(args.root), patches=args.patches, bases=args.bases, shots=args.shots or 50000,
                         shape=tuple(args.window), periods=args.periods, resume=args.resume, out=out)
        print(accuracy_table(accuracy_summary(read_rows(out))))
        return
    out = Path(args.out or CSV)
    if args.plot:
        plot(out, cycle_us=args.cycle_us)
        return
    if not args.root:
        ap.error("give the dataset folder, or --plot")
    run(Path(args.root), patches=args.patches, bases=args.bases, rounds=args.rounds, shots=args.shots or 20000,
        timing_shots=args.timing_shots, threads=args.threads, cycle_us=args.cycle_us,
        shape=tuple(args.window), resume=args.resume, out=out)
    plot(out, cycle_us=args.cycle_us)


if __name__ == "__main__":
    main()
