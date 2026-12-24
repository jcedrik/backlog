"""python/google_data.py on a dataset laid out like Google's, sampled from Stim.

The real data (Zenodo 10.5281/zenodo.13273331) is 5.7 GB; this builds the
same folders and files from Stim's circuits, with the detector coordinates
stripped the way Google's circuits differ from Stim's, and runs the whole
pipeline: discovery, both decoding graphs, every decoder, Google-style
prediction files, the CSV, the fit and the figure.
"""
import csv
import importlib.util
import math
import re
import sys
from pathlib import Path

import numpy as np
import pymatching
import pytest
import stim

import backlog

spec = importlib.util.spec_from_file_location(
    "google_data", Path(__file__).resolve().parent.parent / "python" / "google_data.py")
google_data = importlib.util.module_from_spec(spec)
sys.modules["google_data"] = google_data  # dataclasses look the module up by name
spec.loader.exec_module(google_data)

P = 0.003


def strip_coordinates(circuit: stim.Circuit) -> stim.Circuit:
    """Google's circuits do not carry Stim's checkerboard coordinates."""
    lines = []
    for line in str(circuit).splitlines():
        if line.strip().startswith("QUBIT_COORDS"):
            continue
        lines.append(re.sub(r"^(\s*DETECTOR)\([^)]*\)", r"\1", line))
    return stim.Circuit("\n".join(lines))


def make_dataset(root: Path, distances=(3, 5), rounds=(3, 6), shots=4000, seed=7) -> None:
    for d in distances:
        for i, basis in enumerate("Z"):
            for r in rounds:
                r_dir = root / f"d{d}_at_q{i}_{d}" / basis / f"r{r:02d}"
                r_dir.mkdir(parents=True)
                noisy = strip_coordinates(stim.Circuit.generated(
                    f"surface_code:rotated_memory_{basis.lower()}", distance=d, rounds=r,
                    after_clifford_depolarization=P, before_round_data_depolarization=P,
                    before_measure_flip_probability=P, after_reset_flip_probability=P))
                noisy.without_noise().to_file(r_dir / "circuit_ideal.stim")
                noisy.to_file(r_dir / "circuit_noisy_si1000_p1.stim")
                noisy.compile_detector_sampler(seed=seed + 10 * d + r).sample_write(
                    shots, filepath=str(r_dir / "detection_events.b8"), format="b8",
                    obs_out_filepath=str(r_dir / "obs_flips_actual.b8"), obs_out_format="b8")
                # a prediction file the way Google ships its decoders' output
                events = stim.read_shot_data_file(path=str(r_dir / "detection_events.b8"), format="b8",
                                                  num_detectors=noisy.num_detectors)
                pred = pymatching.Matching.from_detector_error_model(
                    noisy.detector_error_model(decompose_errors=True)).decode_batch(events)
                out = r_dir / "decoding_results" / "pymatching"
                out.mkdir(parents=True)
                stim.write_shot_data_file(data=pred.astype(bool), path=str(out / "obs_flips_predicted.b8"),
                                          format="b8", num_observables=1)


@pytest.fixture(scope="module")
def dataset(tmp_path_factory):
    root = tmp_path_factory.mktemp("google")
    make_dataset(root)
    return root


def test_discovery(dataset):
    exps = google_data.discover(dataset)
    assert [(e.patch, e.basis, e.distance, e.rounds) for e in exps] == [
        ("d3_at_q0_3", "Z", 3, 3), ("d3_at_q0_3", "Z", 3, 6),
        ("d5_at_q0_5", "Z", 5, 3), ("d5_at_q0_5", "Z", 5, 6)]
    assert [e.patch for e in google_data.discover(dataset, patches=["d5_at_q0_5"], rounds=[6])] == ["d5_at_q0_5"]


def test_basis_without_coordinates(dataset):
    """Google's circuits have no Stim coordinates; the basis comes from the model itself."""
    exp = google_data.discover(dataset, patches=["d5_at_q0_5"], rounds=[6])[0]
    dem = stim.Circuit.from_file(str(exp.path / "circuit_noisy_si1000_p1.stim")).detector_error_model(
        decompose_errors=True)
    with pytest.raises(ValueError):
        backlog.surface_code_basis(dem)
    split, how = google_data.split_by_basis(dem)
    assert how == "basis"
    reference = stim.Circuit.generated("surface_code:rotated_memory_z", distance=5, rounds=6,
                                       after_clifford_depolarization=P, before_round_data_depolarization=P,
                                       before_measure_flip_probability=P, after_reset_flip_probability=P)
    want = backlog.decompose_by_basis(reference.detector_error_model(decompose_errors=True),
                                      backlog.surface_code_basis(reference.detector_error_model()))
    assert split.num_errors == want.num_errors
    assert {str(i) for i in split if i.type == "error"} == {str(i) for i in want if i.type == "error"}


def test_pij_recovers_the_model(dataset):
    """Edge probabilities measured from shots of a known model land near the model's."""
    exp = google_data.discover(dataset, patches=["d3_at_q0_3"], rounds=[6])[0]
    circuit, noisy, events, obs = google_data.load(exp, None)
    dem_split, _ = google_data.split_by_basis(google_data.si1000_dem(noisy))
    edges = backlog.dem_to_edges(dem_split)
    pij = google_data.calibrate_pij(edges, events)
    assert pij.num_edges == edges.num_edges
    big = edges.p > 2e-3  # the edges 4000 shots can measure
    assert big.sum() > 20
    ratio = pij.p[big] / edges.p[big]
    assert np.median(ratio) == pytest.approx(1.0, abs=0.25)
    assert np.all(pij.p >= google_data.P_FLOOR) and np.all(pij.p < 0.5)


def test_pipeline(dataset, tmp_path):
    out = tmp_path / "google_data.csv"
    rows = google_data.run(dataset, out, log=lambda *_: None)
    with open(out) as fh:
        assert list(csv.DictReader(fh)) == rows
    by = {(r["patch"], int(r["rounds"]), r["dem"], r["decoder"]): r for r in rows}
    decoders = {k[3] for k in by if k[2] == "si1000"}
    assert decoders == set(google_data.DECODERS)
    assert {k[3] for k in by if k[2] == "pij"} == {"pymatching", "uf", "uf-corr", "uf-corr-reg"}
    assert {k[3] for k in by if k[2] == "google"} == {"pymatching/obs_flips_predicted"}
    for r in rows:
        assert r["shots"] == "4000"
        assert 0 <= int(r["errors"]) <= 4000
        if r["dem"] != "google":
            assert r["split"] == "basis" and r["skipped_hyperedges"] == "0"
    # Google-style prediction file scored like a decoder: PyMatching on the si1000
    # graph decodes the same edges, so the two agree up to ties
    for patch, r in (("d3_at_q0_3", 3), ("d5_at_q0_5", 6)):
        ours = int(by[(patch, r, "si1000", "pymatching")]["errors"])
        theirs = int(by[(patch, r, "google", "pymatching/obs_flips_predicted")]["errors"])
        assert abs(ours - theirs) <= 0.1 * max(ours, theirs) + 5
    # the measured graph decodes about as well as the true one it was sampled from
    for patch in ("d3_at_q0_3", "d5_at_q0_5"):
        si = sum(int(by[(patch, r, "si1000", "uf")]["errors"]) for r in (3, 6))
        pij = sum(int(by[(patch, r, "pij", "uf")]["errors"]) for r in (3, 6))
        assert pij <= 1.3 * si + 10
    # more distance, fewer errors per round
    summary = google_data.summarize(rows)
    for key, per_d in summary.items():
        if key[0] == "google":
            continue
        assert per_d[5][0] < per_d[3][0], key
    table = google_data.lambda_table(summary)
    assert "uf-corr-reg" in table and "Lambda" in table
    pytest.importorskip("matplotlib")
    google_data.plot(out, tmp_path / "google_data.png")
    assert (tmp_path / "google_data.png").stat().st_size > 10_000


def test_resume_keeps_complete_experiments_and_redoes_partial_ones(dataset, tmp_path):
    out = tmp_path / "google_data.csv"
    first = google_data.run(dataset, out, patches=["d3_at_q0_3"], log=lambda *_: None)
    assert {r["rounds"] for r in first} == {"3", "6"}
    # an interrupted run: the last experiment lost its final decoder row
    last = max(i for i, r in enumerate(first) if r["dem"] != "google")
    google_data.write_rows(out, first[:last] + first[last + 1:])
    log = []
    again = google_data.run(dataset, out, resume=True, log=log.append)
    assert log[0].startswith("1 experiments already in")
    assert {(r["patch"], r["rounds"]) for r in again} == {("d3_at_q0_3", "3"), ("d3_at_q0_3", "6"),
                                                          ("d5_at_q0_5", "3"), ("d5_at_q0_5", "6")}
    assert [r for r in again if r["patch"] == "d3_at_q0_3" and r["rounds"] == "3"] == first[:len(first) // 2]
    redone = [r for r in again if r["patch"] == "d3_at_q0_3" and r["rounds"] == "6"]
    assert len(redone) == len(first) // 2  # whole again, decoded afresh
    assert {r["decoder"] for r in redone} == {r["decoder"] for r in first[len(first) // 2:]}


def test_rescore_google_replaces_the_shipped_rows(dataset, tmp_path):
    out = tmp_path / "google_data.csv"
    rows = google_data.run(dataset, out, patches=["d3_at_q0_3"], google=False, log=lambda *_: None)
    assert not [r for r in rows if r["dem"] == "google"]
    log = []
    again = google_data.rescore_google(dataset, out, log=log.append)
    assert log[0].startswith("4 prediction files from Google scored over 4 experiments")
    google = [r for r in again if r["dem"] == "google"]
    assert {(r["patch"], r["rounds"]) for r in google} == {("d3_at_q0_3", "3"), ("d3_at_q0_3", "6"),
                                                           ("d5_at_q0_5", "3"), ("d5_at_q0_5", "6")}
    assert [r for r in again if r["dem"] != "google"] == rows
    # scoring again changes nothing
    assert google_data.rescore_google(dataset, out, log=lambda *_: None) == again


@pytest.mark.parametrize("tick_ns", [1, 100, 10**9])
def test_stream(tmp_path, monkeypatch, tick_ns):
    """python/google_stream.py: windowed decoding of a long experiment, the work per
    round, the cores that keep up, and the model against real threads.

    Also on a clock that ticks every 100 ns (WSL, Windows), where a quiet window
    is timed at zero, and on one so coarse that every window is."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
    import google_stream

    timer = backlog.ParallelWindowDecoder.window_latency_ns
    monkeypatch.setattr(backlog.ParallelWindowDecoder, "window_latency_ns",
                        lambda self, events: timer(self, events) // tick_ns * tick_ns)
    timed = tick_ns < 10**9

    root = tmp_path / "data"
    make_dataset(root, distances=(3,), rounds=(6, 30), shots=1500)
    out = tmp_path / "google_stream.csv"
    rows = google_stream.run(root, shots=1500, timing_shots=100, threads=[1, 2], out=out, log=lambda *_: None)
    assert [(r["patch"], r["rounds"], r["mode"]) for r in rows] == [
        ("d3_at_q0_3", "30", "plain"), ("d3_at_q0_3", "30", "correlated")]  # the longest experiment only
    for r in rows:
        assert (r["layers"], r["commit"], r["buffer"], r["seam"]) == ("31", "3", "3", "3")
        whole, window = int(r["errors_whole"]), int(r["errors_window"])
        assert 0 < whole < 750 and abs(window - whole) <= 0.2 * whole + 10
        assert window - whole == int(r["window_only_wrong"]) - int(r["whole_only_wrong"])
        assert (float(r["work_us_per_round"]) > 0) == timed and float(r["whole_us_per_round"]) > 0
        assert 1 <= int(r["cores_minimum"]) <= int(r["cores_needed"])
        assert 0 <= float(r["utilization"]) < 1 and (float(r["utilization"]) > 0) == timed
        assert float(r["delay_p50_us"]) <= float(r["delay_p99_us"]) <= float(r["delay_max_us"])
    threads = google_stream.read_rows(out.with_name("google_stream_threads.csv"))
    assert [(t["mode"], t["threads"]) for t in threads] == [
        ("plain", "1"), ("plain", "2"), ("correlated", "1"), ("correlated", "2")]
    for t in threads:
        assert float(t["us_per_round"]) == pytest.approx(float(t["wall_us_per_shot"]) / 30)
        if t["threads"] == "1":  # the model of one thread is the measurement itself, up to timing noise
            assert -1e-9 <= float(t["model_error"]) < 1.0
    traces = google_stream.read_rows(out.with_name("google_stream_backlog.csv"))
    delays = [float(t["delay_us"]) for t in traces]
    assert {t["mode"] for t in traces} == {"plain", "correlated"}
    assert min(delays) >= 0 and (max(delays) > 0) == timed
    # a stopped run carries on: nothing left to do here
    log = []
    assert google_stream.run(root, shots=1500, timing_shots=100, threads=[1, 2], out=out, resume=True,
                             log=log.append) == rows
    assert log[0].startswith("1 experiments already in")
    summary = google_stream.summarize(rows, threads)
    assert [(s["distance"], s["mode"]) for s in summary] == [(3, "plain"), (3, "correlated")]
    assert "keeps up" in google_stream.table(summary) or "falls behind" in google_stream.table(summary)
    assert all(s["measured"] == 1 and s["keeping_up"] in (0, 1) for s in summary)
    check = google_stream.model_check(threads)
    assert [(c["threads"], c["distance"]) for c in check] == [(1, 0), (1, 3), (2, 0), (2, 3)]
    assert all(c["low"] <= c["median"] <= c["high"] and c["runs"] == 2 for c in check)
    assert "d = 3" in google_stream.table(summary, check=check)
    pytest.importorskip("matplotlib")
    google_stream.plot(out)
    assert out.with_suffix(".png").stat().st_size > 10_000


def test_stream_accuracy(tmp_path):
    """python/google_stream.py --accuracy: per distance the shortest experiment that
    holds enough window periods, whole-shot against windowed decoding, no timing."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
    import google_data
    import google_stream

    root = tmp_path / "data"
    make_dataset(root, distances=(3, 5), rounds=(6, 30, 50), shots=3000)
    exps = google_data.discover(root, None, None, None)
    # 8 periods of 2 d layers: 48 at d = 3 (r50 has 51), 80 at d = 5 (nothing that long here)
    assert google_stream.accuracy_lengths(exps) == {3: 50}
    # 4 periods: 24 layers at d = 3 (r30 has 31), 40 at d = 5 (r50 has 51)
    assert google_stream.accuracy_lengths(exps, periods=4) == {3: 30, 5: 50}
    out = tmp_path / "accuracy.csv"
    rows = google_stream.run_accuracy(root, shots=3000, periods=4, out=out, log=lambda *_: None)
    assert [(r["patch"], r["rounds"], r["mode"]) for r in rows] == [
        ("d3_at_q0_3", "30", "plain"), ("d3_at_q0_3", "30", "correlated"),
        ("d5_at_q0_5", "50", "plain"), ("d5_at_q0_5", "50", "correlated")]
    assert list(rows[0]) == google_stream.ACCURACY_FIELDS and "machine" not in rows[0]
    for r in rows:
        whole, window = int(r["errors_whole"]), int(r["errors_window"])
        assert r["shots"] == "3000" and 0 < whole < 1500 and abs(window - whole) <= 0.3 * whole + 10
        assert window - whole == int(r["window_only_wrong"]) - int(r["whole_only_wrong"])
        assert (r["commit"], r["buffer"], r["seam"]) == (r["distance"],) * 3
    # the same counts as the timed run gives on the same shots
    timed = google_stream.run(root, rounds=30, patches=["d3_at_q0_3"], shots=3000, timing_shots=50, threads=[1],
                              out=tmp_path / "timed.csv", log=lambda *_: None)
    for a, b in zip(rows[:2], timed):
        assert all(a[k] == b[k] for k in google_stream.ACCURACY_FIELDS)
    # a stopped run carries on
    log = []
    assert google_stream.run_accuracy(root, shots=3000, periods=4, out=out, resume=True, log=log.append) == rows
    assert any(line.startswith("2 experiments already in") for line in log)
    summary = google_stream.accuracy_summary(rows)
    assert [(s["distance"], s["mode"], s["rounds"], s["experiments"]) for s in summary] == [
        (3, "plain", [30], 1), (3, "correlated", [30], 1), (5, "plain", [50], 1), (5, "correlated", [50], 1)]
    assert all(math.isfinite(s["eps_cost"]) and s["eps_cost_se"] > 0 for s in summary)
    text = google_stream.accuracy_table(summary)
    assert text.count("+-") == 4 and "correlated" in text


def test_stream_accuracy_command(tmp_path, monkeypatch, capsys):
    """The command line of --accuracy: the table of a CSV, nothing to run, and options it has no use for."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
    import google_stream

    out = tmp_path / "accuracy.csv"
    google_stream.write_rows(out, google_stream.ACCURACY_FIELDS, [
        dict(patch="a", distance=3, basis="X", rounds=50, layers=51, mode=mode, commit=3, buffer=3, seam=3,
             shots=10000, errors_whole=2000, errors_window=2100, window_only_wrong=300, whole_only_wrong=200)
        for mode in google_stream.MODES])
    monkeypatch.setattr(sys, "argv", ["google_stream.py", "--accuracy", "--plot", "--out", str(out)])
    google_stream.main()
    text = capsys.readouterr().out
    assert text.count("+-") == 2 and " 3  plain           50            1     10000" in text
    for extra in (["--rounds", "50"], ["--threads", "2"]):
        monkeypatch.setattr(sys, "argv", ["google_stream.py", "--accuracy", "--plot", "--out", str(out), *extra])
        with pytest.raises(SystemExit):
            google_stream.main()
    capsys.readouterr()
    # a dataset with nothing long enough: say so, write nothing, print no table of an older file
    root = tmp_path / "data"
    make_dataset(root, distances=(3,), rounds=(6,), shots=200)
    monkeypatch.setattr(sys, "argv", ["google_stream.py", str(root), "--accuracy", "--out", str(tmp_path / "none.csv")])
    with pytest.raises(SystemExit, match="holds 8 window periods"):
        google_stream.main()
    assert not (tmp_path / "none.csv").exists() and "eps cost" not in capsys.readouterr().out


def _stream_row(patch, whole, window, only_window, only_whole, shots=10000):
    return dict(patch=patch, distance="5", basis="X", rounds="100", mode="plain", shots=str(shots),
                errors_whole=str(whole), errors_window=str(window), window_only_wrong=str(only_window),
                whole_only_wrong=str(only_whole), work_us_per_round="2.0", whole_us_per_round="1.0",
                cores_minimum="2", cores_needed="3", delay_p99_us="50", delay_max_us="80")


def _stream_timing(patch, threads, us, error=0.0):
    return dict(patch=patch, distance="5", basis="X", mode="plain", threads=str(threads),
                us_per_round=str(us), model_error=str(error))


def test_stream_summary():
    """The cost of windowing per round and the experiments that keep up, on hand-made rows."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
    import google_stream

    # two experiments, pooled: 4000 / 20000 whole-shot errors, 4200 windowed, 600 + 400 shots one gets wrong
    rows = [_stream_row("a", 1500, 1650, 350, 200), _stream_row("b", 2500, 2550, 250, 200)]
    threads = [_stream_timing("a", 1, 2.0), _stream_timing("a", 2, 0.9, -0.1),
               _stream_timing("b", 1, 2.4), _stream_timing("b", 2, 1.3, -0.3),
               _stream_timing("c", 2, 0.1, -0.9)]  # c has no row of its own: not counted
    (s,) = google_stream.summarize(rows, threads, cycle_us=1.1)
    # 1 - 2P goes from 0.60 to 0.58 over 100 rounds: eps is ln(0.58) / ln(0.60) - 1 = 6.6% higher
    assert s["eps_cost"] == pytest.approx(math.log(0.58) / math.log(0.60) - 1, rel=0.01)
    eps = (1 - 0.6 ** 0.01) / 2
    assert s["eps_cost_se"] == pytest.approx(math.sqrt(1000) / 20000 / (100 * 0.6) / eps, rel=0.01)
    assert s["z"] == pytest.approx(200 / math.sqrt(1000))
    assert (s["experiments"], s["keeping_up"], s["measured"], s["best_threads"]) == (2, 1, 2, 2)
    text = google_stream.table([s], 1.1, google_stream.model_check(threads))
    assert "1 of 2 keep up" in text and f"{s['eps_cost'] * 100:+.2f}% +- " in text and "+6.6" in text
    assert "-90%   -30%   -10%" in text
    # the budget is the cycle given, bound included: at 0.9 us a round only a keeps up, at 1.3 both do
    assert google_stream.summarize(rows, threads, cycle_us=0.9)[0]["keeping_up"] == 1
    assert google_stream.summarize(rows, threads, cycle_us=0.89)[0]["keeping_up"] == 0
    assert google_stream.summarize(rows, threads, cycle_us=1.3)[0]["keeping_up"] == 2
    # the model check takes the median, over every distance (0) and per distance
    check = {(c["threads"], c["distance"]): c for c in google_stream.model_check(threads)}
    assert set(check) == {(1, 0), (1, 5), (2, 0), (2, 5)}
    assert (check[2, 0]["low"], check[2, 0]["median"], check[2, 0]["high"], check[2, 0]["runs"]) == (-0.9, -0.3, -0.1, 3)
    # no signal left to turn into a rate: whole-shot or windowed past one half, no error, no shot
    for bad in ([_stream_row("a", 5100, 5000, 400, 500)], [_stream_row("a", 4900, 5100, 600, 400)],
                [_stream_row("a", 0, 10, 10, 0)], [_stream_row("a", 0, 0, 0, 0, shots=0)]):
        (flat,) = google_stream.summarize(bad, threads)
        assert math.isnan(flat["eps_cost"]) and "n/a" in google_stream.table([flat])
    # no timing rows: said so, not "keeps up"
    (bare,) = google_stream.summarize(rows, [])
    assert bare["measured"] == 0 and "not measured" in google_stream.table([bare])


def test_stream_numbers_in_the_readmes():
    """The READMEs and the doc quote the shipped CSVs: recompute the numbers and look for them."""
    root = Path(__file__).resolve().parent.parent
    sys.path.insert(0, str(root / "python"))
    import google_stream

    rows = google_stream.read_rows(root / "results" / "google" / "google_stream.csv")
    threads = google_stream.read_rows(root / "results" / "google" / "google_stream_threads.csv")
    if not rows:
        pytest.skip("no shipped stream results")
    summary = google_stream.summarize(rows, threads)
    en, fr, doc, changelog, roadmap = (
        " ".join((root / name).read_text(encoding="utf-8").split())  # whatever the line breaks
        for name in ("README.md", "README.fr.md", "docs/google-data.md", "CHANGELOG.md", "docs/roadmap.md"))
    for s in summary:
        work = f"{s['work_us_per_round']:.2f} µs"
        best = f"{s['best_us_per_round']:.2f} µs"
        cost = f"{s['eps_cost'] * 100:+.2f}% ± {s['eps_cost_se'] * 100:.2f}%".replace("-", "−")
        kept = f"{s['keeping_up']} of {s['measured']}"
        row = f"| {s['work_us_per_round']:.2f} µs | {s['cores_needed']} | {s['delay_p99_us']:.0f} µs |"
        assert work in en and best in en and work.replace(".", ",") in fr and best.replace(".", ",") in fr
        assert f"| {cost} | {s['z']:+.2f} | ".replace("-", "−") + row[2:] in doc and f"{kept} " in doc
    # the model's core count on the threads the laptop has (4 cores): held in 42 cases of 44
    wall = {(t["patch"], t["basis"], t["mode"], int(t["threads"])): float(t["us_per_round"]) for t in threads}
    tried = [wall[r["patch"], r["basis"], r["mode"], n] <= google_stream.CYCLE_US
             for r in rows for n in [min((n for n in (1, 2, 4) if n >= int(r["cores_needed"])), default=0)] if n]
    assert (sum(tried), len(tried)) == (42, 44)
    assert "42 cases of 44" in en and "42 cas sur 44" in fr and "44 cases), it held in 42" in doc
    check = {(c["threads"], c["distance"]): c for c in google_stream.model_check(threads)}
    for d in (3, 5, 7):
        for n in (1, 2, 4, 8):
            c = check[n, d]
            cell = ", ".join(f"{v * 100:+.0f}%".replace("-", "−") for v in (c["low"], c["median"], c["high"]))
            assert cell in doc, (n, d, cell)
    # the cost of windowing on the shorter experiments, from its own CSV
    accuracy = google_stream.read_rows(root / "results" / "google" / "google_stream_accuracy.csv")
    costs = google_stream.accuracy_summary(accuracy)
    assert [(c["distance"], c["rounds"], c["experiments"], c["shots"]) for c in costs] == [
        (3, [50], 18, 900000), (3, [50], 18, 900000), (5, [90], 8, 400000), (5, [90], 8, 400000),
        (7, [130], 2, 100000), (7, [130], 2, 100000)]
    for plain, corr in zip(costs[::2], costs[1::2]):
        cells = [f"{c['eps_cost'] * 100:+.2f}% ± {c['eps_cost_se'] * 100:.2f}%" for c in (plain, corr)]
        zs = [f"{c['z']:+.2f}" for c in (plain, corr)]
        assert (f"| {plain['distance']} | {plain['rounds'][0]} | {plain['experiments']} | {cells[0]} | {zs[0]} | "
                f"{cells[1]} | {zs[1]} |") in doc
        for cell in cells:
            assert cell in en and cell.replace(".", ",").replace("%", " %") in fr, cell
        for cell in cells:
            assert cell in changelog, cell
    # "about 1%", "0.3% for plain Union-Find at d = 3", "more errors in every experiment"
    values = [c["eps_cost"] * 100 for c in costs]
    assert values[0] == min(values) and all(0.7 < v < 1.3 for v in values[1:])
    low = f"{values[0]:.1f}"
    assert low == "0.3" and f"({low}% for plain Union-Find at d = 3)" in en and f"plain Union-Find at d = 3)" in roadmap
    assert f"({low.replace('.', ',')} % pour Union-Find simple à d = 3)" in fr
    assert all(int(r["errors_window"]) > int(r["errors_whole"]) for r in accuracy)
    # per experiment: the ranges, the chi squares and the inverse-variance average quoted in the doc
    whole_fraction = [int(r["errors_whole"]) / int(r["shots"]) for r in accuracy]
    assert f"({min(whole_fraction) * 100:.0f}% to {max(whole_fraction) * 100:.0f}% here)" in doc
    for (d, mode), quoted in {(3, "plain"): ("0.0% to 0.6%", "11.3"), (3, "correlated"): ("0.3% to 2.1%", "28.9")}.items():
        each = [google_stream.windowing_cost([r]) for r in accuracy if int(r["distance"]) == d and r["mode"] == mode]
        cost = np.array([e["eps_cost"] for e in each])
        weight = 1 / np.array([e["eps_cost_se"] for e in each]) ** 2
        mean = float((cost * weight).sum() / weight.sum())
        assert f"{cost.min() * 100:.1f}% to {cost.max() * 100:.1f}%" == quoted[0] and quoted[0] in doc
        assert f"{((cost - mean) ** 2 * weight).sum():.1f}" == quoted[1] and f"χ² = {quoted[1]} on 17" in doc
    gaps = []
    for c in costs:
        each = [google_stream.windowing_cost([r]) for r in accuracy
                if int(r["distance"]) == c["distance"] and r["mode"] == c["mode"]]
        weight = 1 / np.array([e["eps_cost_se"] for e in each]) ** 2
        gaps.append(abs(float((np.array([e["eps_cost"] for e in each]) * weight).sum() / weight.sum()) - c["eps_cost"]))
    assert 0.0001 < max(gaps) <= 0.0002 and "gives the same numbers within 0.02%" in doc
    # against the 250-round run: its standard errors, and how far apart the two are
    far = [abs(c["eps_cost"] - s["eps_cost"]) / math.hypot(c["eps_cost_se"], s["eps_cost_se"])
           for c, s in zip(costs, summary)]
    assert f"{max(far):.1f}" == "1.7" and "agrees within 1.7 standard errors" in doc
    ses = [s["eps_cost_se"] * 100 for s in summary]
    assert f"standard errors are {min(ses):.1f} to {max(ses):.1f}%" in doc
    assert f"standard errors of {min(ses):.1f} to {max(ses):.1f}%" in en
    pooled = [s["errors_whole"] / s["shots"] for s in summary]
    assert f"between {min(pooled) * 100:.0f}% and {max(pooled) * 100:.0f}%" in doc
    # the example of what "relative" means: plain Union-Find at d = 5
    c = costs[2]
    eps = (1 - (1 - 2 * c["errors_whole"] / c["shots"]) ** (1 / 90)) / 2 * 100
    assert f"ε goes from {eps:.2f}% to {eps * (1 + c['eps_cost']):.2f}% for plain Union-Find at d = 5" in doc


def test_cores_for():
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
    import google_stream

    # 6 rounds every 1.1 us is 6.6 us of budget per core and period
    assert google_stream.cores_for(3.0, 6, 1.1) == (1, 1)
    assert google_stream.cores_for(6.0, 6, 1.1) == (1, 2)    # fits, but not with 15% headroom
    assert google_stream.cores_for(20.0, 6, 1.1) == (4, 4)


def test_eps_per_round_round_trips():
    eps = 0.004
    for r in (1, 10, 250):
        p = 0.5 * (1 - (1 - 2 * eps) ** r)
        assert google_data.eps_per_round(p, r) == pytest.approx(eps, rel=1e-9)
    rows = [{"rounds": r, "shots": 10 ** 6, "p_logical": 0.5 * (1 - (1 - 2 * eps) ** r)} for r in (10, 50, 250)]
    fit, err = google_data.fit_eps(rows)
    assert fit == pytest.approx(eps, rel=1e-6) and err < 1e-4
