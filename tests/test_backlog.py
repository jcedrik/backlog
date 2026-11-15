"""End-to-end tests of the Python package on real Stim circuits."""
from __future__ import annotations

import numpy as np
import pymatching
import pytest
import sinter
import stim

import backlog


def surface(d: int, p: float, rounds: int | None = None) -> stim.Circuit:
    return stim.Circuit.generated(
        "surface_code:rotated_memory_z", distance=d, rounds=rounds or d,
        after_clifford_depolarization=p, after_reset_flip_probability=p,
        before_measure_flip_probability=p, before_round_data_depolarization=p)


def sample(circuit: stim.Circuit, shots: int, seed: int):
    return circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True)


def ler(pred: np.ndarray, obs: np.ndarray) -> float:
    return float(np.mean(np.any(pred != obs, axis=1)))


def test_dem_conversion_is_graphlike():
    edges = backlog.dem_to_edges(surface(5, 0.005).detector_error_model(decompose_errors=True))
    assert edges.num_edges > 0
    assert edges.skipped_hyperedges == 0
    assert edges.conflicting_parallel_edges == 0
    assert np.all(edges.b <= edges.num_detectors)


def test_parallel_edges_merge_as_independent_errors():
    dem = stim.DetectorErrorModel("""
        error(0.1) D0 D1
        error(0.2) D0 D1
        error(0.3) D0 L0
        error(0.05) D0
    """)
    edges = backlog.dem_to_edges(dem)
    pair = (edges.a == 0) & (edges.b == 1)
    assert edges.p[pair][0] == pytest.approx(0.1 * 0.8 + 0.2 * 0.9)
    # Two boundary edges on D0 that disagree on L0: keep the likelier one.
    assert edges.conflicting_parallel_edges == 1
    to_boundary = (edges.a == 0) & (edges.b == edges.num_detectors)
    assert edges.obs[to_boundary][0] == 1


@pytest.mark.parametrize("weighted", [True, False])
@pytest.mark.parametrize("d", [3, 5, 7])
def test_every_correction_reproduces_its_syndrome(d, weighted):
    circuit = surface(d, 0.006)
    decoder = backlog.UnionFindDecoder.from_circuit(circuit, weighted=weighted)
    dets, _ = sample(circuit, 300, seed=d)
    for shot in dets:
        assert decoder.decode_detailed(shot).syndrome_ok


@pytest.mark.parametrize("weighted", [True, False])
def test_fast_decoder_equals_reference_on_surface_code(weighted):
    # Low weight resolution keeps the unit-round reference decoder fast.
    circuit = surface(3, 0.01)
    dem = circuit.detector_error_model(decompose_errors=True)
    fast = backlog.UnionFindDecoder.from_dem(dem, weighted=weighted, resolution=32)
    ref = backlog.ReferenceDecoder.from_dem(dem, weighted=weighted, resolution=32)
    dets, _ = sample(circuit, 500, seed=7)
    for shot in dets:
        a, b = fast.decode_detailed(shot), ref.decode_detailed(shot)
        assert np.array_equal(a.observables, b.observables)
        assert np.array_equal(a.correction, b.correction)


def test_batch_matches_single_shot_decoding():
    circuit = surface(5, 0.005)
    decoder = backlog.UnionFindDecoder.from_circuit(circuit)
    dets, _ = sample(circuit, 200, seed=3)
    batch = decoder.decode_batch(dets)
    single = np.array([decoder.decode(s) for s in dets])
    assert np.array_equal(batch, single)
    packed = np.packbits(dets.astype(np.uint8), axis=1, bitorder="little")
    out = decoder.decode_batch_bit_packed(packed)
    assert out.shape == (200, 1)
    assert decoder.latency_ns(packed).shape == (200,)


def test_weighting_closes_most_of_the_gap_to_pymatching():
    circuit = surface(5, 0.005)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, obs = sample(circuit, 20_000, seed=11)
    pm = ler(pymatching.Matching.from_detector_error_model(dem).decode_batch(dets), obs)
    weighted = ler(backlog.UnionFindDecoder.from_dem(dem, weighted=True).decode_batch(dets), obs)
    unweighted = ler(backlog.UnionFindDecoder.from_dem(dem, weighted=False).decode_batch(dets), obs)
    assert weighted < unweighted
    assert weighted < 1.35 * pm


def test_sinter_integration():
    task = sinter.Task(circuit=surface(3, 0.005), json_metadata={"d": 3})
    stats = sinter.collect(
        num_workers=1, tasks=[task], decoders=["backlog-uf"],
        custom_decoders=backlog.sinter_decoders(), max_shots=2_000, max_errors=500)
    assert len(stats) == 1
    assert stats[0].shots == 2_000
    assert 0 < stats[0].errors < 200


# ---------------------------------------------------------------- windows


def test_detector_layers_follow_rounds():
    dem = surface(3, 0.005, rounds=4).detector_error_model(decompose_errors=True)
    layers = backlog.detector_layers(dem)
    assert layers.min() == 0 and layers.max() == 4
    assert np.all(np.diff(layers) >= 0)
    assert np.bincount(layers).tolist() == [4, 8, 8, 8, 4]


def test_one_window_is_exactly_the_whole_shot_decoder():
    circuit = surface(5, 0.005)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, _ = sample(circuit, 5_000, seed=3)
    whole = backlog.UnionFindDecoder.from_dem(dem)
    window = backlog.SlidingWindowDecoder.from_dem(dem, commit=6, buffer=0)
    assert window.num_windows == 1
    np.testing.assert_array_equal(window.decode_batch(dets), whole.decode_batch(dets))
    for shot in dets[:50]:
        a, b = window.decode_detailed(shot), whole.decode_detailed(shot)
        np.testing.assert_array_equal(a.correction, b.correction)


def test_windowed_corrections_reproduce_syndromes():
    circuit = surface(5, 0.008, rounds=20)
    dets, _ = sample(circuit, 300, seed=5)
    window = backlog.SlidingWindowDecoder.from_circuit(circuit, commit=3, buffer=2)
    assert window.num_windows > 5
    assert window.num_shapes <= 4  # the periodic bulk shares one decoder
    for shot in dets:
        assert window.decode_detailed(shot).syndrome_ok
    np.testing.assert_array_equal(
        window.decode_batch(dets[:50]), np.array([window.decode(s) for s in dets[:50]]))
    packed = np.packbits(dets.astype(np.uint8), axis=1, bitorder="little")
    assert window.window_latency_ns(packed).shape == (300, window.num_windows)


def test_buffer_of_d_rounds_matches_whole_shot_accuracy():
    # Same shots for every decoder, fixed seed: the comparison is paired.
    d = 5
    circuit = surface(d, 0.005, rounds=5 * d)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, obs = sample(circuit, 20_000, seed=11)

    def errors(decoder):
        return int(np.sum(np.any(decoder.decode_batch(dets) != obs, axis=1)))

    whole = errors(backlog.UnionFindDecoder.from_dem(dem))
    buffered = errors(backlog.SlidingWindowDecoder.from_dem(dem, commit=d, buffer=d))
    no_buffer = errors(backlog.SlidingWindowDecoder.from_dem(dem, commit=d, buffer=0))
    assert buffered <= 1.05 * whole
    assert no_buffer > 1.3 * buffered


def test_sinter_window_decoder():
    task = sinter.Task(circuit=surface(3, 0.005, rounds=9), json_metadata={"d": 3})
    stats = sinter.collect(
        num_workers=1, tasks=[task], decoders=["uf-window"],
        custom_decoders={"uf-window": backlog.SinterSlidingWindowDecoder(commit=3, buffer=3)},
        max_shots=2_000, max_errors=500)
    assert stats[0].shots == 2_000
    assert 0 < stats[0].errors < 400


# ------------------------------------------------------- parallel windows


def test_one_core_window_is_exactly_the_whole_shot_decoder():
    circuit = surface(5, 0.005)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, _ = sample(circuit, 3_000, seed=4)
    whole = backlog.UnionFindDecoder.from_dem(dem)
    par = backlog.ParallelWindowDecoder.from_dem(dem, commit=6, buffer=2, threads=2)
    assert par.num_windows == 1
    np.testing.assert_array_equal(par.decode_batch(dets), whole.decode_batch(dets))


def test_parallel_answer_does_not_depend_on_threads():
    circuit = surface(5, 0.008, rounds=24)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, _ = sample(circuit, 300, seed=6)
    one = backlog.ParallelWindowDecoder.from_dem(dem, commit=3, buffer=2, seam=2, threads=1)
    two = backlog.ParallelWindowDecoder.from_dem(dem, commit=3, buffer=2, seam=2, threads=2)
    kinds = [w[0] for w in one.windows]
    assert kinds[:4] == ["core", "seam", "core", "seam"]
    for shot in dets:
        a, b = one.decode_detailed(shot), two.decode_detailed(shot)
        assert a.syndrome_ok
        np.testing.assert_array_equal(a.correction, b.correction)
    packed = np.packbits(dets.astype(np.uint8), axis=1, bitorder="little")
    assert two.window_latency_ns(packed).shape == (300, two.num_windows)
    assert two.shot_latency_ns(packed).shape == (300,)


def test_parallel_windows_match_whole_shot_accuracy():
    d = 5
    circuit = surface(d, 0.005, rounds=5 * d)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, obs = sample(circuit, 20_000, seed=11)

    def errors(decoder):
        return int(np.sum(np.any(decoder.decode_batch(dets) != obs, axis=1)))

    whole = errors(backlog.UnionFindDecoder.from_dem(dem))
    parallel = errors(backlog.ParallelWindowDecoder.from_dem(dem, commit=d, buffer=d, threads=2))
    assert parallel <= 1.05 * whole


def test_sinter_parallel_window_decoder():
    task = sinter.Task(circuit=surface(3, 0.005, rounds=12), json_metadata={"d": 3})
    stats = sinter.collect(
        num_workers=1, tasks=[task], decoders=["uf-parallel"],
        custom_decoders={"uf-parallel": backlog.SinterParallelWindowDecoder(commit=3, buffer=3)},
        max_shots=2_000, max_errors=500)
    assert stats[0].shots == 2_000
    assert 0 < stats[0].errors < 400


def test_circuit_layers_need_no_coordinates():
    """Detector time layers from the measurements, equal to the coordinate ones."""
    for task in ("rotated_memory_z", "rotated_memory_x", "unrotated_memory_z"):
        for d, rounds in ((3, 1), (3, 7), (5, 12)):
            circuit = stim.Circuit.generated(f"surface_code:{task}", distance=d, rounds=rounds,
                                             after_clifford_depolarization=1e-3,
                                             before_measure_flip_probability=1e-3)
            want = backlog.detector_layers(circuit.detector_error_model())
            assert np.array_equal(backlog.circuit_layers(circuit), want)
            assert want.max() == rounds  # one layer per round, one for the final data readout
    # without coordinates the window decoders fall back on it, and decode the same
    circuit = surface(3, 0.004, 12)
    bare = stim.Circuit("\n".join(
        line.split("(")[0] + " " + line.split(")", 1)[1] if line.strip().startswith("DETECTOR(") else line
        for line in str(circuit.flattened()).splitlines() if not line.startswith("QUBIT_COORDS")))
    assert bare.num_detectors == circuit.num_detectors
    with pytest.raises(ValueError):
        backlog.detector_layers(bare.detector_error_model())
    dets = circuit.compile_detector_sampler(seed=5).sample(300)
    for cls in (backlog.SlidingWindowDecoder, backlog.ParallelWindowDecoder):
        a = cls.from_circuit(circuit, commit=3, buffer=3)
        b = cls.from_circuit(bare, commit=3, buffer=3)
        assert a.num_layers == b.num_layers == 13
        assert np.array_equal(a.decode_batch(dets), b.decode_batch(dets))


# --- Correlated decoding ----------------------------------------------------

@pytest.mark.parametrize("task", ["rotated_memory_z", "rotated_memory_x", "unrotated_memory_z"])
@pytest.mark.parametrize("d", [3, 5])
def test_detector_basis_needs_no_coordinates(task, d):
    """The X or Z type of every detector, from the model's own structure."""
    circuit = stim.Circuit.generated(f"surface_code:{task}", distance=d, rounds=d,
                                     after_clifford_depolarization=1e-3, before_measure_flip_probability=1e-3)
    dem = circuit.detector_error_model(decompose_errors=True)
    basis = backlog.detector_basis(dem)
    assert set(basis.tolist()) == {0, 1}
    if task.startswith("rotated"):  # Stim's coordinates agree; 1 marks the checks protecting the observable
        want = backlog.surface_code_basis(dem)
        assert np.array_equal(basis, want if task.endswith("_z") else 1 - want)
    # no piece of the decomposed model joins the two types
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets: list[int] = []
        for t in inst.targets_copy() + [stim.DemTarget.separator()]:
            if t.is_separator():
                assert len({int(basis[x]) for x in dets}) <= 1, inst
                dets = []
            elif t.is_relative_detector_id():
                dets.append(t.val)
    # the split works, which it did not for the unrotated code's coordinates
    split = backlog.decompose_by_basis(dem)
    assert split.num_errors == dem.num_errors
    with pytest.raises(ValueError):  # an undecomposed model cannot be told apart
        backlog.detector_basis(circuit.detector_error_model())


def test_correlation_table_of_a_decomposed_y_error():
    # A Y error seen as an X edge (D0 D1) and a Z edge (D2 D3), plus each edge
    # on its own: P(D2 D3 | D0 D1) = P(Y) / P(D0 D1).
    dem = stim.DetectorErrorModel("""
        error(0.01) D0 D1 ^ D2 D3
        error(0.02) D0 D1
        error(0.03) D2 D3 L0
        error(0.05) D2
        error(0.05) D3
        error(0.05) D0
    """)
    edges = backlog.dem_to_edges(dem)
    corr = backlog.dem_correlations(dem, edges)
    index = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(edges.a, edges.b))}
    x, z = index[(0, 1)], index[(2, 3)]
    p_x = 0.01 * 0.98 + 0.02 * 0.99
    p_z = 0.01 * 0.97 + 0.03 * 0.99
    rules = {(e, int(corr.target[k])): corr.conditional[k]
             for e in range(edges.num_edges)
             for k in range(corr.offset[e], corr.offset[e + 1])}
    assert rules.keys() == {(x, z), (z, x)}
    assert rules[(x, z)] == pytest.approx(0.01 / p_x)
    assert rules[(z, x)] == pytest.approx(0.01 / p_z)


def test_correlated_reweighting_follows_the_rule():
    dem = surface(3, 0.002).detector_error_model(decompose_errors=True)
    edges = backlog.dem_to_edges(dem)
    corr = backlog.dem_correlations(dem, edges)
    for alpha in (1.0, 0.3):
        dec = backlog.UnionFindDecoder(edges, correlations=corr, alpha=alpha)
        offset, target, weight = dec.rules
        kept = 0
        for e in range(edges.num_edges):
            for k in range(corr.offset[e], corr.offset[e + 1]):
                f = int(corr.target[k])
                w = dec.weight_for_probability(min(0.5, alpha * corr.conditional[k]))
                if w < dec.weights[f]:
                    span = target[offset[e]:offset[e + 1]]
                    j = int(np.flatnonzero(span == f)[0])
                    assert weight[offset[e] + j] == w
                    kept += 1
        assert kept == len(target) > 0


def test_tiny_alpha_is_plain_union_find():
    circuit = surface(5, 0.004)
    dem = circuit.detector_error_model(decompose_errors=True)
    edges = backlog.dem_to_edges(dem)
    corr = backlog.dem_correlations(dem, edges)
    plain = backlog.UnionFindDecoder(edges)
    tiny = backlog.UnionFindDecoder(edges, correlations=corr, alpha=1e-9)
    assert not tiny.correlated
    dets, _ = sample(circuit, 2000, seed=11)
    assert np.array_equal(tiny.decode_batch(dets), plain.decode_batch(dets))


def test_correlated_union_find_beats_plain_and_tracks_correlated_matching():
    circuit = surface(5, 0.003)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, obs = sample(circuit, 100_000, seed=12)
    plain = backlog.UnionFindDecoder.from_dem(dem)
    corr = backlog.UnionFindDecoder.from_dem(dem, correlated=True)  # split by basis
    pmc = pymatching.Matching.from_detector_error_model(backlog.decompose_by_basis(dem),
                                                        enable_correlations=True)
    e_plain = np.sum(np.any(plain.decode_batch(dets) != obs, axis=1))
    e_corr = np.sum(np.any(corr.decode_batch(dets) != obs, axis=1))
    e_pmc = np.sum(np.any(pmc.decode_batch(dets, enable_correlations=True) != obs, axis=1))
    # Same shots: correlations remove over a third of the errors here (37% on
    # a million shots); the gate is 15%. Correlated PyMatching does about 6%
    # better; the gate is 15%.
    assert e_corr < 0.85 * e_plain
    assert e_corr < 1.15 * e_pmc


def test_correlated_windows_are_exactly_the_whole_shot_decoder():
    circuit = surface(5, 0.004, rounds=6)
    dem = circuit.detector_error_model(decompose_errors=True)
    whole = backlog.UnionFindDecoder.from_dem(dem, correlated=True, alpha=0.5)
    sliding = backlog.SlidingWindowDecoder.from_dem(dem, commit=7, buffer=0,
                                                    correlated=True, alpha=0.5)
    parallel = backlog.ParallelWindowDecoder.from_dem(dem, commit=7, buffer=0, seam=1,
                                                      threads=2, correlated=True, alpha=0.5)
    assert whole.correlated and sliding.correlated and parallel.correlated
    assert sliding.num_windows == 1 and parallel.num_windows == 1
    dets, _ = sample(circuit, 2000, seed=13)
    expected = whole.decode_batch(dets)
    assert np.array_equal(sliding.decode_batch(dets), expected)
    assert np.array_equal(parallel.decode_batch(dets), expected)


def test_correlated_parallel_windows_keep_their_accuracy():
    circuit = surface(5, 0.003, rounds=30)
    dem = circuit.detector_error_model(decompose_errors=True)
    dets, obs = sample(circuit, 20_000, seed=14)
    whole = backlog.UnionFindDecoder.from_dem(dem, correlated=True)
    one = backlog.ParallelWindowDecoder.from_dem(dem, commit=5, buffer=5, threads=1,
                                                 correlated=True)
    two = backlog.ParallelWindowDecoder.from_dem(dem, commit=5, buffer=5, threads=2,
                                                 correlated=True)
    p1 = one.decode_batch(dets)
    assert np.array_equal(p1, two.decode_batch(dets))
    e_whole = np.sum(np.any(whole.decode_batch(dets) != obs, axis=1))
    e_win = np.sum(np.any(p1 != obs, axis=1))
    assert e_win <= 1.1 * e_whole + 10


def fault_symptoms(dem: stim.DetectorErrorModel):
    """Bit-packed syndrome and logical flip of every fault (error) of a model."""
    n = dem.num_detectors
    rows, flips = [], []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        row = np.zeros(n, dtype=bool)
        flip = False
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                row[t.val] ^= True
            elif t.is_logical_observable_id():
                flip ^= True
        rows.append(np.packbits(row, bitorder="little"))
        flips.append(flip)
    return np.array(rows), np.array(flips)


def wrong(decoder, packed, flips) -> int:
    return int(np.sum((decoder.decode_batch_bit_packed(packed)[:, 0] & 1).astype(bool) != flips))


def test_stim_decomposition_costs_correlated_decoding_a_unit_of_distance():
    # Exhaustive: each of the 286 faults of the d = 3 circuit on its own. On
    # Stim's own decomposition, standard correlated decoding gets some wrong;
    # plain Union-Find and the regularized rule do not.
    dem = surface(3, 1e-3).detector_error_model(decompose_errors=True)
    packed, flips = fault_symptoms(dem)
    assert len(flips) == 286

    def failures(**kwargs) -> int:
        return wrong(backlog.UnionFindDecoder.from_dem(dem, decompose="as-is", **kwargs),
                     packed, flips)

    assert failures() == 0
    assert failures(correlated=True, alpha=1.0) > 0
    assert failures(correlated=True, alpha=0.3) == 0
    # Split by basis (the default), standard correlated decoding keeps d = 3.
    assert wrong(backlog.UnionFindDecoder.from_dem(dem, correlated=True), packed, flips) == 0


def test_every_pair_of_faults_at_distance_5():
    # All 1,906,128 pairs of faults of the d = 5 circuit, which a distance-5
    # code must correct (arXiv:2610.26785): plain Union-Find gets none wrong,
    # standard correlated decoding gets hundreds wrong, the regularized rule
    # none.
    dem = backlog.decompose_by_basis(surface(5, 1e-3).detector_error_model(decompose_errors=True))
    single, flip = fault_symptoms(dem)
    i, j = np.triu_indices(len(flip), k=1)
    packed, flips = single[i] ^ single[j], flip[i] ^ flip[j]
    assert len(flips) == 1_906_128
    edges = backlog.dem_to_edges(dem)
    corr = backlog.dem_correlations(dem, edges)
    assert wrong(backlog.UnionFindDecoder(edges), packed, flips) == 0
    assert wrong(backlog.UnionFindDecoder(edges, correlations=corr, alpha=1.0), packed, flips) > 100
    assert wrong(backlog.UnionFindDecoder(edges, correlations=corr, alpha=0.05), packed, flips) == 0


def test_sinter_correlated_decoder():
    task = sinter.Task(circuit=surface(3, 0.004), json_metadata={"d": 3})
    stats = sinter.collect(num_workers=1, tasks=[task], decoders=["backlog-uf-corr"],
                           max_shots=2000, custom_decoders=backlog.sinter_decoders())
    assert stats[0].shots == 2000
    assert stats[0].errors < 200


# ---------------------------------------------------------------- predecoder


@pytest.mark.parametrize("mode", ["lazy", "partial"])
def test_predecoder_keeps_every_single_fault_and_pair_at_distance_5(mode):
    # The predecoder only settles defects that are isolated (no other defect
    # within two edges), so its edges differ from the true faults by short
    # cycles: it must not cost distance. Checked on every single fault and
    # every pair of faults of the d = 5 circuit, which plain Union-Find decodes.
    dem = backlog.decompose_by_basis(surface(5, 1e-3).detector_error_model(decompose_errors=True))
    single, flip = fault_symptoms(dem)
    i, j = np.triu_indices(len(flip), k=1)
    pre = backlog.UnionFindDecoder(backlog.dem_to_edges(dem), predecode=mode)
    assert pre.predecode == mode
    assert wrong(pre, single, flip) == 0
    assert wrong(pre, single[i] ^ single[j], flip[i] ^ flip[j]) == 0
    assert pre.stats()["predecoded"] > len(i) // 4   # it did settle many of them


@pytest.mark.parametrize("mode", ["lazy", "partial"])
def test_predecoder_settles_most_shots_and_keeps_accuracy(mode):
    circuit = surface(5, 1e-3)
    dets, obs = sample(circuit, 20_000, seed=5)
    plain = backlog.UnionFindDecoder.from_circuit(circuit)
    pre = backlog.UnionFindDecoder.from_circuit(circuit, predecode=mode)
    errors = int(np.any(pre.decode_batch(dets) != obs, axis=1).sum())
    assert pre.stats()["predecoded"] > 0.85 * len(dets)
    assert errors <= int(np.any(plain.decode_batch(dets) != obs, axis=1).sum()) + 2
    for shot in dets[:300]:
        assert pre.decode_detailed(shot).syndrome_ok


def test_predecoder_mode_is_checked():
    edges = backlog.dem_to_edges(surface(3, 1e-3).detector_error_model(decompose_errors=True))
    assert backlog.UnionFindDecoder(edges).predecode is None
    with pytest.raises(ValueError):
        backlog.UnionFindDecoder(edges, predecode="eager")


def test_sinter_predecoder():
    task = sinter.Task(circuit=surface(3, 0.004), json_metadata={"d": 3})
    stats = sinter.collect(num_workers=1, tasks=[task], decoders=["backlog-uf-pre"],
                           max_shots=2000, custom_decoders=backlog.sinter_decoders())
    assert stats[0].shots == 2000
    assert stats[0].errors < 200
