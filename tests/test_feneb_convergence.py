"""Tests for the FENEB convergence criterion (src/pdynamo3-eh/pyFENEB/addOns/pyFENEB/FENEBConvergence.py).

Synthetic runs (no MD): the per-iteration free-energy profile is a fixed barrier shape plus noise, optionally
with a trend. Importing addOns.pyFENEB needs pDynamo3 (its __init__ imports pCore/pMolecule), so the usual
pDynamo3 import guard is used.
"""
import os
import sys

import numpy
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
_PDYNAMO = os.environ.get("PDYNAMO3_HOME", os.path.join(_HERE, "..", "src", "pdynamo3-eh"))
for p in (os.path.join(_HERE, "..", "src", "pdynamo3-eh", "pyFENEB"), _PDYNAMO):
    if p not in sys.path: sys.path.insert(0, p)
if not os.getenv("PDYNAMO3_PARAMETERS"):
    os.environ["PDYNAMO3_PARAMETERS"] = os.path.join(_PDYNAMO, "parameters")
if not os.getenv("PDYNAMO3_SCRATCH"):
    os.environ["PDYNAMO3_SCRATCH"] = os.path.join(_PDYNAMO, "scratch")

pytest.importorskip("pCore")

from addOns.pyFENEB import FENEBAnalysis as FA        # noqa: E402
from addOns.pyFENEB import FENEBConvergence as FC     # noqa: E402

KCAL = FA.KCAL


def _run(n, noise=0.2, trend=0.0, endpoint=0.0, seed=1, header=None):
    """n iterations; barrier ~11 kcal/mol (10 + 2 x 0.5 at the top), dA ~2; noise and trend (kcal/mol per iteration) on every image."""
    rng = numpy.random.default_rng(seed)
    s = numpy.linspace(0.0, 1.0, 21)
    base = 10.0 * numpy.exp(-((s - 0.5) / 0.25) ** 2) + 2.0 * s
    base[0] += endpoint                                    # . endpoint > 0: image 0 sits above image 1
    records = []
    for t in range(n):
        A = base + rng.normal(0.0, noise) * numpy.sin(numpy.pi * s) + trend * t * s
        records.append({"iteration": t, "rmsForce": 4.0, "arcLength": s.tolist(), "freeEnergies": (A * KCAL).tolist()})
    h = {"forceMetric": "atom_rms", "productionSteps": 2500, "timeStep": 0.001, "alignImages": True}
    h.update(header or {})
    return FA.FENEBRun("synthetic", h, records)


def test_window_statistics_white_noise():
    x = numpy.random.default_rng(3).normal(5.0, 0.3, 2000)
    st = FC.WindowStatistics(x)
    assert abs(st["R"] - 1.0) < 0.1 and abs(st["drift"]) < 0.05 and st["eps"] < 0.02


def test_window_statistics_trend_raises_R_not_s_d():
    x = numpy.arange(30) * 0.2 + numpy.random.default_rng(4).normal(0.0, 0.05, 30)
    st = FC.WindowStatistics(x)
    assert st["R"] > 5 and st["drift"] == pytest.approx(2.0, abs=0.2)


def test_stationary_run_converges_at_first_window():
    result = FC.Evaluate(_run(60))
    assert result["status"] == "converged"
    assert result["stop"]["iteration"] == 29
    assert result["stop"]["barrier"]["mean"] == pytest.approx(11.0, abs=0.3)
    assert all(p["passed"] for p in result["prerequisites"])
    assert [a["name"].split()[0] for a in result["radar"]] == ["C1", "C2", "C3", "Q1", "Q3"]
    assert all(a["passed"] for a in result["radar"])
    assert result["calibration"] and result["scale"]["kT"] == pytest.approx(0.596, abs=0.001)


def test_drifting_run_does_not_converge():
    result = FC.Evaluate(_run(60, trend=0.1))
    assert result["status"] == "not converged" and result["stop"] is None
    assert any(not ok for _n, _v, _l, ok in result["current"]["dAChecks"])


def test_short_run_is_insufficient():
    result = FC.Evaluate(_run(25))
    assert result["status"] == "insufficient" and result["current"] is None


def test_simplified_preset_has_four_conditions():
    result = FC.Evaluate(_run(60), "simplified")
    assert sum(len(result["current"][k + "Checks"]) for k in ("barrier", "dA")) == 4


def _q(result, name):
    return next(q for q in result["quality"] if q["name"] == name)


def test_endpoint_above_neighbour_fails_Q1():
    result = FC.Evaluate(_run(60, endpoint=1.5))
    assert _q(result, "Q1")["passed"] is False and _q(result, "Q1")["value"] > 1.0
    assert _q(FC.Evaluate(_run(60)), "Q1")["passed"] is True


def test_write_files(tmp_path):
    result = FC.Evaluate(_run(60))
    paths = FC.WriteFiles(result, str(tmp_path))
    assert set(paths) == {"report", "series", "profile", "summary"}
    text = open(paths["report"]).read()
    assert "STATUS: CONVERGED" in text and "Definitions" in text
    rows = [l for l in open(paths["series"]) if not l.startswith("#")]
    assert len(rows) == 60 and len(rows[-1].split()) == 10
    assert "Quality checks (current window)" in text and "kT = 0.596" in text


def test_sharp_barrier_fails_Q3a():
    run = _run(60)
    s = numpy.linspace(0.0, 1.0, 21)
    sharp = [ (10.0 * numpy.exp(-((s - 0.5) / 0.06) ** 2) * KCAL).tolist() for _ in range(60) ]
    run = FA.FENEBRun("sharp", run.header, [ {"iteration": t, "rmsForce": 4.0, "arcLength": s.tolist(), "freeEnergies": sharp[t]} for t in range(60) ])
    q = _q(FC.Evaluate(run), "Q3a")
    assert q["passed"] is False and q["value"] > 4.0 and q["unit"] == "kT"


def _geometric_run(n, slide=0.0, fold=False, seed=2):
    """Straight band of 21 images in 6 coordinates (two atoms), sigma = 0.0345 A for k = 1046; `slide`: shift of
    every centre per iteration (A); `fold`: image 10 pushed back along the band."""
    rng = numpy.random.default_rng(seed)
    base = _run(n, seed=seed)
    line = numpy.outer(numpy.linspace(0.0, 2.0, 21), [1, 0, 0, 0, 0, 0]).astype(float)
    if fold: line[10, 0] = line[8, 0]
    header = dict(base.header, forceConstants=[1046.0] * 6, temperature=300.0, dimension=6, numberOfImages=21, periods=[0.0] * 6)
    records = []
    for t, r in enumerate(base.records):
        z = line + rng.normal(0.0, 0.003, line.shape); z[:, 1] += slide * t
        records.append(dict(r, images=z.tolist(), bandLength=2.0 + rng.normal(0.0, 0.002), noise=0.3 * KCAL))
    return FA.FENEBRun("geometric", header, records)


def test_geometry_checks_pass_on_a_still_band():
    result = FC.Evaluate(_geometric_run(60))
    for name in ("Q4a", "Q4b", "Q4c", "Q5a", "Q5b"):
        assert _q(result, name)["passed"] is not None
    assert _q(result, "Q4a")["value"] == pytest.approx(0.1 / 0.0345, rel=0.05)    # . 2 A / 20 segments in thermal widths
    assert _q(result, "Q4a")["passed"] is True and _q(result, "Q5a")["passed"] is True and _q(result, "Q4c")["passed"] is True
    assert _q(result, "Q2")["value"] is not None


def test_sliding_band_fails_Q5a():
    result = FC.Evaluate(_geometric_run(60, slide=0.01))     # . 0.15 A between the window halves = 4.3 sigma
    assert result["status"] == "converged"                  # . the profile is stable ...
    assert _q(result, "Q5a")["passed"] is False             # . ... but the path is not


def test_folded_band_fails_Q4c():
    assert _q(FC.Evaluate(_geometric_run(60, fold=True)), "Q4c")["passed"] is False


def test_limits_file_and_custom_preset(tmp_path):
    saved = (FC.copy.deepcopy(FC.PRESETS), dict(FC.QUALITY_LIMITS), FC.CALIBRATION, FC.LIMITS_SOURCE)
    try:
        path = tmp_path / "limits.json"
        path.write_text('{"calibration": "test v9", "quality": {"endDepth": 5.0}, "presets": {"strict": {"epsMax": 0.1}}}')
        assert FC.LoadLimits(str(path)) == str(path)
        assert FC.QUALITY_LIMITS["step"] == 4.0                 # . keys absent from the file keep their values
        result = FC.Evaluate(_run(60, endpoint=1.5), "strict")
        assert result["calibration"] == "test v9" and _q(result, "Q1")["passed"] is True
        assert result["settings"]["epsMax"] == 0.1 and result["settings"]["window"] == 30
        custom = FC.Evaluate(_run(60), "custom", window=20, epsMax=0.8)
        assert custom["settings"]["window"] == 20 and custom["stop"]["iteration"] == 19
    finally:
        FC.PRESETS.clear(); FC.PRESETS.update(saved[0]); FC.QUALITY_LIMITS.clear(); FC.QUALITY_LIMITS.update(saved[1])
        FC.CALIBRATION, FC.LIMITS_SOURCE = saved[2], saved[3]


def test_shipped_limits_file_is_loaded():
    assert FC.LIMITS_SOURCE is not None and FC.LIMITS_SOURCE.endswith(FC.LIMITS_FILE)
    # . The shipped file, not the built-in string, supplies the calibration text.
    assert " v2: " in FC.CALIBRATION and not FC.CALIBRATION.startswith("built-in")
    assert set(FC.QUALITY_LIMITS) >= {"endDepth", "step", "overlap", "segmentRatio", "turn", "pathShift"}


def test_information_items_do_not_fail():
    result = FC.Evaluate(_geometric_run(60, slide=0.005))
    for name in ("Q2", "C1p", "N"):
        item = _q(result, name)
        assert item["info"] is True and item["passed"] is None
