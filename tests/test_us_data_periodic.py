"""USRun.stats() must average a periodic (dihedral) window next to its own
target: samples 179 and -179 around a 180-degree target average to 180,
not 0. Non-periodic components are unchanged."""
import os
import sys

import numpy
import pytest

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_REPO, "src"))

us_data = pytest.importorskip("ehbackend.us_data")


def _stub_run(values, target, periods, force=(0.05, 10.0)):
    run = us_data.USRun.__new__(us_data.USRun)
    run.keys, run.dims, run.temperature = [(0,)], len(target), 300.0
    run.rc      = lambda key: numpy.array(values, dtype=float)
    run.target  = lambda key: tuple(target)
    run.force   = lambda key: tuple(force)
    run.periods = lambda key: tuple(periods)
    return run


def test_stats_unwraps_dihedral_around_target():
    values = [[179.0, 1.0], [-179.0, 1.2], [179.0, 0.8], [-179.0, 1.0]]
    stats = _stub_run(values, (180.0, 1.0), (360.0, 0.0)).stats()[(0,)]
    assert stats["mean"] == pytest.approx([180.0, 1.0])
    assert stats["std"][0] == pytest.approx(1.0)
    assert stats["drift"][0] == pytest.approx(0.0)
    assert stats["deviation"] == pytest.approx(0.0, abs=1e-12)


def test_stats_unchanged_for_windows_away_from_the_wrap():
    values = [[-60.0, 2.0], [-58.0, 2.1], [-62.0, 1.9]]
    stats = _stub_run(values, (-60.0, 2.0), (360.0, 0.0)).stats()[(0,)]
    assert stats["mean"] == pytest.approx(numpy.mean(values, axis=0))
