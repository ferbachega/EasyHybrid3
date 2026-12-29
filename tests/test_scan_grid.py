""" 2D scan logs may be incomplete (a job stopped mid-scan, or a cell without a frame).
    build_scan_grid() opens them: the size is the bounding box of the cells, a cell without
    data is inf (never 0), and its RC values are estimated from its row/column. """
import numpy as np
import pytest

pytest.importorskip("pCore.BooleanBlock", reason="needs a compiled pDynamo3")
from ehbackend.LogFileWriter import build_scan_grid


def _cell(x, y):
    # RC1 depends on x only and RC2 on y only, like a real 2D scan
    return (x, y, 4.0 + 0.1 * x + 1e-4 * y, -1.0 + 0.2 * y - 1e-4 * x, -500.0 + 10 * x - 3 * y)


def _full(nx=4, ny=3):
    return [_cell(x, y) for x in range(nx) for y in range(ny)]


def test_complete_grid_is_unchanged():
    g = build_scan_grid(_full())
    assert g['incomplete']['missing'] == 0
    assert np.array(g['Z']).shape == (3, 4)
    assert np.isfinite(np.array(g['Z'])).all()


def test_missing_middle_cell_is_inf_not_zero_and_rc_is_estimated():
    cells = [c for c in _full() if (c[0], c[1]) != (1, 1)]
    g = build_scan_grid(cells)
    Z = np.array(g['Z'])
    assert Z[1][1] == np.inf
    assert (Z == 0).sum() == 0
    assert g['incomplete']['missing_cells'] == [[1, 1]]
    assert g['RC1'][1][1] == pytest.approx(4.1, abs=1e-3)
    assert g['RC2'][1][1] == pytest.approx(-0.8, abs=1e-3)


def test_existing_cells_are_never_modified():
    cells = _full()
    g = build_scan_grid([c for c in cells if (c[0], c[1]) != (1, 1)])
    assert g['RC1'][0][0] == cells[0][2]
    assert g['Z'][0][0] == cells[0][4]


def test_scan_stopped_before_its_last_cell_opens():
    # the last written cell is (3, 2): before the fix the size came from it and the file crashed
    g = build_scan_grid([c for c in _full() if (c[0], c[1]) != (3, 2)])
    assert len(g['Z']) == 3 and len(g['Z'][0]) == 4
    assert g['incomplete']['missing_cells'] == [[2, 3]]


def test_whole_missing_column_and_row_are_interpolated():
    g = build_scan_grid([c for c in _full() if c[0] != 2])
    assert g['RC1'][0][2] == pytest.approx(4.2, abs=1e-3)
    g = build_scan_grid([c for c in _full() if c[1] != 1])
    assert g['RC2'][1][0] == pytest.approx(-0.8, abs=1e-3)


def test_no_cells_is_an_error():
    with pytest.raises(ValueError):
        build_scan_grid([])
