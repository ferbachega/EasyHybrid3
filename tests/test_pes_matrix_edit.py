import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from util.pes_matrix_edit import PESGrid, AXIS_COLUMN, AXIS_ROW, parse_line_list


def make_grid(nx=4, ny=3, natoms=2):
    """Frame of cell [a][b] has every coordinate = 10*a + b; Z = a + 0.1*b."""
    frames, idx = [], {}
    Z, RC1, RC2 = np.zeros((nx, ny)), np.zeros((nx, ny)), np.zeros((nx, ny))
    for b in range(ny):
        for a in range(nx):
            idx[(b, a)] = len(frames)
            frames.append(np.full((natoms, 3), 10.0 * a + b, dtype=np.float32))
            Z[a, b] = a + 0.1 * b
            RC1[a, b] = 1.0 + 0.5 * b
            RC2[a, b] = 2.0 + 0.25 * a
    data = {'Z': Z.tolist(), 'RC1': RC1.tolist(), 'RC2': RC2.tolist()}
    return PESGrid.from_vobject(np.array(frames), idx, data)


def value_of(grid, a, b):
    return float(grid.pool[grid.index[a, b]][0, 0])


def test_delete_column_and_row():
    grid = make_grid()
    out = grid.delete_lines(AXIS_COLUMN, [1])
    assert out.shape == (3, 3)
    assert value_of(out, 1, 2) == 22.0          # old column 2 moved to 1
    assert out.Z[1, 2] == pytest.approx(2.2)
    # a row axis keeps at least two lines: deleting 2 of 3 must fail
    with pytest.raises(ValueError):
        grid.delete_lines(AXIS_ROW, [0, 2])
    out = grid.delete_lines(AXIS_ROW, [0])
    assert out.shape == (4, 2)
    assert value_of(out, 3, 0) == 31.0


def test_delete_validation():
    grid = make_grid()
    with pytest.raises(ValueError):
        grid.delete_lines(AXIS_COLUMN, [])
    with pytest.raises(ValueError):
        grid.delete_lines(AXIS_COLUMN, [9])


def test_interpolate_column_inserts_after_line():
    grid = make_grid()
    out = grid.interpolate_lines(AXIS_COLUMN, 1, 1)
    assert out.shape == (5, 3)
    assert value_of(out, 1, 0) == 10.0
    assert value_of(out, 2, 0) == pytest.approx(15.0)    # midway between 10 and 20
    assert value_of(out, 3, 0) == 20.0                   # old line 2 shifted by one
    assert out.RC2[2, 0] == pytest.approx(2.375)
    assert out.RC1[2, 1] == pytest.approx(1.5)
    assert math.isinf(out.Z[2, 0])                       # no energy by default


def test_interpolate_several_frames_and_energy():
    out = make_grid().interpolate_lines(AXIS_ROW, 0, 3, interpolate_energy=True)
    assert out.shape == (4, 6)
    assert [value_of(out, 0, b) for b in range(6)] == pytest.approx([0, 0.25, 0.5, 0.75, 1, 2])
    assert out.Z[2, 2] == pytest.approx(2.0 + 0.05)


def test_interpolate_incomplete_matrix():
    grid = make_grid()
    grid.index[1, 1] = -1
    out = grid.interpolate_lines(AXIS_COLUMN, 0, 1)
    assert out.index[1, 1] == -1                      # neighbour missing: no new frame
    assert out.index[1, 0] >= 0 and out.index[1, 2] >= 0
    frames, idx_xy, idx_f, Z, RC1, RC2 = out.to_vobject_data()
    assert len(frames) == len(idx_xy) == len(idx_f) == (out.index >= 0).sum()
    assert (1, 1) not in idx_xy


def test_to_vobject_data_consistent():
    out = make_grid().interpolate_lines(AXIS_COLUMN, 2, 2)
    frames, idx_xy, idx_f, Z, RC1, RC2 = out.to_vobject_data()
    assert frames.shape[0] == 6 * 3
    for (b, a), n in idx_xy.items():
        assert idx_f[n] == (b, a)
        assert np.allclose(frames[n], out.pool[out.index[a, b]])
    assert np.array(Z).shape == (6, 3)


def test_interpolate_bounds():
    grid = make_grid()
    with pytest.raises(ValueError):
        grid.interpolate_lines(AXIS_COLUMN, 3, 1)
    with pytest.raises(ValueError):
        grid.interpolate_lines(AXIS_COLUMN, 0, 0)


def test_parse_line_list():
    assert parse_line_list('3, 0-2;7', 10) == [0, 1, 2, 3, 7]
    with pytest.raises(ValueError):
        parse_line_list('12', 10)
