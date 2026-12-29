import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from util.pmf_crop import (read_pmf_2d, axis_labels, cells_in_range, crop_cells,
                           normalization, finite_extent)

RC2_VALUES = [0.5, 1.0, 1.5, 2.0, 2.5]     # x axis (a)
RC1_VALUES = [1.0, 1.5, 2.0, 2.5]          # y axis (b)


def write_pmf(path, energy=None):
    """WHAM 2D file: RC1 varies fastest, RC2 slowest (the layout the reader expects)."""
    energy = energy or (lambda r1, r2: (r1 - 2) ** 2 + (r2 - 1) ** 2)
    with open(path, 'w') as f:
        for r2 in RC2_VALUES:
            for r1 in RC1_VALUES:
                f.write('{:f} {:f} {:f}\n'.format(r1, r2, energy(r1, r2)))
    return str(path)


def test_read_keeps_cell_convention(tmp_path):
    Z, RC1, RC2 = read_pmf_2d(write_pmf(tmp_path / 'pmf.log'))
    assert len(Z) == 5 and len(Z[0]) == 4
    xs, ys = axis_labels(RC1, RC2)
    assert list(xs) == RC2_VALUES and list(ys) == RC1_VALUES
    for a in range(5):
        for b in range(4):
            assert Z[a][b] == pytest.approx((RC1[a][b] - 2) ** 2 + (RC2[a][b] - 1) ** 2)


def test_cells_in_range_inclusive_and_empty():
    assert cells_in_range(RC2_VALUES, 1.0, 2.0) == (1, 3)
    assert cells_in_range(RC2_VALUES, 2.0, 1.0) == (1, 3)           # reversed limits accepted
    with pytest.raises(ValueError):
        cells_in_range(RC2_VALUES, 3.0, 4.0)


def test_crop_keeps_labels_and_values(tmp_path):
    Z, RC1, RC2 = read_pmf_2d(write_pmf(tmp_path / 'pmf.log'))
    z, r1, r2 = crop_cells(Z, RC1, RC2, 1, 3, 0, 1)
    assert z.shape == (3, 2)
    xs, ys = axis_labels(r1, r2)
    assert list(xs) == [1.0, 1.5, 2.0] and list(ys) == [1.0, 1.5]
    assert z[0][0] == pytest.approx(Z[1][0]) and z[2][1] == pytest.approx(Z[3][1])


def test_crop_outside_is_an_error(tmp_path):
    Z, RC1, RC2 = read_pmf_2d(write_pmf(tmp_path / 'pmf.log'))
    with pytest.raises(ValueError):
        crop_cells(Z, RC1, RC2, 9, 12, 0, 1)


def test_normalization_default_is_the_old_behaviour():
    Z = np.array([[5.0, 7.0], [9.0, 13.0]])
    scale = normalization(Z)
    assert scale['data_min'] == 0.0 and scale['data_max'] == pytest.approx(8.0)
    assert scale['norm'][0][0] == 0.0 and scale['norm'][1][1] == pytest.approx(1.0)


def test_inf_does_not_pull_the_lower_limit_to_zero():
    # the old code replaced inf by 0 and took that 0 as the minimum: the labels started at 0
    Z = np.array([[np.inf, 20.0], [30.0, 50.0]])
    scale = normalization(Z)
    assert scale['data_min'] == 0.0 and scale['data_max'] == pytest.approx(30.0)
    assert math.isinf(scale['norm'][0][0])


def test_cropped_region_keeps_the_zero_of_the_full_map():
    Z = np.array([[10.0, 12.0], [11.0, 30.0]])
    full_zero = finite_extent(Z)[0]                       # 10
    scale = normalization(Z[1:, :], zero_ref=full_zero)   # region without the global minimum
    assert scale['data_min'] == pytest.approx(1.0)        # 11 - 10, not 0
    assert scale['data_max'] == pytest.approx(20.0)


def test_manual_limits_and_saturation():
    Z = np.array([[0.0, 50.0, 100.0]])
    scale = normalization(Z, zero_ref=0.0, value_min=20.0, value_max=80.0)
    assert scale['data_min'] == 20.0 and scale['data_max'] == 80.0
    assert list(scale['norm'][0]) == pytest.approx([0.0, 0.5, 1.0])   # below/above saturate


def test_map_without_energy():
    scale = normalization(np.full((2, 2), np.inf))
    assert math.isinf(scale['norm'][0][0])
    assert finite_extent(np.full((2, 2), np.inf)) == (0.0, 1.0)


def test_image_plot_uses_the_limits(tmp_path):
    gi = pytest.importorskip('gi')
    gi.require_version('Gtk', '3.0')
    try:
        from util.easyplot import ImagePlot
    except Exception as error:                          # no display / GTK here
        pytest.skip('ImagePlot unavailable: {}'.format(error))
    Z, RC1, RC2 = read_pmf_2d(write_pmf(tmp_path / 'pmf.log'))
    plot = ImagePlot()
    plot.set_display(Z, RC1, RC2, zero_ref=min(min(r) for r in Z), value_min=2.0, value_max=10.0)
    assert plot.data_min == pytest.approx(2.0 - min(min(r) for r in Z))
    z, r1, r2 = crop_cells(Z, RC1, RC2, 0, 1, 0, 1)
    plot.set_display(z, r1, r2, zero_ref=min(min(r) for r in Z))
    assert len(plot.data) == 2 and len(plot.data[0]) == 2 and plot.data_min >= 0
