"""2D free energy (PMF) maps of WHAM: reading, cropping and colour scale limits.

Pure numpy, no GTK, so it is tested in tests/test_pmf_crop.py.

Conventions (the same as ImagePlot and the PES window):

* ``Z[a][b]``: ``a`` is the horizontal index (RC2 steps, drawn on the x axis), ``b`` the vertical
  index (RC1 steps, y axis). ``rc2[a][b]`` and ``rc1[a][b]`` are the values of the cell.
* The axis labels are ``rc2[a][0]`` (x) and ``rc1[0][b]`` (y).
* Cells without energy are ``inf``: drawn white, ignored when the colour limits are computed.
"""

import numpy as np


def read_pmf_2d(path):
    """(Z, RC1, RC2) of a WHAM 2D PMF file (columns: RC1 RC2 energy), as lists of lists."""
    X, Y, Z = [], [], []
    with open(path, 'r') as data:
        for line in data:
            cols = line.split()
            X.append(float(cols[0]))
            Y.append(float(cols[1]))
            Z.append(float(cols[2]))
    sizex = X.count(X[0])
    sizey = Y.count(Y[0])
    RC1, RC2, grid = [], [], []
    for i in range(sizex):
        RC1.append(X[sizey * i:sizey * (i + 1)])
        grid.append(Z[sizey * i:sizey * (i + 1)])
    for j in range(len(RC1)):
        RC2.append(Y[sizey * j:sizey * (j + 1)])
    return grid, RC1, RC2


def axis_labels(rc1, rc2):
    """(x labels, y labels): the RC2 value of each column and the RC1 value of each row."""
    return np.asarray(rc2, dtype=float)[:, 0], np.asarray(rc1, dtype=float)[0, :]


def cells_in_range(labels, low, high, tolerance=1e-9):
    """(first, last) index of the labels inside [low, high] (inclusive). ValueError if none."""
    if low > high:
        low, high = high, low
    labels = np.asarray(labels, dtype=float)
    inside = np.where((labels >= low - tolerance) & (labels <= high + tolerance))[0]
    if inside.size == 0:
        raise ValueError('No point of the map between {:.3f} and {:.3f}.'.format(low, high))
    return int(inside[0]), int(inside[-1])


def crop_cells(Z, RC1, RC2, a0, a1, b0, b1):
    """The sub-map of columns a0..a1 and rows b0..b1 (both inclusive), with its RC grids."""
    Z = np.asarray(Z, dtype=float)
    RC1 = np.asarray(RC1, dtype=float)
    RC2 = np.asarray(RC2, dtype=float)
    nx, ny = Z.shape
    a0, a1 = max(0, min(a0, a1)), min(nx - 1, max(a0, a1))
    b0, b1 = max(0, min(b0, b1)), min(ny - 1, max(b0, b1))
    if a1 < a0 or b1 < b0:
        raise ValueError('The selected region is outside the map.')
    sl = (slice(a0, a1 + 1), slice(b0, b1 + 1))
    return Z[sl], RC1[sl], RC2[sl]


def normalization(Z, zero_ref=None, value_min=None, value_max=None):
    """Colour scale of a map.

    ``value_min``/``value_max``: absolute energies of the ends of the colour scale; None means the
    lowest/highest finite energy of THIS map. ``zero_ref``: the energy that the labels are relative
    to (None: the lowest finite energy of this map). Labels are energy minus zero_ref, so a cropped
    map keeps the zero of the full map.

    Returns a dict: norm (values in [0, 1], inf where there is no energy), data_min and data_max
    (the labels of the ends of the scale), lo, hi, zero.
    """
    arr = np.array(Z, dtype=float)
    finite = np.isfinite(arr)
    if not finite.any():
        zero, lo, hi = 0.0, 0.0, 1.0
    else:
        zero = float(arr[finite].min()) if zero_ref is None else float(zero_ref)
        lo = float(arr[finite].min()) if value_min is None else float(value_min)
        hi = float(arr[finite].max()) if value_max is None else float(value_max)
    if hi <= lo:
        hi = lo + 1e-9
    norm = np.clip((arr - lo) / (hi - lo), 0.0, 1.0)
    norm[~finite] = np.inf
    return {'norm': norm, 'data_min': lo - zero, 'data_max': hi - zero, 'lo': lo, 'hi': hi, 'zero': zero}


def finite_extent(Z):
    """(lowest, highest) finite energy of the map; (0, 1) when there is none."""
    arr = np.array(Z, dtype=float)
    finite = np.isfinite(arr)
    if not finite.any():
        return 0.0, 1.0
    return float(arr[finite].min()), float(arr[finite].max())
