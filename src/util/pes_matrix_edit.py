"""Editing of 2D PES scan matrices: delete lines and interpolate new ones.

Pure numpy, no GUI, so it can be tested and used by the automation API.

Conventions (the same as the PES Analysis window):

* ``Z[a][b]``, ``RC1[a][b]``, ``RC2[a][b]``: ``a`` is the index along the HORIZONTAL axis
  of the 2D plot (RC2) and ``b`` along the VERTICAL axis (RC1).
* ``idx_2D_xy[(b, a)]`` is the frame of the cell ``[a][b]`` in the vobject.
* A cell without a frame (incomplete matrix) has ``index[a][b] == -1``.
* A cell without energy is ``inf`` (the ImagePlot draws it as a white square).

``axis`` is 0 for a *column* (all cells with the same ``a``: a vertical stripe in the plot) and
1 for a *row* (all cells with the same ``b``: a horizontal stripe).
"""

import math

import numpy as np

AXIS_COLUMN = 0
AXIS_ROW = 1
NO_ENERGY = float('inf')


def parse_line_list(text, size):
    """'0, 3-5, 9' -> [0, 3, 4, 5, 9] (sorted, unique, validated against ``size``)."""
    lines = set()
    for token in text.replace(';', ',').split(','):
        token = token.strip()
        if not token:
            continue
        if '-' in token:
            first, last = token.split('-', 1)
            first, last = int(first), int(last)
            if first > last:
                first, last = last, first
            lines.update(range(first, last + 1))
        else:
            lines.add(int(token))
    lines = sorted(lines)
    for line in lines:
        if line < 0 or line >= size:
            raise ValueError('Line {} is out of range (0-{}).'.format(line, size - 1))
    return lines


class PESGrid:
    """A 2D scan matrix with its frames.

    ``pool`` is an (N, natoms, 3) array of coordinates; ``index`` points into it.
    """

    def __init__(self, pool, index, Z, RC1, RC2):
        self.pool = np.asarray(pool, dtype=np.float32)
        self.index = np.asarray(index, dtype=int)
        self.Z = np.asarray(Z, dtype=float)
        self.RC1 = np.asarray(RC1, dtype=float)
        self.RC2 = np.asarray(RC2, dtype=float)
        shape = self.index.shape
        if self.Z.shape != shape or self.RC1.shape != shape or self.RC2.shape != shape:
            raise ValueError('Z, RC1, RC2 and the frame index must have the same shape.')

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_vobject(cls, frames, idx_2D_xy, data):
        Z = np.array(data['Z'], dtype=float)
        nx, ny = Z.shape
        index = -np.ones((nx, ny), dtype=int)
        for (b, a), frame in idx_2D_xy.items():
            if 0 <= a < nx and 0 <= b < ny:
                index[a, b] = frame
        return cls(frames, index, Z, data['RC1'], data['RC2'])

    @property
    def shape(self):
        return self.index.shape

    def size(self, axis):
        return self.index.shape[axis]

    # ------------------------------------------------------------------ helpers
    def _transposed(self):
        return PESGrid(self.pool, self.index.T, self.Z.T, self.RC1.T, self.RC2.T)

    def _with_axis(self, axis, function):
        """Runs ``function`` (written for columns) on the requested axis."""
        if axis == AXIS_COLUMN:
            return function(self)
        return function(self._transposed())._transposed()

    def cells_of_lines(self, axis, lines):
        """[[a, b], ...] of every cell in the lines (what the plot previews)."""
        cells = []
        nx, ny = self.shape
        for line in lines:
            if axis == AXIS_COLUMN:
                cells.extend([line, b] for b in range(ny))
            else:
                cells.extend([a, line] for a in range(nx))
        return cells

    def line_value(self, axis, line):
        """RC value shown on the plot axis for the line (horizontal: RC2, vertical: RC1)."""
        if axis == AXIS_COLUMN:
            return float(self.RC2[line][0])
        return float(self.RC1[0][line])

    # ------------------------------------------------------------------ operations
    def delete_lines(self, axis, lines):
        """New grid without the given lines."""
        lines = sorted(set(int(line) for line in lines))
        if not lines:
            raise ValueError('Select at least one line to delete.')
        size = self.size(axis)
        for line in lines:
            if line < 0 or line >= size:
                raise ValueError('Line {} is out of range (0-{}).'.format(line, size - 1))
        if size - len(lines) < 2:
            raise ValueError('At least two lines must remain in the matrix.')

        def run(grid):
            keep = [a for a in range(grid.shape[0]) if a not in lines]
            return PESGrid(grid.pool, grid.index[keep], grid.Z[keep], grid.RC1[keep], grid.RC2[keep])
        return self._with_axis(axis, run)

    def interpolate_lines(self, axis, line, count=1, interpolate_energy=False):
        """New grid with ``count`` lines inserted between ``line`` and ``line + 1``.

        Coordinates (and RC1/RC2) are interpolated linearly cell by cell; a new cell exists only
        where both neighbours have a frame. The energy is ``inf`` (no energy) unless
        ``interpolate_energy`` is true, which gives a linear ESTIMATE, not a calculated value.
        """
        line, count = int(line), int(count)
        if count < 1:
            raise ValueError('Interpolate at least one frame.')
        size = self.size(axis)
        if line < 0 or line + 1 >= size:
            raise ValueError('Choose a line between 0 and {} (it is interpolated with the next one).'.format(size - 2))

        def run(grid):
            nx, ny = grid.shape
            pool = [grid.pool]
            next_frame = len(grid.pool)
            index = np.full((count, ny), -1, dtype=int)
            Z = np.full((count, ny), NO_ENERGY)
            RC1 = np.zeros((count, ny))
            RC2 = np.zeros((count, ny))
            new_frames = []
            for k in range(count):
                t = (k + 1.0) / (count + 1.0)
                for b in range(ny):
                    i0, i1 = grid.index[line, b], grid.index[line + 1, b]
                    if i0 < 0 or i1 < 0:
                        continue
                    new_frames.append((1.0 - t) * grid.pool[i0] + t * grid.pool[i1])
                    index[k, b] = next_frame
                    next_frame += 1
                    RC1[k, b] = (1.0 - t) * grid.RC1[line, b] + t * grid.RC1[line + 1, b]
                    RC2[k, b] = (1.0 - t) * grid.RC2[line, b] + t * grid.RC2[line + 1, b]
                    if interpolate_energy:
                        e0, e1 = grid.Z[line, b], grid.Z[line + 1, b]
                        if math.isfinite(e0) and math.isfinite(e1):
                            Z[k, b] = (1.0 - t) * e0 + t * e1
            if new_frames:
                pool.append(np.array(new_frames, dtype=np.float32))
            split = line + 1
            return PESGrid(np.concatenate(pool, axis=0),
                           np.concatenate([grid.index[:split], index, grid.index[split:]]),
                           np.concatenate([grid.Z[:split], Z, grid.Z[split:]]),
                           np.concatenate([grid.RC1[:split], RC1, grid.RC1[split:]]),
                           np.concatenate([grid.RC2[:split], RC2, grid.RC2[split:]]))
        return self._with_axis(axis, run)

    # ------------------------------------------------------------------ result
    def to_vobject_data(self):
        """(frames, idx_2D_xy, idx_2D_f, Z, RC1, RC2): ready for a new vobject.

        Frames are stored in row-major order of the matrix, so unused frames of the original
        object do not travel to the new one.
        """
        nx, ny = self.shape
        order, idx_2D_xy, idx_2D_f = [], {}, {}
        for b in range(ny):
            for a in range(nx):
                if self.index[a, b] >= 0:
                    n = len(order)
                    order.append(self.index[a, b])
                    idx_2D_xy[(b, a)] = n
                    idx_2D_f[n] = (b, a)
        frames = self.pool[order] if order else np.empty((0,) + self.pool.shape[1:], dtype=np.float32)
        return frames, idx_2D_xy, idx_2D_f, self.Z.tolist(), self.RC1.tolist(), self.RC2.tolist()


def create_edited_object(main, vobject, data, grid, name, description=''):
    """Creates the new object (frames + 2D energy matrix) for an edited grid.

    The original object and its data are not touched. Returns the new vobject.
    """
    import copy
    p_session = main.p_session
    frames, idx_2D_xy, idx_2D_f, Z, RC1, RC2 = grid.to_vobject_data()
    new = p_session.generate_new_empty_vismol_object(system_id=vobject.e_id, name=name)
    new.frames = frames
    new.idx_2D_xy = idx_2D_xy
    new.idx_2D_f = idx_2D_f
    new_data = {key: copy.deepcopy(value) for key, value in data.items() if key not in ('RC1', 'RC2', 'Z')}
    new_data.update({'name': name, 'type': 'plot2D', 'RC1': RC1, 'RC2': RC2, 'Z': Z,
                     'edited_from': vobject.name, 'edit_description': description})
    p_session.psystem[vobject.e_id].e_logfile_data[new.index] = [new_data]
    main.main_treeview.refresh_number_of_frames()
    main.PES_analysis_window.refresh_vobject_liststore()
    return new
