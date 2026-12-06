"""Edit PES Matrix: delete lines/columns of a 2D scan or interpolate new ones.

Opened from the PES Analysis window. The cells that will be deleted (or the two lines that are
interpolated) are previewed in purple on the 2D plot, like in Export Incomplete Matrix. The
result is always a NEW object (frames + energy matrix); the original is not changed.
"""
import gi
gi.require_version('Gtk', '3.0')
from gi.repository import Gtk

from util.debug import dprint
from util.pes_matrix_edit import (PESGrid, AXIS_COLUMN, AXIS_ROW, parse_line_list,
                                  create_edited_object)


class PESMatrixEditWindow:

    def __init__(self, pes_window):
        self.pes = pes_window
        self.main = pes_window.main
        self.window = None

    # ------------------------------------------------------------------ window
    def open(self):
        if self.window is not None:
            self.window.present()
            self.refresh()
            return
        if self._grid() is None:
            return

        self.window = Gtk.Window(title='Edit PES Matrix')
        self.window.set_transient_for(self.pes.window)
        self.window.set_keep_above(True)
        self.window.set_border_width(8)
        self.window.set_default_size(380, -1)
        self.window.connect('delete-event', self._on_delete_event)

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        self.window.add(box)

        self.label_info = Gtk.Label(xalign=0)
        box.pack_start(self.label_info, False, False, 0)

        # . what to do
        frame = Gtk.Frame(label='Operation')
        grid = Gtk.Grid(row_spacing=6, column_spacing=8, border_width=8)
        frame.add(grid)
        self.radio_delete = Gtk.RadioButton.new_with_label(None, 'Delete lines')
        self.radio_interp = Gtk.RadioButton.new_with_label_from_widget(self.radio_delete, 'Interpolate new lines')
        self.radio_column = Gtk.RadioButton.new_with_label(None, 'Columns (fixed x: RC2 axis, horizontal)')
        self.radio_row = Gtk.RadioButton.new_with_label_from_widget(self.radio_column, 'Rows (fixed y: RC1 axis, vertical)')
        grid.attach(self.radio_delete, 0, 0, 2, 1)
        grid.attach(self.radio_interp, 0, 1, 2, 1)
        grid.attach(Gtk.Separator(), 0, 2, 2, 1)
        grid.attach(self.radio_column, 0, 3, 2, 1)
        grid.attach(self.radio_row, 0, 4, 2, 1)
        box.pack_start(frame, False, False, 0)

        # . delete
        self.frame_delete = Gtk.Frame(label='Lines to delete')
        grid = Gtk.Grid(row_spacing=6, column_spacing=8, border_width=8)
        self.frame_delete.add(grid)
        grid.attach(Gtk.Label(label='Indices:', xalign=1), 0, 0, 1, 1)
        self.entry_lines = Gtk.Entry(hexpand=True, placeholder_text='e.g. 3, 5-7')
        self.entry_lines.set_tooltip_text('0-based line indices, separated by commas; ranges with a hyphen.')
        grid.attach(self.entry_lines, 1, 0, 1, 1)
        box.pack_start(self.frame_delete, False, False, 0)

        # . interpolate
        self.frame_interp = Gtk.Frame(label='Interpolation')
        grid = Gtk.Grid(row_spacing=6, column_spacing=8, border_width=8)
        self.frame_interp.add(grid)
        self.spin_line = Gtk.SpinButton.new_with_range(0, 1, 1)
        self.spin_count = Gtk.SpinButton.new_with_range(1, 100, 1)
        self.spin_count.set_value(1)
        self.check_energy = Gtk.CheckButton(label='Also interpolate the energies (estimate)')
        self.label_warning = Gtk.Label(xalign=0, wrap=True)
        self.label_warning.set_markup(
            '<span foreground="#b00020"><b>Warning:</b> interpolated energies are NOT calculated values. '
            'They only smooth the surface; recalculate the new frames before using them quantitatively. '
            'Without this option the new cells have no energy (drawn in white).</span>')
        self.label_between = Gtk.Label(xalign=0)
        grid.attach(Gtk.Label(label='Insert after line:', xalign=1), 0, 0, 1, 1)
        grid.attach(self.spin_line, 1, 0, 1, 1)
        grid.attach(self.label_between, 0, 1, 2, 1)
        grid.attach(Gtk.Label(label='Frames to insert:', xalign=1), 0, 2, 1, 1)
        grid.attach(self.spin_count, 1, 2, 1, 1)
        grid.attach(self.check_energy, 0, 3, 2, 1)
        grid.attach(self.label_warning, 0, 4, 2, 1)
        box.pack_start(self.frame_interp, False, False, 0)

        # . result
        row = Gtk.Box(spacing=8)
        row.pack_start(Gtk.Label(label='New object name:'), False, False, 0)
        self.entry_name = Gtk.Entry(hexpand=True)
        row.pack_start(self.entry_name, True, True, 0)
        box.pack_start(row, False, False, 0)

        self.label_result = Gtk.Label(xalign=0)
        box.pack_start(self.label_result, False, False, 0)

        buttons = Gtk.Box(spacing=8, halign=Gtk.Align.END)
        button_close = Gtk.Button(label='Close')
        self.button_apply = Gtk.Button(label='Create new object')
        button_close.connect('clicked', lambda w: self.close())
        self.button_apply.connect('clicked', self._on_apply)
        buttons.pack_start(button_close, False, False, 0)
        buttons.pack_start(self.button_apply, False, False, 0)
        box.pack_start(buttons, False, False, 0)

        for widget in (self.radio_delete, self.radio_column):
            widget.connect('toggled', self._on_changed)
        self.entry_lines.connect('changed', self._on_changed)
        # . a SpinButton is an Entry: 'changed' fires on every edit of its text (typing, paste,
        #   arrows), while 'value-changed' only fires when the typed value is committed
        for spin in (self.spin_line, self.spin_count):
            spin.connect('changed', self._on_changed)
            spin.connect('value-changed', self._on_changed)
        self.check_energy.connect('toggled', self._on_changed)

        self.window.show_all()
        self.refresh()

    def close(self):
        if self.window is None:
            return
        window, self.window = self.window, None
        window.destroy()
        self.pes.plot.extra_points = []
        self.pes.plot.queue_draw()

    def _on_delete_event(self, widget, event):
        self.close()
        return True

    # ------------------------------------------------------------------ state
    def _grid(self, silent=False):
        """PESGrid of the object shown in the PES window (None if it is not a 2D scan)."""
        vobject = getattr(self.pes, 'vobject', None)
        data = getattr(self.pes, 'data', None)
        if (vobject is None or not data or data.get('type') != 'plot2D'
                or not getattr(vobject, 'idx_2D_xy', False)):
            if not silent:
                self.main.simple_dialog.info(
                    msg='Select a 2D scan (an object with a 2D energy matrix) in the PES Analysis window first.')
            return None
        return PESGrid.from_vobject(vobject.frames, vobject.idx_2D_xy, data)

    def _axis(self):
        return AXIS_COLUMN if self.radio_column.get_active() else AXIS_ROW

    def _axis_name(self, axis, plural=True):
        return ('column' if axis == AXIS_COLUMN else 'row') + ('s' if plural else '')

    def _line_value_text(self, grid, axis, line):
        rc = 'RC2' if axis == AXIS_COLUMN else 'RC1'
        return '{} = {:.3f}'.format(rc, grid.line_value(axis, line))

    def refresh(self):
        """Re-reads the object of the PES window and redraws the preview."""
        if self.window is None:
            return
        grid = self._grid(silent=True)
        if grid is None:
            self.label_info.set_text('The object shown in the PES window is not a 2D scan.')
            self.button_apply.set_sensitive(False)
            self.pes.plot.extra_points = []
            self.pes.plot.queue_draw()
            return
        self._grid_now = grid
        # . the name follows the object of the PES window unless the user typed another one
        current = self.entry_name.get_text()
        if not current or current == getattr(self, '_auto_name', None):
            self._auto_name = self._default_name()
            self.entry_name.set_text(self._auto_name)
        self._on_changed()

    @staticmethod
    def _spin_int(spin):
        """Integer shown in the spin button right now (even if not committed yet), clamped."""
        low, high = spin.get_range()
        try:
            value = int(float(spin.get_text().strip()))
        except ValueError:
            value = int(spin.get_value())
        return int(min(max(value, low), high))

    def _default_name(self):
        import re
        return re.sub(r'(_edited)+$', '', self.pes.vobject.name) + '_edited'

    def _on_changed(self, widget=None):
        if self.window is None or getattr(self, '_updating', False):
            return
        grid = getattr(self, '_grid_now', None)
        if grid is None:
            return
        axis = self._axis()
        size = grid.size(axis)
        deleting = self.radio_delete.get_active()
        self.frame_delete.set_visible(deleting)
        self.frame_interp.set_visible(not deleting)
        self.label_warning.set_visible(self.check_energy.get_active())
        self.window.resize(self.window.get_size()[0], 1)

        # . the interpolation spin follows the axis size
        self._updating = True
        try:
            self.spin_line.set_range(0, max(0, size - 2))
        finally:
            self._updating = False
        line = self._spin_int(self.spin_line)
        nx, ny = grid.shape
        self.label_info.set_text('Matrix: {} columns (x) × {} rows (y), {} frames.'.format(
            nx, ny, int((grid.index >= 0).sum())))

        lines, error, result = [], '', ''
        try:
            if deleting:
                lines = parse_line_list(self.entry_lines.get_text(), size) if self.entry_lines.get_text().strip() else []
                if lines:
                    out = grid.delete_lines(axis, lines)
                    result = 'Result: {} columns × {} rows.'.format(*out.shape)
            else:
                lines = [line, line + 1] if size >= 2 else []
                self.label_between.set_text('Between {} {} ({}) and {} ({}).'.format(
                    self._axis_name(axis, False), line, self._line_value_text(grid, axis, line),
                    line + 1, self._line_value_text(grid, axis, line + 1)) if size >= 2 else '')
                out = grid.interpolate_lines(axis, line, self._spin_int(self.spin_count), False)
                result = 'Result: {} columns × {} rows; {} new frames.'.format(
                    out.shape[0], out.shape[1], int((out.index >= 0).sum() - (grid.index >= 0).sum()))
        except ValueError as exc:
            error = str(exc)

        self.label_result.set_text(error or result)
        self.button_apply.set_sensitive(not error and bool(lines or not deleting))
        self.pes.plot.extra_points = grid.cells_of_lines(axis, lines) if not error else []
        self.pes.plot.queue_draw()

    # ------------------------------------------------------------------ apply
    def _on_apply(self, widget):
        try:
            self.apply()
        except Exception as exc:
            import traceback
            traceback.print_exc()
            self.main.simple_dialog.error('Could not edit the matrix: {}'.format(exc))

    def apply(self):
        grid = self._grid()
        if grid is None:
            return
        axis = self._axis()
        name = self.entry_name.get_text().strip() or self._default_name()
        if self.radio_delete.get_active():
            lines = parse_line_list(self.entry_lines.get_text(), grid.size(axis))
            out = grid.delete_lines(axis, lines)
            description = 'deleted {} {}'.format(self._axis_name(axis), lines)
        else:
            interpolate_energy = self.check_energy.get_active()
            if interpolate_energy and not self.main.simple_dialog.question(
                    'The energies of the new frames will be linear ESTIMATES between the neighbouring '
                    'lines, not calculated values.\nUse them only to draw/inspect the surface and '
                    'recalculate the new frames before any quantitative use.\n\nContinue?'):
                return
            line, count = self._spin_int(self.spin_line), self._spin_int(self.spin_count)
            out = grid.interpolate_lines(axis, line, count, interpolate_energy)
            description = 'interpolated {} {} frame(s) after {} {}{}'.format(
                count, self._axis_name(axis, False), self._axis_name(axis, False), line,
                ', energies interpolated (estimate)' if interpolate_energy else ', no energy')
        new = create_edited_object(self.main, self.pes.vobject, self.pes.data, out, name, description)
        dprint('[PES] matrix edited: {} -> {}'.format(description, new.name))
        self.pes.plot.extra_points = []
        self.pes.refresh_vobject_liststore()
        self.pes._select_vobject(new)
        self.entry_name.set_text('')
        self.entry_lines.set_text('')
        self.refresh()
