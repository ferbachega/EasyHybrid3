""" The Export window (vismol.gui.export_window) with a stand-in for the 3D view.

    Needs a display to create GTK widgets: skipped without one. """
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src", "graphics_engine", "src"))

gi = pytest.importorskip("gi")
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk                                   # noqa: E402

if not Gtk.init_check([])[0]:
    pytest.skip("no display", allow_module_level=True)
ew = pytest.importorskip("vismol.gui.export_window")
from vismol.gui.vismol_gtkwidget import FILTER_DEFAULTS, RenderStylePreset   # noqa: E402


class Session:
    def __init__(self, frames):
        self.frame = 0
        self.vm_objects_dic = {i: SimpleNamespace(name="obj{}".format(i), frames=[0] * n, active=True)
                               for i, n in enumerate(frames)}

    def set_frame(self, frame):
        self.frame = frame


class View:
    """ What the window uses of VismolGTKWidget: a ball that moves with the frame. """
    def __init__(self, frames=(1, 6)):
        self.vm_session = Session(frames)
        self.captures = 0

    def get_toplevel(self):
        return None

    def queue_draw(self):
        pass

    def capture_screenshot(self, scale_factor=1, return_depth=False):
        self.captures += 1
        w, h = 120 * scale_factor, 80 * scale_factor
        y, x = np.mgrid[0:h, 0:w]
        ball = (x - (40 + 5 * self.vm_session.frame) * scale_factor) ** 2 + (y - h / 2) ** 2 < (20 * scale_factor) ** 2
        image = np.full((h, w, 4), 255, np.uint8)
        image[ball, :3] = (200, 40, 40)
        if not return_depth:
            return image
        normals = np.full((h, w, 3), 128, np.uint8)
        normals[..., 2] = 255
        return image, {"distance": np.where(ball, 20.0, np.inf).astype(np.float32), "normals": normals,
                       "pixel_size": 0.002 / scale_factor, "background": [1.0, 1.0, 1.0],
                       "scale_factor": scale_factor}


class Figure:
    """ Stand-in for the host's StructureFigureSource. """
    def __init__(self, folder):
        self.folder, self.options = str(folder), None

    def selection_atoms(self):
        return [1, 2, 3]

    def render(self, options, dpi):
        from PIL import Image
        if options["region"] == "selection" and not options["atoms"]:
            raise ValueError("no atoms")
        self.options = options
        return Image.new("RGB", (int(120 * dpi / 150), int(80 * dpi / 150)), "white")

    def describe_atom(self, i):
        return "X({})".format(i)

    def describe_item(self, atoms):
        return "-".join(map(str, atoms))

    def export_info(self):
        return {"folder": self.folder, "tag": "sys", "frame": 3}

    def state_key(self):
        return None


@pytest.fixture
def make(monkeypatch, tmp_path):
    monkeypatch.setattr(ew, "_memory", {"folder": str(tmp_path), "preset": None, "fps": 10, "format": "gif",
                                        "scale": {"image": 2, "movie": 1, "figure": 2}})
    windows = []

    def build(view=None, source=True, **kwargs):
        view = view or View()
        if source:
            view.flat_figure_source = Figure(tmp_path)
        image, depth = view.capture_screenshot(return_depth=True)
        windows.append(ew.ExportWindow(image, view, depth=depth, **kwargs))
        return windows[-1]
    yield build
    for window in windows:
        window.destroy()


def test_each_mode_shows_only_its_options(make):
    w = make()
    panels = (w.movie_panel, w.look_panel, w.figure_panel)
    assert [p.get_visible() for p in panels] == [False, True, False]
    w.mode_buttons["movie"].set_active(True)
    assert [p.get_visible() for p in panels] == [True, True, False]
    assert not w.transparent_row.get_visible()
    w.mode_buttons["figure"].set_active(True)
    assert [p.get_visible() for p in panels] == [False, False, True]


def test_each_style_shows_only_its_adjustments(make):
    w = make()
    assert not w.adjust_box.get_visible()
    shown = {}
    for style in ("contour", "outline", "cartoon"):
        w.style_buttons[style].set_active(True)
        shown[style] = sum(row.get_visible() for row in w.adjust_rows)
    assert shown == {"contour": 3, "outline": 3, "cartoon": 4}


def test_modes_without_data_are_disabled(make):
    w = make(View(frames=(1,)), source=False)
    assert not w.mode_buttons["movie"].get_sensitive()
    assert not w.mode_buttons["figure"].get_sensitive()


def test_defaults_match_the_filter_defaults(make):
    params = make()._current_preset().filter_params
    assert params == pytest.approx({k: v for k, v in FILTER_DEFAULTS.items() if k != "line_color"}
                                   | {"line_color": params["line_color"]})
    assert params["line_color"] == pytest.approx(FILTER_DEFAULTS["line_color"], abs=0.01)


def test_look_is_remembered_with_transparency_after_a_movie(make):
    w = make()
    w.style_buttons["pencil"].set_active(True)
    w.transparent.set_active(True)
    w.mode_buttons["movie"].set_active(True)
    assert w._shown.mode == "RGB"
    w.destroy()
    again = make()
    assert again.style == "pencil" and again._shown.mode == "RGBA"


def test_bad_preset_is_refused_and_window_keeps_working(make):
    w = make()
    preset = RenderStylePreset()
    preset.filter_mode = "oil painting"
    with pytest.raises(ValueError):
        w._load_look(preset)
    assert not w._loading


def test_image_is_written_at_the_chosen_size(make, tmp_path):
    from PIL import Image
    w = make()
    w.size.set_active_id("3")
    w._write_picture(str(tmp_path / "a.png"))
    assert Image.open(tmp_path / "a.png").size == (360, 240)
    assert w.open_folder.get_visible()


def test_opens_on_the_trajectory_and_writes_it(make, tmp_path):
    view = View()
    w = make(view, movie_object=view.vm_session.vm_objects_dic[1])
    assert w.mode == "movie"
    view.vm_session.frame = 4
    w.first.set_value(1)
    w.write_movie(str(tmp_path / "frames"))
    assert len(os.listdir(tmp_path / "frames")) == 5
    assert view.vm_session.frame == 4
    assert w.sidebar.get_sensitive() and not w._busy


def test_cancel_writes_nothing_and_restores_the_frame(make, tmp_path, monkeypatch):
    view = View()
    w = make(view, movie_object=view.vm_session.vm_objects_dic[1])
    show = view.vm_session.set_frame

    def set_frame(frame):
        show(frame)
        if frame == 2:
            w._on_export(None)             # the button says Cancel now
    monkeypatch.setattr(view.vm_session, "set_frame", set_frame)
    w.write_movie(str(tmp_path / "m.gif"))
    assert not os.path.exists(tmp_path / "m.gif")
    assert view.vm_session.frame == 0 and "Canceled" in w.status.get_text()


def test_unwritable_target_is_reported_before_rendering(make):
    view = View()
    w = make(view, movie_object=view.vm_session.vm_objects_dic[1])
    before = view.captures
    w.write_movie("/proc/none/m.gif")
    assert view.captures == before and "Not saved" in w.status.get_text()


def test_empty_frame_range_blocks_the_export(make):
    view = View()
    w = make(view, movie_object=view.vm_session.vm_objects_dic[1])
    w.last.set_value(1)
    w.first.set_value(3)
    w.redraw()
    assert not w.export_button.get_sensitive()


def test_figure_options_labels_and_measurements(make, tmp_path):
    w = make()
    w.mode_buttons["figure"].set_active(True)
    assert w._source().options["atoms"] == [1, 2, 3]      # starts with the selection
    w.label_entry.set_text("4,6-8")
    w._on_add_labels(None)
    w.monitor_entry.set_text("4-14")
    w._on_add_monitor(None)
    w.monitor_entry.set_text("14-4")                      # same distance
    w._on_add_monitor(None)
    options = w._flat_options()
    assert options["label_atoms"] == [4, 6, 7, 8] and options["monitored"] == [[4, 14]]
    assert options["monitor_color"] == "#ffc400"
    w._on_quick_save(None)
    assert (tmp_path / "sys_frame3.png").exists()


def test_figure_without_atoms_explains_what_to_do(make, monkeypatch):
    monkeypatch.setattr(Figure, "selection_atoms", lambda self: [])
    w = make()
    w.mode_buttons["figure"].set_active(True)
    # no selection: falls back to the QC region, which this stand-in can draw
    assert w.region_qc.get_active()
    w.region_selection.set_active(True)
    w.redraw()
    assert "Use Current Selection" in w.message.get_text()
    assert not w.export_button.get_sensitive()


def test_playback_walks_the_chosen_frames(make):
    view = View()
    w = make(view, movie_object=view.vm_session.vm_objects_dic[1])
    w.first.set_value(2)
    w.last.set_value(3)
    w._play_frames, w._play_at = w._movie_frames(), 0
    seen = []
    for _ in range(3):
        w._play_tick()
        ew.GLib.source_remove(w._play_timer)
        w._play_timer = None
        seen.append(view.vm_session.frame)
    assert seen == [2, 3, 2]


def test_figure_preview_is_drawn_with_the_pixels_it_has_on_screen(make):
    w = make()
    w.mode_buttons["figure"].set_active(True)
    for size in ((700, 500), (1500, 900)):
        area = ew.Gdk.Rectangle()
        area.width, area.height = size
        w.canvas.size_allocate(area)
        w.redraw()
        space = (size[0] - 2 * ew.PREVIEW_MARGIN, size[1] - 2 * ew.PREVIEW_MARGIN)
        fill = max(w._shown.width / space[0], w._shown.height / space[1]) / w.canvas.get_scale_factor()
        assert fill == pytest.approx(1.0, abs=0.01)
