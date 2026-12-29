"""Tests for vismol.utils.render_export (the one export path of the Export window, the API and
the menus): still images, movies with the frame restored, and the style list."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "graphics_engine", "src"))

from vismol.utils import render_export as rx  # noqa: E402


def fake_capture(scale, needs_depth):
    rgba = np.full((4 * scale, 6 * scale, 4), 120, dtype=np.uint8)
    return (rgba, {"distance": None}) if needs_depth else rgba


def plain_render(needs_depth=False):
    return SimpleNamespace(needs_depth=needs_depth, filter_mode="none",
                           filter_params={"ao": False},
                           apply=lambda img, depth: img.convert("RGB"))


def test_style_list_matches_the_viewer():
    try:
        from vismol.gui.vismol_gtkwidget import FILTER_MODES
    except Exception as error:
        pytest.skip("GTK widget not importable: {}".format(error))
    assert tuple(rx.STYLES) == tuple(FILTER_MODES)


def test_still_image_scales_and_saves(tmp_path):
    out = rx.save_still(fake_capture, plain_render(), str(tmp_path / "a.png"), scale=2)
    assert out["size"] == [12, 8]
    assert os.path.isfile(out["path"])


def test_still_fails_cleanly_without_a_capture(tmp_path):
    with pytest.raises(rx.ExportError):
        rx.save_still(lambda s, d: None, plain_render(), str(tmp_path / "a.png"))


def test_movie_writes_frames_and_restores_the_current_frame(tmp_path):
    shown = []
    out = rx.save_movie(fake_capture, plain_render(), total=5, path=str(tmp_path / "m.gif"),
                        set_frame=shown.append, current_frame=3, first=0, last=4, stride=2, fps=4)
    assert shown[:3] == [0, 2, 4]
    assert shown[-1] == 3                       # restored
    assert out["frames"] == 3 and out["fps"] == 4
    assert os.path.isfile(out["path"])


def test_movie_restores_the_frame_even_when_capture_fails(tmp_path):
    shown = []
    with pytest.raises(Exception):
        rx.save_movie(lambda s, d: None, plain_render(), total=3, path=str(tmp_path / "m.gif"),
                      set_frame=shown.append, current_frame=1)
    assert shown[-1] == 1
