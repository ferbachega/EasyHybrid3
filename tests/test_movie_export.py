"""Tests for util/movie_export.py: frame ranges, the render loop (with fake capture and
frame setter, no OpenGL), and GIF / PNG-sequence output. MP4 is only checked for its error
message when ffmpeg is absent (and run for real when it is installed)."""
import os
import sys
from types import SimpleNamespace

import pytest
from PIL import Image

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "graphics_engine", "src"))

from vismol.utils import movie_export as me  # noqa: E402


def test_frame_indices_default_range_and_stride():
    assert me.frame_indices(10) == list(range(10))
    assert me.frame_indices(10, first=2, last=8, stride=3) == [2, 5, 8]


@pytest.mark.parametrize("args", [(10, 5, 3), (10, 0, 10), (0, 0, None)])
def test_bad_frame_ranges_are_rejected(args):
    with pytest.raises(me.MovieError):
        me.frame_indices(*args)


def test_render_loop_sets_each_frame_and_applies_style():
    shown = []
    captures = []

    def set_frame(i):
        shown.append(i)

    def capture(needs_depth):
        captures.append(needs_depth)
        import numpy as np
        return np.full((3, 4, 4), (10 * len(shown), 0, 0, 255), dtype=np.uint8)   # colour varies per frame

    render = SimpleNamespace(needs_depth=False, apply=lambda img, depth: img.convert("RGB"))
    frames = me.render_frames([0, 2, 4], set_frame, capture, render)
    assert shown == [0, 2, 4]
    assert len(frames) == 3 and frames[0].size == (4, 3)
    assert captures == [False, False, False]


def test_render_loop_passes_depth_when_needed():
    seen = []

    def capture(needs_depth):
        seen.append(needs_depth)
        import numpy as np
        rgba = np.zeros((2, 2, 4), dtype=np.uint8)
        return (rgba, {"distance": None}) if needs_depth else rgba

    render = SimpleNamespace(needs_depth=True, apply=lambda img, depth: img)
    me.render_frames([0], lambda i: None, capture, render)
    assert seen == [True]


def test_progress_can_stop_early():
    import numpy as np
    frames = me.render_frames(
        [0, 1, 2], lambda i: None, lambda d: np.zeros((2, 2, 4), dtype=np.uint8),
        SimpleNamespace(needs_depth=False, apply=lambda img, depth: img),
        progress=lambda done, total: done < 2)
    assert len(frames) == 2


def _frames(n=3):
    return [Image.new("RGB", (20, 16), (i * 60, 0, 0)) for i in range(n)]


def test_gif_is_written_with_all_frames(tmp_path):
    out = me.write_movie(_frames(4), str(tmp_path / "movie.gif"), fps=5)
    with Image.open(out) as gif:
        assert gif.n_frames == 4
        assert gif.info.get("duration") == 200            # 1000 / 5 fps


def test_png_sequence_into_a_folder(tmp_path):
    folder = str(tmp_path / "frames")
    me.write_movie(_frames(3), folder)
    assert sorted(os.listdir(folder)) == ["frame_0001.png", "frame_0002.png", "frame_0003.png"]


def test_unknown_extension_is_rejected(tmp_path):
    with pytest.raises(me.MovieError):
        me.write_movie(_frames(2), str(tmp_path / "movie.avi"))


@pytest.mark.skipif(me.ffmpeg_available(), reason="ffmpeg is installed: the error path is not taken")
def test_mp4_without_ffmpeg_explains_what_to_do(tmp_path):
    with pytest.raises(me.MovieError, match="ffmpeg"):
        me.write_movie(_frames(2), str(tmp_path / "movie.mp4"))


@pytest.mark.skipif(not me.ffmpeg_available(), reason="ffmpeg not installed")
def test_mp4_is_written_when_ffmpeg_exists(tmp_path):
    out = me.write_movie(_frames(4), str(tmp_path / "movie.mp4"), fps=4)
    assert os.path.getsize(out) > 0
