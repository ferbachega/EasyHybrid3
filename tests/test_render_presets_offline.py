"""Offline tests of the export render styles (vismol.gui.vismol_gtkwidget.RenderStylePreset):
ambient occlusion darkens a pocket next to a nearer surface, leaves the background alone, and
is a no-op when switched off. Synthetic image + depth map; no OpenGL, no display needed beyond
the GTK import the module does (skipped when that is not available)."""
import os
import sys

import numpy as np
import pytest
from PIL import Image

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "graphics_engine", "src"))

try:
    from vismol.gui.vismol_gtkwidget import RenderStylePreset
except Exception as error:  # no GTK / display in this environment
    pytest.skip("vismol GTK widget not importable: {}".format(error), allow_module_level=True)


def scene(h=120, w=160):
    """Background (inf) with a near slab (distance 10 A) covering the left half and a far
    floor (distance 20 A) on the right: a step, so the floor next to the slab is in a pocket."""
    distance = np.full((h, w), np.inf, dtype=np.float32)
    distance[:, : w // 2] = 10.0
    distance[:, w // 2:] = 20.0
    distance[: h // 4, :] = np.inf       # background band at the top
    rgb = np.full((h, w, 3), 200, dtype=np.uint8)
    img = Image.fromarray(rgb, mode="RGB")
    depth = {"distance": distance, "pixel_size": 0.05,
             "normals": np.full((h, w, 3), 128, dtype=np.uint8),
             "background": (0.5, 0.5, 0.5), "scale_factor": 1}
    return img, depth


def test_ao_darkens_the_pocket_only():
    img, depth = scene()
    out = np.asarray(RenderStylePreset("t", "none", {"ao": True, "ao_strength": 1.0})
                     .apply(img, depth), dtype=float)
    base = np.asarray(img, dtype=float)
    assert out.shape == base.shape
    # darkest change lies on the floor next to the slab edge, not far from it
    change = base.mean(axis=2) - out.mean(axis=2)
    h, w = change.shape
    assert change.max() > 5.0
    edge_cols = slice(w // 2, w // 2 + 20)
    assert change[h // 2:, edge_cols].mean() > change[h // 2:, w - 20:].mean()
    # the background band keeps its colour
    assert np.allclose(out[: h // 4], base[: h // 4], atol=1.0)


def test_no_effects_leaves_image_unchanged():
    img, depth = scene()
    out = np.asarray(RenderStylePreset("t", "none", {}).apply(img, depth), dtype=float)
    assert np.allclose(out, np.asarray(img, dtype=float))


def test_needs_depth_only_for_depth_effects():
    assert not RenderStylePreset("t", "none", {}).needs_depth
    assert RenderStylePreset("t", "none", {"ao": True}).needs_depth
    assert RenderStylePreset("t", "contour", {}).needs_depth


def test_preset_roundtrip(tmp_path):
    preset = RenderStylePreset("my style", "pencil", {"ao": True})
    path = preset.save(presets_dir=str(tmp_path))
    loaded = RenderStylePreset.load(path)
    assert loaded.filter_mode == "pencil" and loaded.filter_params["ao"] is True
