""" Transparent background of exported images: fog and soft edges become partial alpha. """
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src", "graphics_engine", "src"))
Image = pytest.importorskip("PIL.Image")
gtkw = pytest.importorskip("vismol.gui.vismol_gtkwidget")

COLOR = np.array([40.0, 160.0, 80.0])


def scene(back, opacity=(1.0, 0.5, 0.1)):
    """ Three squares of one colour, more and more fogged, over the background `back` (0..1). """
    alpha = np.zeros((40, 120), np.float32)
    for k, a in enumerate(opacity):
        alpha[10:30, 10 + 40 * k:30 + 40 * k] = a
    rgb = COLOR * alpha[..., None] + 255.0 * np.array(back) * (1.0 - alpha[..., None])
    normals = np.full(alpha.shape + (3,), 128, np.uint8)
    normals[..., 2] = 255
    depth = {"distance": np.where(alpha > 0, 20.0, np.inf).astype(np.float32), "normals": normals,
             "pixel_size": 0.002, "background": list(back), "scale_factor": 1, "opacity": alpha}
    return Image.fromarray(rgb.round().astype(np.uint8)), depth


def over(image, back):
    base = Image.new("RGBA", image.size, tuple(int(255 * c) for c in back) + (255,))
    return np.asarray(Image.alpha_composite(base, image).convert("RGB")).astype(int)


@pytest.mark.parametrize("back", [(1.0, 1.0, 1.0), (0.0, 0.0, 0.0), (0.2, 0.4, 0.6)])
def test_fog_becomes_transparency(back):
    image, depth = scene(back)
    out = gtkw.apply_transparent_background(image, depth)
    pixels = np.asarray(out).astype(float)
    assert pixels[0, 0, 3] == 0
    for x, a in ((20, 1.0), (60, 0.5), (100, 0.1)):
        assert pixels[20, x, 3] == pytest.approx(255 * a, abs=1)
        # the colour of the object, without the background: exact to the 8-bit rounding / opacity
        assert np.abs(pixels[20, x, :3] - COLOR).max() <= 1 + 1.0 / a
    # over the original background nothing changes
    assert np.abs(over(out, back) - np.asarray(image).astype(int)).max() <= 1


def test_contour_fades_with_the_fogged_object_and_has_no_pale_rim():
    image, depth = scene((1.0, 1.0, 1.0))
    preset = gtkw.RenderStylePreset(filter_mode="contour", filter_params={"transparent_background": True,
                                                                          "line_width": 3.0})
    pixels = np.asarray(preset.apply(image, depth)).astype(int)
    outside = [pixels[20, x, 3] for x in (9, 49, 89)]          # line just outside each square
    assert outside[0] > 200 and outside[1] <= 128 and outside[2] <= 26
    drawn = (pixels[..., 3] > 8) & (depth["opacity"] == 0)
    assert drawn.any() and pixels[drawn][:, :3].max() < 90


def test_without_opacity_map_solids_stay_opaque():
    image, depth = scene((1.0, 1.0, 1.0))
    del depth["opacity"]
    pixels = np.asarray(gtkw.apply_transparent_background(image, depth))
    assert set(np.unique(pixels[..., 3])) == {0, 255}


def test_max_around_is_a_square_maximum_filter():
    from PIL import ImageFilter
    values = np.random.RandomState(0).randint(0, 255, (37, 52)).astype(np.uint8)
    for radius in (1, 4, 7):
        expected = np.asarray(Image.fromarray(values).filter(ImageFilter.MaxFilter(2 * radius + 1)))
        assert (gtkw._max_around(values, radius) == expected).all()
