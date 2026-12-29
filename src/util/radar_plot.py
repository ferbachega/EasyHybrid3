#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: radar plot of normalised criteria
#
#  Copyright 2022-2026 Fernando Bachega
#  GNU General Public License v3 or later.
#
#  Description:
#      A cairo radar ("spider") plot for criteria normalised by their thresholds:
#      each axis shows value / threshold, the dashed ring at 1 is the limit, and a
#      criterion passes when its vertex is inside the ring. Status is never colour
#      alone: every axis label carries the value, the threshold and a check/cross.
#      Ratios above the outer ring are drawn on the ring and marked with ">".
#
import math

import cairo
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk

_GOOD, _BAD = (0.039, 0.675, 0.137), (0.863, 0.235, 0.239)          # . status good / critical
_ACCENT = (0.145, 0.490, 0.878)


class RadarPlot(Gtk.DrawingArea):
    """ set_axes([{"name", "value", "threshold", "ratio", "passed"}, ...], title="") """

    def __init__(self, outer=2.0):
        super().__init__()
        self.axes, self.title, self.outer = [], "", outer
        self._hits = []
        self.set_size_request(360, 320)
        self.set_has_tooltip(True)
        self.connect("draw", self._on_draw)
        self.connect("query-tooltip", self._on_tooltip)

    def set_axes(self, axes, title=""):
        self.axes, self.title = list(axes or []), title
        self.queue_draw()

    def clear(self):
        self.set_axes([], "")

    # ------------------------------------------------------------------ colours from the theme
    def _inks(self):
        ctx = self.get_style_context()
        fg = ctx.get_color(ctx.get_state())
        text = (fg.red, fg.green, fg.blue)
        dark = (0.299 * fg.red + 0.587 * fg.green + 0.114 * fg.blue) > 0.5     # . light text = dark theme
        secondary = tuple(0.62 * c + 0.38 * (0.1 if dark else 0.95) for c in text)
        grid = (0.25, 0.25, 0.25) if dark else (0.88, 0.88, 0.88)
        return text, secondary, grid, dark

    def _on_draw(self, widget, cr):
        W, H = widget.get_allocated_width(), widget.get_allocated_height()
        text, secondary, grid, dark = self._inks()
        cr.select_font_face("Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
        top = 0
        if self.title:
            cr.set_font_size(13); cr.set_source_rgb(*text)
            e = cr.text_extents(self.title); cr.move_to((W - e.width) / 2 - e.x_bearing, 18); cr.show_text(self.title)
            top = 24
        n = len(self.axes)
        if n < 3:
            cr.set_font_size(12); cr.set_source_rgb(*secondary)
            msg = "No criterion to show (the run needs a full window)." if n == 0 else "At least three criteria are needed."
            e = cr.text_extents(msg); cr.move_to((W - e.width) / 2, H / 2); cr.show_text(msg)
            return
        cx, cy = W / 2.0, top + (H - top) / 2.0
        radius = max(40.0, min(W / 2.0 - 120, (H - top) / 2.0 - 34))
        angle = lambda k: -math.pi / 2 + 2 * math.pi * k / n
        scale = lambda r: radius * min(r, self.outer) / self.outer
        # . rings: 0.5, 1 (the limit, dashed), outer; the pass region inside the limit is tinted
        cr.set_source_rgba(_GOOD[0], _GOOD[1], _GOOD[2], 0.10 if dark else 0.07)
        self._polygon(cr, cx, cy, [scale(1.0)] * n, angle); cr.fill()
        cr.set_line_width(1.0)
        for ring in (0.5, 1.5, self.outer):
            if ring > self.outer: continue
            cr.set_source_rgb(*grid); self._polygon(cr, cx, cy, [scale(ring)] * n, angle); cr.stroke()
        cr.set_source_rgb(*secondary); cr.set_dash([5, 4]); cr.set_line_width(1.5)
        self._polygon(cr, cx, cy, [scale(1.0)] * n, angle); cr.stroke(); cr.set_dash([])
        cr.set_line_width(1.0); cr.set_source_rgb(*grid)
        for k in range(n):
            cr.move_to(cx, cy); cr.line_to(cx + radius * math.cos(angle(k)), cy + radius * math.sin(angle(k))); cr.stroke()
        cr.set_font_size(10); cr.set_source_rgb(*secondary)
        for ring, label in ((1.0, "limit"), (self.outer, "{:g}x".format(self.outer))):
            a0 = -math.pi / 2 + math.pi / n          # . between the first two axes, clear of the axis lines
            cr.move_to(cx + scale(ring) * math.cos(a0) + 3, cy + scale(ring) * math.sin(a0) - 3); cr.show_text(label)
        # . the data polygon
        radii = [scale(max(0.0, a["ratio"])) for a in self.axes]
        cr.set_source_rgba(_ACCENT[0], _ACCENT[1], _ACCENT[2], 0.16)
        self._polygon(cr, cx, cy, radii, angle); cr.fill_preserve()
        cr.set_source_rgb(*_ACCENT); cr.set_line_width(2.0); cr.stroke()
        # . vertices (status colour + surface ring) and labels (text ink, value / threshold, check or cross)
        self._hits = []
        surface = (0.11, 0.11, 0.11) if dark else (1.0, 1.0, 1.0)
        for k, a in enumerate(self.axes):
            x, y = cx + radii[k] * math.cos(angle(k)), cy + radii[k] * math.sin(angle(k))
            cr.arc(x, y, 6.0, 0, 2 * math.pi); cr.set_source_rgb(*surface); cr.fill()
            cr.arc(x, y, 4.5, 0, 2 * math.pi); cr.set_source_rgb(*(_GOOD if a["passed"] else _BAD)); cr.fill()
            self._hits.append((x, y, a))
            sn = math.sin(angle(k))
            lx, ly = cx + (radius + 14) * math.cos(angle(k)), cy + (radius + 14) * sn
            if sn < -0.7: ly -= 14                     # . top: both lines above the axis end
            elif sn > 0.7: ly += 8                     # . bottom: below it
            mark = "\u2713" if a["passed"] else "\u2717"
            over = ">" if a["ratio"] > self.outer else ""
            lines = [a["name"], "{}{} {:.2f} / {:g}".format(mark, over, a["value"], a["threshold"])]
            c = math.cos(angle(k))
            for j, line in enumerate(lines):
                cr.set_font_size(11 if j == 0 else 10.5)
                cr.set_source_rgb(*(text if j == 0 else secondary))
                e = cr.text_extents(line)
                tx = lx - e.width / 2 if abs(c) < 0.3 else (lx if c > 0 else lx - e.width)
                ty = ly + (j - 0.5) * 14 + 4
                cr.move_to(tx, ty); cr.show_text(line)

    @staticmethod
    def _polygon(cr, cx, cy, radii, angle):
        for k, r in enumerate(radii):
            x, y = cx + r * math.cos(angle(k)), cy + r * math.sin(angle(k))
            (cr.move_to if k == 0 else cr.line_to)(x, y)
        cr.close_path()

    def _on_tooltip(self, widget, x, y, keyboard, tooltip):
        for hx, hy, a in self._hits:
            if (x - hx) ** 2 + (y - hy) ** 2 <= 12 ** 2:
                tooltip.set_text("{}\nvalue {:.3f}, threshold {:g} (ratio {:.2f})\n{}".format(
                    a["name"], a["value"], a["threshold"], a["ratio"], "passes" if a["passed"] else "fails"))
                return True
        return False

    def save_png(self, path, width=640, height=520):
        surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width, height)
        cr = cairo.Context(surface)
        text, secondary, grid, dark = self._inks()
        cr.set_source_rgb(*((0.11, 0.11, 0.11) if dark else (1, 1, 1))); cr.paint()
        alloc_w, alloc_h = self.get_allocated_width, self.get_allocated_height
        self.get_allocated_width, self.get_allocated_height = (lambda: width), (lambda: height)
        try:
            self._on_draw(self, cr)
        finally:
            self.get_allocated_width, self.get_allocated_height = alloc_w, alloc_h
        surface.write_to_png(path)
