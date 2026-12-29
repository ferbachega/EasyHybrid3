#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: MBAR window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Analysis > MBAR Free Energy... (2026-12-29, second version). The PMF of a 1D
#      umbrella sampling run by MBAR, with the checks needed before using it. The numbers
#      come from util/mbar_analysis.analyse(), run in a thread (progress bar, Cancel).
#
#        Free energy   PMF with bootstrap band, pDynamo's WHAM on the same zero, reactant,
#                      barrier top and product marked; samples per bin
#        Overlap       MBAR overlap matrix, overlap of neighbours, window distributions
#        Windows       window free energies, BAR between neighbours, correlation (g),
#                      shift of each window's mean from its target
#        Convergence   PMF from 25/50/75/100 % of the data and from the two halves;
#                      barrier and reaction free energy against the data used
#
#      Below the plot: the window table and a text report (warnings first). Same layout
#      as the Umbrella Sampling Browser; plots in util/analysis_plot.py.
#

import math
import os
import threading
import traceback

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib

import numpy as np

from util.analysis_plot import AnalysisPlot, PALETTE

BLACK, GREY, BLUE, RED, ORANGE, GREEN = (0.1, 0.1, 0.1), (0.55, 0.55, 0.55), (0.08, 0.40, 0.75), (0.80, 0.16, 0.16), \
                                        (0.90, 0.45, 0.05), (0.18, 0.55, 0.20)
KCAL = 4.184

VIEWS = [("Free energy", "pmf", "PMF"),
         ("Free energy", "halves", "Convergence: the two halves"),
         ("Checks", "neighbour", "Overlap of neighbouring windows"),
         ("Checks", "hist", "Window distributions"),
         ("Checks", "trend", "Barrier against the data used"),
         ("Advanced", "fractions", "PMF from fractions of the data"),
         ("Advanced", "counts", "Samples per bin"),
         ("Advanced", "matrix", "MBAR overlap matrix"),
         ("Advanced", "fk", "Window free energies"),
         ("Advanced", "bar", "BAR between neighbours"),
         ("Advanced", "g", "Correlation of the samples (g)"),
         ("Advanced", "shift", "Mean against target")]
COLLAPSED = ("Advanced",)

ZERO = [("minimum", "lowest well-sampled point"), ("global", "lowest point"), ("value", "RC value:")]
ERRORS = [("blocks", "blocks of g samples (recommended)"), ("single", "single samples (optimistic)")]


class MBARWindow:

    def __init__(self, main=None):
        self.main = main
        self.window = None
        self.result = None
        self.busy = False
        self._cancel = False
        self.view = "pmf"
        self._pair = []                 # . bins marked on the PMF by clicks (A, B)

    # ================================================================= building
    def open_window(self, folder=None):
        if self.window is not None:
            self.window.present()
        else:
            self._build()
        if folder:
            self.entry_folder.set_text(folder)

    def _build(self):
        self.window = Gtk.Window(title="MBAR Free Energy")
        self.window.set_default_size(1280, 860)
        parent = getattr(self.main, "window", None)
        if parent is not None:
            self.window.set_transient_for(parent)
        self.window.connect("destroy", self._on_destroy)
        outer = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        self.window.add(outer)
        outer.pack_start(self._build_input_frame(), False, False, 0)

        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        outer.pack_start(paned, True, True, 0)

        # . left: views and the result summary
        left = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        left.set_size_request(310, -1)
        self.store = Gtk.TreeStore(str, str)
        parents = {}
        for cat, key, title in VIEWS:
            if cat not in parents:
                parents[cat] = self.store.append(None, ["<b>{}</b>".format(cat), ""])
            self.store.append(parents[cat], [title, key])
        self.tree = Gtk.TreeView(model=self.store)
        self.tree.set_headers_visible(False)
        self.tree.append_column(Gtk.TreeViewColumn("View", Gtk.CellRendererText(), markup=0))
        for cat, it in parents.items():
            if cat not in COLLAPSED:
                self.tree.expand_row(self.store.get_path(it), False)
        self.tree.get_selection().connect("changed", self._on_tree_changed)
        sw = Gtk.ScrolledWindow()
        sw.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        sw.add(self.tree)
        sw.set_size_request(-1, 200)
        left.pack_start(sw, False, False, 0)
        frame = Gtk.Frame(label=" Result ")
        self.label_summary = Gtk.Label(xalign=0, yalign=0)
        self.label_summary.set_line_wrap(True)
        self.label_summary.set_max_width_chars(40)
        self.label_summary.set_selectable(True)
        self.label_summary.set_margin_start(8); self.label_summary.set_margin_end(8)
        self.label_summary.set_margin_top(6); self.label_summary.set_margin_bottom(6)
        frame.add(self.label_summary)
        left.pack_start(frame, True, True, 0)
        paned.pack1(left, False, False)

        # . right: plot, table and report
        right = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_start=6)
        bar = Gtk.Box(spacing=6)
        self.label_view = Gtk.Label(xalign=0)
        bar.pack_start(self.label_view, True, True, 0)
        self.label_pair = Gtk.Label(xalign=0)
        self.label_pair.set_selectable(True)
        for text, cb, tip in (("Save Results...", self._on_save, "PMF and window table as text files (mbar/<name>_pmf.dat, _windows.dat)"),
                              ("Export Image...", self._on_export_image, "This plot as PNG or SVG")):
            b = Gtk.Button(label=text)
            b.set_tooltip_text(tip)
            b.connect("clicked", cb)
            bar.pack_end(b, False, False, 0)
        right.pack_start(bar, False, False, 0)
        right.pack_start(self.label_pair, False, False, 0)
        vpaned = Gtk.Paned(orientation=Gtk.Orientation.VERTICAL)
        self.plot = AnalysisPlot()
        self.plot.set_size_request(600, 380)
        self.plot.on_click = self._on_plot_click
        self.plot.on_right_click = lambda _info, _event: self._clear_pair()
        vpaned.pack1(self.plot, True, False)
        self.notebook = Gtk.Notebook()
        self.table = Gtk.TreeView()
        sw = Gtk.ScrolledWindow()
        sw.add(self.table)
        table_page = sw
        self.text = Gtk.TextView(editable=False, monospace=True, wrap_mode=Gtk.WrapMode.WORD_CHAR)
        self.text.set_left_margin(6)
        sw = Gtk.ScrolledWindow()
        sw.add(self.text)
        self.notebook.append_page(sw, Gtk.Label(label="Report"))
        self.notebook.append_page(table_page, Gtk.Label(label="Windows"))
        self.notebook.set_size_request(-1, 210)
        vpaned.pack2(self.notebook, False, False)
        vpaned.set_position(500)
        right.pack_start(vpaned, True, True, 0)
        paned.pack2(right, True, False)

        self.window.show_all()
        self.entry_value.set_sensitive(False)
        self.btn_cancel.set_sensitive(False)
        self._select_view("pmf")
        self._show_empty()

    def _build_input_frame(self):
        frame = Gtk.Frame(label=" Umbrella sampling run (1D) ")
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        frame.add(box)
        tabs = Gtk.Notebook()
        box.pack_start(tabs, False, False, 0)

        def spin(lo, hi, step, value, digits, tip):
            s = Gtk.SpinButton.new_with_range(lo, hi, step)
            s.set_digits(digits)
            s.set_value(value)
            s.set_tooltip_text(tip)
            return s

        # . Basic: what every run needs
        grid = Gtk.Grid(column_spacing=8, row_spacing=6, margin=8)
        self.entry_folder = Gtk.Entry(hexpand=True)
        self.entry_folder.set_placeholder_text("the umbrella sampling folder (with data_collection/)")
        self.entry_folder.connect("activate", self._on_compute)
        browse = Gtk.Button(label="Browse...")
        browse.connect("clicked", self._on_browse)
        grid.attach(Gtk.Label(label="Folder", xalign=0), 0, 0, 1, 1)
        grid.attach(self.entry_folder, 1, 0, 6, 1)
        grid.attach(browse, 7, 0, 1, 1)
        self.spin_resamples = spin(0, 1000, 10, 50, 0, "Bootstrap resamples for the error bars (0 = none). 50 is enough for "
                                                       "the band; each resample solves MBAR again")
        self.combo_unit = Gtk.ComboBoxText()
        self.combo_unit.append("kJ", "kJ/mol")
        self.combo_unit.append("kcal", "kcal/mol")
        self.combo_unit.set_active(0)
        self.combo_unit.connect("changed", lambda *_: self._refresh())
        self.check_wham = Gtk.CheckButton(label="Compute WHAM on the same data")
        self.check_wham.set_tooltip_text("Checked: WHAM is solved here with the same samples, bins and options as MBAR "
                                         "(about a second). Unchecked: the WHAM file pDynamo wrote for the run is shown, "
                                         "if there is one. Either way it is only a comparison: MBAR does not need it")
        grid.attach(Gtk.Label(label="Bootstrap", xalign=0), 0, 1, 1, 1)
        grid.attach(self.spin_resamples, 1, 1, 1, 1)
        grid.attach(Gtk.Label(label="Energy", xalign=0), 2, 1, 1, 1)
        grid.attach(self.combo_unit, 3, 1, 1, 1)
        grid.attach(self.check_wham, 4, 1, 3, 1)
        tabs.append_page(grid, Gtk.Label(label="Basic"))

        # . Advanced: data selection, grid, errors and zero
        grid = Gtk.Grid(column_spacing=8, row_spacing=6, margin=8)
        self.spin_bins = spin(10, 1000, 10, 100, 0, "Bins of the PMF along the coordinate")
        self.spin_discard = spin(0, 90, 5, 0, 0, "Percentage of each window's samples dropped at its start (equilibration)")
        self.spin_stride = spin(1, 1000, 1, 1, 0, "Use every n-th sample (faster; the correlation analysis tells how many are independent)")
        self.entry_temperature = Gtk.Entry(width_chars=7)
        self.entry_temperature.set_tooltip_text("Temperature in K; blank = that of the run")
        row = [("Bins", self.spin_bins), ("Discard (%)", self.spin_discard), ("Stride", self.spin_stride),
               ("T (K)", self.entry_temperature)]
        for n, (label, widget) in enumerate(row):
            grid.attach(Gtk.Label(label=label, xalign=0), 2 * n, 0, 1, 1)
            grid.attach(widget, 2 * n + 1, 0, 1, 1)
        self.combo_errors = Gtk.ComboBoxText()
        for key, text in ERRORS:
            self.combo_errors.append(key, text)
        self.combo_errors.set_active(0)
        self.combo_errors.set_tooltip_text("Bootstrap of blocks of g consecutive samples (g = statistical inefficiency of the "
                                           "window) keeps their time correlation; single samples underestimate the error")
        self.combo_zero = Gtk.ComboBoxText()
        for key, text in ZERO:
            self.combo_zero.append(key, text)
        self.combo_zero.set_active(0)
        self.combo_zero.set_tooltip_text("Where the PMF is zero. 'Lowest well-sampled point' ignores the bins at the ends with "
                                         "few samples, whose values are noisy and would shift the whole curve")
        self.combo_zero.connect("changed", lambda c: self.entry_value.set_sensitive(c.get_active_id() == "value"))
        self.entry_value = Gtk.Entry(width_chars=8)
        grid.attach(Gtk.Label(label="Errors", xalign=0), 0, 1, 1, 1)
        grid.attach(self.combo_errors, 1, 1, 3, 1)
        grid.attach(Gtk.Label(label="Zero at", xalign=0), 4, 1, 1, 1)
        grid.attach(self.combo_zero, 5, 1, 2, 1)
        grid.attach(self.entry_value, 7, 1, 1, 1)
        tabs.append_page(grid, Gtk.Label(label="Advanced"))

        run = Gtk.Box(spacing=8)
        self.btn_compute = Gtk.Button(label="Compute")
        self.btn_compute.connect("clicked", self._on_compute)
        self.btn_cancel = Gtk.Button(label="Cancel")
        self.btn_cancel.connect("clicked", self._on_cancel)
        self.progress = Gtk.ProgressBar(show_text=True, hexpand=True)
        self.progress.set_text("")
        run.pack_start(self.btn_compute, False, False, 0)
        run.pack_start(self.btn_cancel, False, False, 0)
        run.pack_start(self.progress, True, True, 0)
        box.pack_start(run, False, False, 0)
        return frame

    # ================================================================= computing
    def _on_browse(self, *_):
        dialog = Gtk.FileChooserDialog(title="Umbrella sampling folder", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        current = self.entry_folder.get_text().strip()
        if current and os.path.isdir(current):
            dialog.set_current_folder(os.path.dirname(current.rstrip(os.sep)))
        if dialog.run() == Gtk.ResponseType.OK:
            self.entry_folder.set_text(dialog.get_filename())
        dialog.destroy()

    def _options(self):
        folder = os.path.expanduser(self.entry_folder.get_text().strip())
        if not os.path.isdir(os.path.join(folder, "data_collection")):
            raise ValueError("Not an umbrella sampling folder (no data_collection/): {}".format(folder))
        text = self.entry_temperature.get_text().strip()
        try:
            temperature = float(text) if text else None
        except ValueError:
            raise ValueError("The temperature must be a number (K) or blank.")
        zero = self.combo_zero.get_active_id()
        value = None
        if zero == "value":
            try:
                value = float(self.entry_value.get_text())
            except ValueError:
                raise ValueError("Give the RC value where the PMF is zero.")
        return {"folder": folder, "bins": self.spin_bins.get_value_as_int(), "resamples": self.spin_resamples.get_value_as_int(),
                "temperature": temperature, "discard": self.spin_discard.get_value() / 100.0,
                "stride": self.spin_stride.get_value_as_int(), "reference": zero, "reference_value": value,
                "blocks": self.combo_errors.get_active_id() == "blocks", "wham": self.check_wham.get_active()}

    def _on_compute(self, *_):
        if self.busy:
            return
        try:
            options = self._options()
        except ValueError as exc:
            self._error(str(exc))
            return
        self.busy, self._cancel = True, False
        self.btn_compute.set_sensitive(False)
        self.btn_cancel.set_sensitive(True)
        self.progress.set_fraction(0.0)
        self.progress.set_text("Starting...")
        threading.Thread(target=self._worker, args=(options,), daemon=True).start()

    def _on_cancel(self, *_):
        self._cancel = True
        self.progress.set_text("Cancelling...")

    def _progress(self, stage, fraction):
        from util.free_energy_estimators import Cancelled
        if self._cancel:
            raise Cancelled()
        GLib.idle_add(self._set_progress, stage, fraction)

    def _set_progress(self, stage, fraction):
        if self.window is not None:
            self.progress.set_fraction(min(1.0, max(0.0, fraction)))
            self.progress.set_text(stage)
        return False

    def _worker(self, options):
        from util import mbar_analysis as MA
        from util.free_energy_estimators import Cancelled
        try:
            result = MA.analyse(progress=self._progress, **options)
            GLib.idle_add(self._done, result, None)
        except Cancelled:
            GLib.idle_add(self._done, None, "cancelled")
        except Exception as exc:
            GLib.idle_add(self._done, None, "%s\n\n%s" % (exc, traceback.format_exc(limit=3)))

    def _done(self, result, error):
        self.busy = False
        if self.window is None:
            return False
        self.btn_compute.set_sensitive(True)
        self.btn_cancel.set_sensitive(False)
        if error == "cancelled":
            self.progress.set_fraction(0.0)
            self.progress.set_text("Cancelled.")
            return False
        if error:
            self.progress.set_text("MBAR failed.")
            self._error(error)
            return False
        self.result = result
        self._pair = []
        self.progress.set_fraction(1.0)
        self.progress.set_text("Done: {} windows, {} ({} iterations){}".format(
            len(result["windows"]), result["solver"], result["iterations"],
            ", {} warning(s)".format(len(result["warnings"])) if result["warnings"] else ""))
        self._fill_table()
        self._fill_report()
        self._refresh()
        return False

    # ================================================================= views
    def _select_view(self, key):
        def visit(model, path, it, _data):
            if model[it][1] == key:
                self.tree.get_selection().select_iter(it)
                return True
            return False
        self.store.foreach(visit, None)

    def _on_tree_changed(self, selection):
        model, it = selection.get_selected()
        if it is None or not model[it][1]:
            return
        self.view = model[it][1]
        self._refresh()

    def _unit(self):
        return (1.0 / KCAL, "kcal/mol") if self.combo_unit.get_active_id() == "kcal" else (1.0, "kJ/mol")

    def _show_empty(self):
        self.plot.clear()
        self.label_view.set_markup("<i>Choose an umbrella sampling folder and press Compute.</i>")
        self.label_summary.set_text("No result yet.\n\nMBAR uses every sample of every window with the bias of each "
                                    "window. Check the overlap, the correlation and the convergence views before "
                                    "using the PMF.")

    def _refresh(self):
        if self.window is None:
            return
        r = self.result
        title = dict((k, t) for _c, k, t in VIEWS).get(self.view, "")
        if r is None:
            self._show_empty()
            return
        self.label_view.set_markup("<b>{}</b>".format(title))
        self.plot.set_markers([])
        self.plot.pair, self.plot.pair_text = [], ""
        self.label_pair.set_text("")
        try:
            getattr(self, "_view_" + self.view)(r)
        except Exception as exc:
            self.plot.clear()
            self.label_view.set_markup("<b>{}</b>: could not draw ({})".format(title, GLib.markup_escape_text(str(exc))))
        self._fill_summary()

    def _view_pmf(self, r):
        f, unit = self._unit()
        P = r["pmf"]
        x, F = P["x"], P["F"] * f
        series = [{"x": x, "y": F, "label": "MBAR", "color": BLUE, "width": 2.4}]
        if P["lo"] is not None:
            series.append({"x": x, "y": P["lo"] * f, "label": "95 % band", "color": BLUE, "dash": True, "width": 1.0})
            series.append({"x": x, "y": P["hi"] * f, "label": "", "color": BLUE, "dash": True, "width": 1.0})
        if r["wham"] is not None:
            series.append({"x": r["wham"]["x"], "y": r["wham"]["F"] * f,
                           "label": "WHAM (pDynamo file)" if r["wham"].get("file") else "WHAM (same data)", "color": ORANGE,
                           "dash": True, "width": 1.8})
        poor = np.where(~P["good"], F, np.nan)
        if np.isfinite(poor).any():
            series.append({"x": x, "y": poor, "label": "few samples", "color": GREY, "style": "points"})
        self.plot.set_lines(series, r["rc_label"], "PMF ({})".format(unit), "MBAR free energy · zero at RC = {:.3f}".format(P["reference_rc"]))
        L = r["landmarks"]
        if L and not self._pair:
            self.plot.set_markers([(L[k]["rc"], L[k]["F"] * f) for k in ("reactant", "ts", "product")])
        self._show_pair()

    # ----------------------------------------------------------------- A/B on the PMF
    def _on_plot_click(self, info):
        """ PMF view: first click marks A, second B (the barrier and ΔF between them), third starts again.
            The click snaps to the MBAR curve; right click clears. """
        if self.view != "pmf" or self.result is None or info is None:
            return
        P = self.result["pmf"]
        ok = np.where(np.isfinite(P["F"]))[0]
        n = int(ok[np.argmin(np.abs(P["x"][ok] - info["x"]))])
        if len(self._pair) >= 2:
            self._pair = [n]
        elif self._pair != [n]:
            self._pair.append(n)
        self._refresh()

    def _clear_pair(self):
        if self._pair:
            self._pair = []
            self._refresh()

    def _show_pair(self):
        r = self.result
        f, unit = self._unit()
        P = r["pmf"]
        x, F = P["x"], P["F"]
        se = P["se"]
        self.plot.pair = [(float(x[n]), float(F[n] * f)) for n in self._pair]
        if not self._pair:
            self.label_pair.set_markup("<small>Click two points on the PMF for the barrier and ΔF between them "
                                       "(right click clears). Red rings: reactant, barrier top and product found automatically.</small>")
            return
        a = self._pair[0]
        if len(self._pair) == 1:
            self.label_pair.set_markup("A: RC = {:.3f}, F = {:.2f} {}. Click a second point.".format(x[a], F[a] * f, unit))
            return
        b = self._pair[1]
        lo, hi = sorted((a, b))
        seg = F[lo:hi + 1]
        top = lo + int(np.nanargmax(seg))
        delta, barrier = (F[b] - F[a]) * f, (F[top] - F[a]) * f
        err = ""
        R = r.get("replicas")
        if R is not None and len(R):
            with np.errstate(invalid="ignore"):
                err_d = np.nanstd(R[:, b] - R[:, a]) * f
                err_b = np.nanstd(R[:, top] - R[:, a]) * f
            err = (" ± {:.2f}".format(err_b), " ± {:.2f}".format(err_d))
        else:
            err = ("", "")
        self.plot.pair_text = "ΔF = {:+.2f} {}".format(delta, unit)
        self.label_pair.set_markup(
            "<b>A → B</b>: barrier {:.2f}{} {u} (top at RC = {:.3f}) · ΔF = {:+.2f}{} {u} · "
            "A at {:.3f}, B at {:.3f}".format(barrier, err[0], x[top], delta, err[1], x[a], x[b], u=unit))
        self.plot.set_markers([(float(x[top]), float(F[top] * f))] if top not in (a, b) else [])

    def _view_counts(self, r):
        P = r["pmf"]
        series = [{"x": P["x"], "y": P["counts"].astype(float), "style": "bars", "color": BLUE, "label": "samples",
                   "colors": [BLUE if g else GREY for g in P["good"]]}]
        self.plot.set_lines(series, r["rc_label"], "samples per bin", "Samples per bin (grey: too few to set the zero or a landmark)", ymin=0)

    def _view_matrix(self, r):
        O = r["overlap"]["matrix"]
        labels = [str(w["index"]) for w in r["windows"]]
        self.plot.set_heatmap([list(row) for row in O], "window", "window", "MBAR overlap matrix (rows sum to 1)",
                              vmin=0.0, vmax=float(np.max(O)), row_labels=labels, col_labels=labels, value_label="overlap")

    def _view_neighbour(self, r):
        from util.mbar_analysis import LOW_OVERLAP
        o = r["overlap"]["neighbour"]
        x2 = [0.5 * (a["target"] + b["target"]) for a, b in zip(r["windows"], r["windows"][1:])]
        series = [{"x": x2, "y": o, "label": "overlap with the next window", "color": BLUE, "symbols": True}]
        self.plot.set_lines(series, r["rc_label"], "overlap", "Overlap of neighbouring windows (dashed: {:.2f})".format(LOW_OVERLAP),
                            ymin=0, hline=LOW_OVERLAP)

    def _view_hist(self, r):
        c = r["hist_x"]
        series = [{"x": c, "y": h, "color": PALETTE[n % len(PALETTE)], "width": 1.2} for n, h in enumerate(r["histograms"])]
        unit = r["rc_unit"]
        self.plot.set_lines(series, r["rc_label"], "probability density" + (" (1/{})".format(unit) if unit else ""),
                            "Distribution of each window", ymin=0)

    def _view_fk(self, r):
        f, unit = self._unit()
        xs = [w["target"] for w in r["windows"]]
        ys = [w["f"] * f for w in r["windows"]]
        self.plot.set_lines([{"x": xs, "y": ys, "color": BLUE, "symbols": True, "label": "f_k"}], r["rc_label"] + " (target)",
                            "free energy of the window ({})".format(unit), "MBAR free energies of the biased windows")

    def _view_bar(self, r):
        f, unit = self._unit()
        w = r["windows"]
        x2 = [0.5 * (a["target"] + b["target"]) for a, b in zip(w, w[1:])]
        ys = [a["bar_next"] * f for a in w[:-1]]
        self.plot.set_lines([{"x": x2, "y": ys, "color": BLUE, "symbols": True, "label": "BAR"}], r["rc_label"],
                            "ΔF to the next window ({})".format(unit), "BAR between neighbouring windows (each pair alone)", hline=0.0)

    def _view_g(self, r):
        w = r["windows"]
        self.plot.set_lines([{"x": [a["target"] for a in w], "y": [a["g"] for a in w], "color": BLUE, "symbols": True,
                              "label": "g"}], r["rc_label"] + " (target)", "statistical inefficiency g",
                            "Correlation of the samples: N / g are independent", ymin=0, hline=1.0)

    def _view_shift(self, r):
        w = r["windows"]
        self.plot.set_lines([{"x": [a["target"] for a in w], "y": r["shifts"], "color": BLUE, "symbols": True, "label": "shift"}],
                            r["rc_label"] + " (target)", "|mean − target| / restraint width",
                            "Shift of each window from its target (large: steep PMF or a stiff region)", ymin=0)

    def _view_fractions(self, r):
        f, unit = self._unit()
        C = r["convergence"]
        if not C:
            self.plot.clear(); return
        x = r["pmf"]["x"]
        colors = [GREY, GREEN, ORANGE, BLUE]
        series = [{"x": x, "y": item["F"] * f, "label": "first " + item["name"], "color": c, "width": 2.2 if item["fraction"] == 1 else 1.4}
                  for item, c in zip(C["fractions"], colors)]
        self.plot.set_lines(series, r["rc_label"], "PMF ({})".format(unit), "PMF from the first 25, 50, 75 and 100 % of each window")

    def _view_halves(self, r):
        f, unit = self._unit()
        C = r["convergence"]
        if not C:
            self.plot.clear(); return
        x = r["pmf"]["x"]
        series = [{"x": x, "y": r["pmf"]["F"] * f, "label": "all data", "color": BLACK, "width": 2.2},
                  {"x": x, "y": C["halves"]["first half"]["F"] * f, "label": "first half", "color": BLUE},
                  {"x": x, "y": C["halves"]["second half"]["F"] * f, "label": "second half", "color": ORANGE}]
        self.plot.set_lines(series, r["rc_label"], "PMF ({})".format(unit), "PMF from each half of the data")

    def _view_trend(self, r):
        f, unit = self._unit()
        C = r["convergence"]
        if not C or "barrier" not in C["fractions"][0]:
            self.plot.clear()
            self.label_view.set_markup("<b>Barrier against the data used</b>: no barrier between two minima in this profile.")
            return
        xs = [100 * item["fraction"] for item in C["fractions"]]
        series = [{"x": xs, "y": [item["barrier"] * f for item in C["fractions"]], "label": "barrier", "color": BLUE, "symbols": True},
                  {"x": xs, "y": [item["reaction"] * f for item in C["fractions"]], "label": "reaction ΔF", "color": ORANGE, "symbols": True}]
        self.plot.set_lines(series, "data used (% of each window, from its start)", unit,
                            "Barrier and reaction free energy as the data grow (flat = converged)")

    # ================================================================= text
    def _fill_summary(self):
        r = self.result
        if r is None:
            return
        f, unit = self._unit()
        L = r["landmarks"]
        lines = []
        if L:
            pm = lambda key: " ± {:.2f}".format(L[key] * f) if key in L else ""
            lines.append("<b>Barrier</b>  {:.2f}{} {}".format(L["barrier"] * f, pm("barrier_se"), unit))
            lines.append("<b>Reaction ΔF</b>  {:.2f}{} {}".format(L["reaction"] * f, pm("reaction_se"), unit))
            lines.append("reactant {:.3f} · top {:.3f} · product {:.3f} {}".format(
                L["reactant"]["rc"], L["ts"]["rc"], L["product"]["rc"], r["rc_unit"]))
        else:
            lines.append("<b>No barrier</b> between two minima in the well-sampled range.")
        C = r["convergence"]
        if C and C.get("halves_barrier_difference") is not None:
            lines.append("halves: barrier differs by {:.2f}, ΔF by {:.2f} {}".format(
                C["halves_barrier_difference"] * f, C["halves_reaction_difference"] * f, unit))
        o = r["overlap"]["neighbour"]
        lines.append("lowest neighbour overlap {:.3f}".format(min(o)))
        g = [w["g"] for w in r["windows"]]
        lines.append("g {:.1f}–{:.1f} · independent samples {:.0f}".format(min(g), max(g), sum(w["n_eff"] for w in r["windows"])))
        if r["wham"] is not None and r["wham"].get("max_difference") is not None:
            lines.append("|MBAR − WHAM| up to {:.2f} {}".format(r["wham"]["max_difference"] * f, unit))
        lines.append("{} windows · {:.0f} K · {} ({} it.)".format(len(r["windows"]), r["temperature"], r["solver"], r["iterations"]))
        if r["warnings"]:
            lines.append("")
            lines.append("<span foreground='#c0392b'><b>{} warning(s)</b>: see the Report tab.</span>".format(len(r["warnings"])))
        else:
            lines.append("")
            lines.append("<span foreground='#1e8449'><b>No warnings.</b></span>")
        self.label_summary.set_markup("\n".join(lines))

    def _fill_table(self):
        r = self.result
        columns = ["window", "target", "k", "samples", "mean", "std", "g", "independent", "F (kJ/mol)", "BAR next", "overlap next"]
        store = Gtk.ListStore(*([str] * len(columns)))
        fmt = lambda v, s: "–" if v is None else s.format(v)
        for w in r["windows"]:
            store.append([str(w["index"]), "{:.4f}".format(w["target"]), "{:g}".format(w["force"]), str(w["n"]),
                          "{:.4f}".format(w["mean"]), "{:.4f}".format(w["std"]), "{:.1f}".format(w["g"]), "{:.0f}".format(w["n_eff"]),
                          "{:.3f}".format(w["f"]), fmt(w["bar_next"], "{:.3f}"), fmt(w["overlap_next"], "{:.3f}")])
        for column in self.table.get_columns():
            self.table.remove_column(column)
        for n, name in enumerate(columns):
            renderer = Gtk.CellRendererText(xalign=1.0 if n else 0.5)
            column = Gtk.TreeViewColumn(name, renderer, text=n)
            column.set_resizable(True)
            self.table.append_column(column)
        self.table.set_model(store)

    def _fill_report(self):
        r = self.result
        L = r["landmarks"]
        out = ["MBAR free energy of {}".format(r["folder"]), ""]
        if r["warnings"]:
            out.append("WARNINGS")
            out += ["  - " + w for w in r["warnings"]]
            out.append("")
        out.append("Coordinate: {}".format(r["rc_description"]))
        out.append("{} windows, {:.1f} K, {} samples used ({} independent); discard {:.0f} %, stride {}".format(
            len(r["windows"]), r["temperature"], sum(w["n"] for w in r["windows"]), int(sum(w["n_eff"] for w in r["windows"])),
            100 * r["discard"], r["stride"]))
        out.append("MBAR: {} solver, {} iterations, converged {}".format(r["solver"], r["iterations"], r["converged"]))
        out.append("Errors: {} bootstrap resamples, {}".format(r["resamples"], "blocks of g samples" if r["blocks"] else "single samples"))
        out.append("Zero of the PMF at RC = {:.4f}".format(r["pmf"]["reference_rc"]))
        if L:
            se = lambda k: " +- {:.2f}".format(L[k]) if k in L else ""
            out += ["", "Reactant minimum  RC = {:.4f}".format(L["reactant"]["rc"]),
                    "Barrier top       RC = {:.4f}".format(L["ts"]["rc"]),
                    "Product minimum   RC = {:.4f}".format(L["product"]["rc"]),
                    "Barrier           {:.2f}{} kJ/mol ({:.2f} kcal/mol)".format(L["barrier"], se("barrier_se"), L["barrier"] / KCAL),
                    "Reaction dF       {:.2f}{} kJ/mol ({:.2f} kcal/mol)".format(L["reaction"], se("reaction_se"), L["reaction"] / KCAL)]
        C = r["convergence"]
        if C and L:
            out += ["", "Convergence (barrier / reaction dF, kJ/mol):"]
            out += ["  first {:>5}: {:8.2f} {:8.2f}".format(i["name"], i["barrier"], i["reaction"]) for i in C["fractions"]]
            for name in ("first half", "second half"):
                out.append("  {:>11}: {:8.2f} {:8.2f}".format(name, C["halves"][name]["barrier"], C["halves"][name]["reaction"]))
        if r["wham"] is not None:
            out += ["", "WHAM: {}".format(r["wham"].get("source") or r["wham"].get("file"))]
            if r["wham"].get("max_difference") is not None:
                out.append("Largest |MBAR - WHAM| in the well-sampled range (same zero): {:.2f} kJ/mol".format(r["wham"]["max_difference"]))
        self.text.get_buffer().set_text("\n".join(out))

    # ================================================================= output
    def _on_save(self, *_):
        if self.result is None:
            self._error("Compute first.")
            return
        from util import mbar_analysis as MA
        dialog = Gtk.FileChooserDialog(title="Save the MBAR results (folder)", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        default = os.path.join(self.result["folder"], "mbar")
        os.makedirs(default, exist_ok=True)
        dialog.set_current_folder(default)
        response, folder = dialog.run(), dialog.get_filename()
        dialog.destroy()
        if response == Gtk.ResponseType.OK and folder:
            paths = MA.write_outputs(self.result, folder)
            with open(os.path.join(folder, "mbar_report.txt"), "w") as handle:
                buffer = self.text.get_buffer()
                handle.write(buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), False) + "\n")
            self.progress.set_text("Saved: " + ", ".join(os.path.basename(p) for p in paths) + ", mbar_report.txt")

    def _on_export_image(self, *_):
        if self.result is None:
            return
        dialog = Gtk.FileChooserDialog(title="Export Image", transient_for=self.window, action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_SAVE, Gtk.ResponseType.OK)
        dialog.set_do_overwrite_confirmation(True)
        dialog.set_current_folder(self.result["folder"])
        dialog.set_current_name("mbar_{}.png".format(self.view))
        response, path = dialog.run(), dialog.get_filename()
        dialog.destroy()
        if response == Gtk.ResponseType.OK and path:
            if not path.lower().endswith((".png", ".svg")):
                path += ".png"
            self.plot.export(path, scale=2)

    def _error(self, text):
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.ERROR,
                                   buttons=Gtk.ButtonsType.OK, text="MBAR")
        dialog.format_secondary_text(text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        self._cancel = True
        self.window = None
