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
#      Analysis > MBAR Free Energy... The PMF of an umbrella sampling run by MBAR (the same command as
#      the automation API `mbar`): window free energies, neighbour BAR differences, the PMF with
#      bootstrap error bands, and WHAM for comparison when the run has a WHAM result.
#
#      The computation runs in a thread so the window stays responsive during the bootstrap.
#

import os
import threading
import traceback

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk, GLib

from util.analysis_plot import AnalysisPlot

BLUE, RED, GREY = (0.08, 0.40, 0.75), (0.80, 0.16, 0.16), (0.55, 0.55, 0.55)


class MBARWindow:

    def __init__(self, main=None):
        self.main = main
        self.window = None
        self.result = None
        self.busy = False
        self._folder = None

    # ------------------------------------------------------------------ window
    def open_window(self):
        if self.window is not None:
            self.window.present()
            return
        self.window = Gtk.Window(title="MBAR Free Energy")
        self.window.set_default_size(1000, 680)
        self.window.set_transient_for(self.main.window)
        self.window.connect("destroy", self._on_destroy)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=10)
        self.window.add(box)

        intro = Gtk.Label(xalign=0)
        intro.set_line_wrap(True)
        intro.set_markup("<b>MBAR free energy of an umbrella sampling run.</b> Every sample of every window is used, with the "
                         "bias of each window. The bootstrap band resamples each window: it is optimistic when the samples "
                         "are correlated. Check the converged flag and the overlap of the windows before using a PMF.")
        box.pack_start(intro, False, False, 0)
        box.pack_start(self._build_inputs(), False, False, 0)

        run = Gtk.Box(spacing=8)
        self.btn_compute = Gtk.Button(label="Compute")
        self.btn_compute.connect("clicked", self._on_compute)
        self.label_status = Gtk.Label(xalign=0)
        self.label_status.set_ellipsize(3)
        run.pack_start(self.btn_compute, False, False, 0)
        run.pack_start(self.label_status, True, True, 0)
        box.pack_start(run, False, False, 0)

        self.warning = Gtk.Label(xalign=0)
        self.warning.set_line_wrap(True)
        box.pack_start(self.warning, False, False, 0)

        paned = Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL)
        self.plot_pmf = AnalysisPlot()
        self.plot_pmf.set_size_request(520, 380)
        paned.pack1(self.plot_pmf, True, False)
        side = Gtk.ScrolledWindow()
        side.set_size_request(340, -1)
        self.text = Gtk.TextView(editable=False, cursor_visible=False, wrap_mode=Gtk.WrapMode.WORD)
        self.text.get_buffer().set_text("Choose the umbrella folder and press Compute.")
        side.add(self.text)
        paned.pack2(side, False, False)
        box.pack_start(paned, True, True, 0)
        self.window.show_all()

    def _build_inputs(self):
        grid = Gtk.Grid(column_spacing=10, row_spacing=6)
        grid.attach(Gtk.Label(label="Umbrella folder:", xalign=0), 0, 0, 1, 1)
        self.entry_folder = Gtk.Entry()
        self.entry_folder.set_hexpand(True)
        self.entry_folder.set_tooltip_text("Folder of the umbrella run (the one with data_collection/ and wham/)")
        if self.main is not None and getattr(self.main, "home", None):
            self.entry_folder.set_text(self.main.home)
        grid.attach(self.entry_folder, 1, 0, 1, 1)
        browse = Gtk.Button(label="Browse...")
        browse.connect("clicked", self._on_browse)
        grid.attach(browse, 2, 0, 1, 1)

        self.entry_name = self._entry(grid, 1, "Name:", "mbar", "Output name: mbar/<name>_pmf.dat")
        self.entry_bins = self._entry(grid, 2, "Bins:", "100", "Number of distance bins of the PMF")
        self.entry_resamples = self._entry(grid, 3, "Bootstrap resamples:", "100",
                                           "0 = no error bands; 100-200 is usual (takes longer)")
        self.entry_temperature = self._entry(grid, 4, "Temperature (K):", "",
                                             "Blank = the temperature of the run")
        return grid

    def _entry(self, grid, row, label, value, tip):
        grid.attach(Gtk.Label(label=label, xalign=0), 0, row, 1, 1)
        e = Gtk.Entry()
        e.set_text(value)
        e.set_width_chars(12)
        e.set_halign(Gtk.Align.START)
        e.set_tooltip_text(tip)
        grid.attach(e, 1, row, 1, 1)
        return e

    # ----------------------------------------------------------------- actions
    def _on_browse(self, *_):
        dialog = Gtk.FileChooserDialog(title="Umbrella folder", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        if dialog.run() == Gtk.ResponseType.OK:
            self.entry_folder.set_text(dialog.get_filename())
        dialog.destroy()

    def _values(self):
        folder = os.path.expanduser(self.entry_folder.get_text().strip())
        if not os.path.isdir(folder):
            raise ValueError("The umbrella folder does not exist: %s" % folder)
        try:
            bins = int(self.entry_bins.get_text())
            resamples = int(self.entry_resamples.get_text())
            temp_text = self.entry_temperature.get_text().strip()
            temperature = float(temp_text) if temp_text else None
        except ValueError:
            raise ValueError("Bins and resamples must be whole numbers, the temperature a number.")
        if bins < 2 or resamples < 0:
            raise ValueError("Bins must be at least 2 and resamples 0 or more.")
        return {"folder": folder, "name": self.entry_name.get_text().strip() or "mbar", "bins": bins,
                "temperature": temperature, "resamples": resamples, "detail": "full"}

    def _on_compute(self, *_):
        if self.busy:
            return
        try:
            values = self._values()
        except ValueError as exc:
            self._error(str(exc))
            return
        self.busy = True
        self._folder = values["folder"]
        self.btn_compute.set_sensitive(False)
        self.label_status.set_text("Computing MBAR (bootstrap: %d resamples)..." % values["resamples"])
        threading.Thread(target=self._worker, args=(values,), daemon=True).start()

    def _worker(self, values):
        try:
            from automation.api import AutomationAPI
            result = AutomationAPI(self.main).mbar(**values)
            GLib.idle_add(self._done, result, None)
        except Exception as exc:
            GLib.idle_add(self._done, None, "%s\n%s" % (exc, traceback.format_exc(limit=2)))

    def _done(self, result, error):
        self.busy = False
        self.btn_compute.set_sensitive(True)
        if error:
            self.label_status.set_text("MBAR failed.")
            self._error(error)
            return False
        self.result = result
        self._show(result, self._folder)
        return False

    def _show(self, r, folder):
        import numpy as np
        pmf_file = r["pmf_file"]
        rows = [l.split() for l in open(pmf_file) if l.strip() and not l.startswith("#")]
        data = np.array([[float(v) if v.lower() != "nan" else np.nan for v in row] for row in rows], dtype=float)
        x, F = data[:, 0], data[:, 1]
        series = [{"x": x, "y": F, "label": "MBAR PMF", "color": BLUE, "style": "line"}]
        if data.shape[1] >= 5:
            series.append({"x": x, "y": data[:, 3], "label": "95 % band", "color": BLUE, "style": "line", "dash": True,
                           "width": 1.0})
            series.append({"x": x, "y": data[:, 4], "label": "", "color": BLUE, "style": "line", "dash": True,
                           "width": 1.0})
        wham = os.path.join(folder, "wham", "wham_pmf.log")
        if os.path.isfile(wham):
            w = np.loadtxt(wham)
            series.append({"x": w[:, 0], "y": w[:, 1] - w[:, 1].min(), "label": "WHAM", "color": RED,
                           "style": "line", "dash": True})
        self.plot_pmf.set_lines(series, xlabel="distance (Å)", ylabel="PMF (kJ/mol)",
                                title="PMF: MBAR (band) and WHAM", ymin=None)
        self.warning.set_markup("" if r.get("converged") else
                                "<span foreground='#c0392b'><b>MBAR did not converge: do not use this PMF.</b></span>")
        lines = [
            "Converged: %s (%s iterations)" % (r.get("converged"), r.get("iterations")),
            "Windows: %s" % r.get("windows"),
            "",
            "Window free energies (kJ/mol):",
        ]
        lines += ["  %2d  %8.3f" % (i, v) for i, v in enumerate(r.get("window_free_energies", []))]
        lines += ["", "BAR differences of neighbours (kJ/mol):"]
        lines += ["  %2d-%2d  %8.3f" % (i, i + 1, v) for i, v in enumerate(r.get("bar_differences", []))]
        if "highest" in r:
            lines += ["", "Highest PMF point: %.2f kJ/mol at %.3f Å" % (r["highest"]["energy"], r["highest"]["rc"])]
        for m in r.get("local_maxima", []):
            lines += ["  local maximum: %.2f kJ/mol at %.3f Å (prominence %.2f)" % (m["energy"], m["rc"], m["prominence"])]
        for m in r.get("local_minima", []):
            lines += ["  local minimum: %.2f kJ/mol at %.3f Å" % (m["energy"], m["rc"])]
        lines += ["", "PMF file:", r["pmf_file"]]
        self.text.get_buffer().set_text("\n".join(lines))
        self.label_status.set_text("Done: %s" % r["pmf_file"])

    def _error(self, text):
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.ERROR,
                                   buttons=Gtk.ButtonsType.OK, text="MBAR")
        dialog.format_secondary_text(text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        self.window = None
