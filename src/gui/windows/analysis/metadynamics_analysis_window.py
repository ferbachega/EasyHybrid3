#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Metadynamics Analysis window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Analysis > Metadynamics Analysis... Reads a metadynamics run (its folder) and shows:
#        Overview     the free energy at the end, the hills in time, where the hills were put, occupancy
#        Convergence  the free energy at 10 times of the run, the change between them, the bias and the height
#        Trajectory   the collective variable, the bias, the RMSD, the radius of gyration and the displacement of
#                     each atom, frame by frame; a frame slider moves a marker on every plot and the frame of
#                     the 3D view ("Show in 3D" imports the trajectory as an object)
#        Replicas     the free energy of several runs on the same axes, and a table of their minima and barriers
#        Summary      the main numbers and a verdict on convergence
#      "Export figures" writes every plot as PNG into <run>/analysis/figures.
#

import os

import numpy as np
import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gtk
from util.window_parent import make_independent

from util.analysis_plot import AnalysisPlot, palette_color, PALETTE
from util import metadynamics_analysis as ma

BLUE, ORANGE, GREY, GREEN, RED = (0.08, 0.40, 0.75), (0.90, 0.45, 0.05), (0.55, 0.55, 0.55), (0.20, 0.60, 0.25), (0.80, 0.15, 0.15)
MARK = (0.10, 0.10, 0.10)


class MetadynamicsAnalysisWindow:

    def __init__(self, main=None):
        self.main = main
        self.window = None
        self.folders = []          # the runs; the first one is the primary run
        self.run = None            # RunData of the primary run
        self.others = []           # RunData of the other runs (replicas)
        self.conv = None
        self.summary = None
        self.traj = None
        self.plots = {}            # name -> AnalysisPlot, for the export
        self.vobject_index = None  # the trajectory imported in 3D
        self.frame = 0

    # ------------------------------------------------------------------ window
    def open_window(self):
        if self.window is not None:
            self.window.present()
            return
        self.window = Gtk.Window(title="Metadynamics Analysis")
        self.window.set_default_size(1280, 860)
        make_independent(self.window)
        self.window.connect("destroy", self._on_destroy)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        self.window.add(box)

        bar = Gtk.Box(spacing=6)
        self.entry_folder = Gtk.Entry()
        self.entry_folder.set_placeholder_text("Folder of a metadynamics run (the <name> folder with run.json)")
        self.entry_folder.set_hexpand(True)
        btn_browse = Gtk.Button(label="Browse...")
        btn_browse.connect("clicked", self._on_browse)
        btn_analyse = Gtk.Button(label="Analyse")
        btn_analyse.set_tooltip_text("Read the run, rebuild the free energy and read the trajectory")
        btn_analyse.connect("clicked", self._on_analyse)
        btn_add = Gtk.Button(label="Add replica...")
        btn_add.set_tooltip_text("Add another run of the same system (replicas, for the Replicas tab)")
        btn_add.connect("clicked", self._on_add_replica)
        btn_clear = Gtk.Button(label="Clear replicas")
        btn_clear.connect("clicked", self._on_clear_replicas)
        for w in (self.entry_folder, btn_browse, btn_analyse, btn_add, btn_clear):
            bar.pack_start(w, w is self.entry_folder, w is self.entry_folder, 0)
        box.pack_start(bar, False, False, 0)

        second = Gtk.Box(spacing=6)
        self.label_status = Gtk.Label(xalign=0)
        self.label_status.set_ellipsize(3)
        self.label_status.set_hexpand(True)
        btn_3d = Gtk.Button(label="Show trajectory in 3D")
        btn_3d.set_tooltip_text("Import the trajectory of the run as an object, to watch it in the 3D view")
        btn_3d.connect("clicked", self._on_show_3d)
        btn_export = Gtk.Button(label="Export figures")
        btn_export.set_tooltip_text("Write every plot as a PNG into the run folder, analysis/figures")
        btn_export.connect("clicked", self._on_export)
        second.pack_start(self.label_status, True, True, 0)
        second.pack_start(btn_3d, False, False, 0)
        second.pack_start(btn_export, False, False, 0)
        box.pack_start(second, False, False, 0)

        self.notebook = Gtk.Notebook()
        self.page_overview = self._scrolled_grid()
        self.page_convergence = self._scrolled_grid()
        self.page_trajectory = self._trajectory_page()
        self.page_replicas = self._replicas_page()
        self.page_summary = self._summary_page()
        for title, page in (("Overview", self.page_overview), ("Convergence", self.page_convergence),
                            ("Trajectory", self.page_trajectory), ("Replicas", self.page_replicas),
                            ("Summary", self.page_summary)):
            self.notebook.append_page(page, Gtk.Label(label=title))
        box.pack_start(self.notebook, True, True, 0)
        self.window.show_all()

    def _scrolled_grid(self):
        scroll = Gtk.ScrolledWindow()
        grid = Gtk.Grid(column_spacing=8, row_spacing=8, column_homogeneous=True)
        scroll.add(grid)
        scroll.grid = grid
        return scroll

    def _trajectory_page(self):
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        scroll = self._scrolled_grid()
        page.pack_start(scroll, True, True, 0)
        self.frame_label = Gtk.Label(xalign=0)
        self.frame_label.set_text("No trajectory loaded.")
        self.frame_slider = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 1, 1)
        self.frame_slider.set_digits(0)
        self.frame_slider.set_draw_value(False)
        self.frame_slider.set_sensitive(False)
        self.frame_slider.connect("value-changed", self._on_frame_changed)
        page.pack_start(self.frame_slider, False, False, 0)
        page.pack_start(self.frame_label, False, False, 0)
        page.grid = scroll.grid
        self.page_trajectory_scroll = scroll
        return page

    def _replicas_page(self):
        scroll = self._scrolled_grid()
        return scroll

    def _summary_page(self):
        scroll = Gtk.ScrolledWindow()
        self.summary_view = Gtk.TextView()
        self.summary_view.set_editable(False)
        self.summary_view.set_cursor_visible(False)
        self.summary_view.set_left_margin(12)
        self.summary_view.set_right_margin(12)
        self.summary_view.set_top_margin(8)
        self.summary_view.set_monospace(True)
        scroll.add(self.summary_view)
        return scroll

    # ------------------------------------------------------------------ plots
    def _plot(self, name, width_request=-1, height_request=300):
        plot = AnalysisPlot()
        plot.set_size_request(width_request, height_request)
        self.plots[name] = plot
        return plot

    def _place(self, grid, plot, col, row, width=1):
        grid.attach(plot, col, row, width, 1)

    def _clear_pages(self):
        self.plots = {}
        for page in (self.page_overview, self.page_convergence, self.page_replicas):
            for child in page.grid.get_children():
                page.grid.remove(child)
        grid = self.page_trajectory_scroll.grid
        for child in grid.get_children():
            grid.remove(child)

    # ------------------------------------------------------------------ actions
    def _on_browse(self, *_):
        dialog = Gtk.FileChooserDialog(title="Metadynamics run folder", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        if dialog.run() == Gtk.ResponseType.OK:
            self.entry_folder.set_text(dialog.get_filename())
        dialog.destroy()

    def _on_add_replica(self, *_):
        dialog = Gtk.FileChooserDialog(title="Replica: metadynamics run folder", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
        if dialog.run() == Gtk.ResponseType.OK:
            self.folders.append(dialog.get_filename())
            self.label_status.set_text("Replicas: %d run(s). Press Analyse to update." % (len(self.folders) - 1))
        dialog.destroy()

    def _on_clear_replicas(self, *_):
        self.folders = self.folders[:1]
        self.label_status.set_text("Replicas cleared.")

    def _on_analyse(self, *_):
        folder = self.entry_folder.get_text().strip()
        if not folder:
            self._error("Give the folder of a metadynamics run (Browse...).")
            return
        folders = [folder] + [f for f in self.folders[1:] if f != folder]
        self.folders = folders
        try:
            self.run = ma.load_run(folder)
            self.others = [ma.load_run(f) for f in folders[1:]]
            self.conv = ma.convergence(self.run)
            self.traj = None
            if self._active_system() is not None:
                try:
                    self.traj = ma.trajectory_data(self.run, self._active_system())
                except (OSError, ValueError) as exc:
                    self.label_status.set_text("No trajectory: %s" % exc)
            self.summary = ma.summary(self.run, traj=self.traj, conv=self.conv)
        except (OSError, ValueError) as exc:
            self._error(str(exc))
            return
        self._clear_pages()
        self._fill_overview()
        self._fill_convergence()
        self._fill_trajectory()
        self._fill_replicas()
        self._fill_summary()
        self.label_status.set_text("%s: %d hills, %.1f ps%s" % (
            self.run.cv, len(self.run.hills), self.run.steps * self.run.dt,
            ("; %d frames" % len(self.traj["step"])) if self.traj is not None else "; no trajectory read"))
        self.window.show_all()

    def _active_system(self):
        try:
            return self.main.p_session.psystem[self.main.p_session.active_id]
        except Exception:
            return None

    def _on_export(self, *_):
        if self.run is None:
            self._error("Analyse a run first.")
            return
        out = os.path.join(self.run.folder, "analysis", "figures")
        os.makedirs(out, exist_ok=True)
        n = 0
        for name, plot in self.plots.items():
            if plot.data is None:
                continue
            plot.export(os.path.join(out, name + ".png"))
            n += 1
        self.label_status.set_text("Exported %d figures to %s" % (n, out))

    def _on_show_3d(self, *_):
        if self.run is None:
            self._error("Analyse a run first.")
            return
        system_id = self.main.p_session.active_id
        parameters = {"system_id": system_id, "data_path": self.run.info["trajectory"], "data_type": "pklfolder",
                      "new_vobj_name": "{} metadynamics trajectory".format(self.run.cv), "vobject_id": None,
                      "vobject": None, "logfile": None, "isAppend": False, "first": None, "last": None,
                      "stride": None}
        try:
            self.main.p_session.import_data(parameters)
        except Exception as exc:
            self._error("Could not import the trajectory: %s" % exc)
            return
        vobject = parameters.get("vobject")
        if vobject is None:
            self._error("The trajectory was not imported (see the events).")
            return
        self.vobject_index = vobject.index
        self.label_status.set_text("Trajectory imported as object %s (%d frames). The frame slider follows the 3D view."
                                   % (vobject.index, len(vobject.frames)))
        self._set_frame(self.frame)

    def _on_frame_changed(self, slider):
        self.frame = int(slider.get_value())
        self._update_frame_markers()
        self._set_frame(self.frame)

    def _set_frame(self, frame):
        if self.vobject_index is None:
            return
        try:
            from automation.api import AutomationAPI
            AutomationAPI(self.main).set_frame(frame)
        except Exception:
            pass

    def _error(self, text):
        dialog = Gtk.MessageDialog(transient_for=self.window, modal=True, message_type=Gtk.MessageType.ERROR,
                                   buttons=Gtk.ButtonsType.OK, text="Metadynamics Analysis")
        dialog.format_secondary_text(text)
        dialog.run()
        dialog.destroy()

    def _on_destroy(self, *_):
        self.window = None

    # ------------------------------------------------------------------ overview
    def _unit(self):
        return "(%s)" % self.run.unit if self.run.unit else "(dimensionless)"

    def _fill_overview(self):
        run, grid = self.run, self.page_overview.grid
        F = self.conv["profiles"][-1]
        minima = ma.basins(self.conv["grid"], F)
        p = self._plot("fes_final")
        p.set_lines([{"x": self.conv["grid"], "y": F, "label": "free energy", "color": BLUE, "style": "line"}],
                    xlabel="%s %s" % (run.cv, self._unit()), ylabel="free energy (kJ/mol)",
                    title="Free energy at the end of the run")
        p.set_markers([(m["x"], m["F"]) for m in minima[:6]])
        self._place(grid, p, 0, 0)

        p = self._plot("hills_time")
        t = run.times_ps
        p.set_lines([{"x": t, "y": run.hills[:, 1], "label": "hill centre", "color": ORANGE, "style": "points"}],
                    xlabel="time (ps)", ylabel="%s %s" % (run.cv, self._unit()),
                    title="Where the hills were deposited, in time")
        self._place(grid, p, 1, 0)

        p = self._plot("hills_hist")
        values = run.hills[:, 1]
        counts, edges = _hist(values, bins=30)
        centres = 0.5 * (edges[1:] + edges[:-1])
        p.set_lines([{"x": centres, "y": counts, "label": "hills", "color": ORANGE, "style": "bars"}],
                    xlabel="%s %s" % (run.cv, self._unit()), ylabel="hills per bin",
                    title="Histogram of the hill centres")
        self._place(grid, p, 0, 1)

        p = self._plot("occupancy")
        H, ev, et = ma.occupancy(values, t, bins=40, blocks=20)
        matrix = [list(row) for row in H[::-1]]               # . the heatmap draws row 0 at the top
        row_labels = ["%.2f" % v for v in (0.5 * (ev[1:] + ev[:-1]))[::-1]]
        col_labels = ["%.1f" % v for v in 0.5 * (et[1:] + et[:-1])]
        p.set_heatmap(matrix, xlabel="time (ps)", ylabel="%s %s" % (run.cv, self._unit()),
                      title="Occupancy of the variable in time (hills)", value_label="hills",
                      row_labels=row_labels, col_labels=col_labels)
        self._place(grid, p, 1, 1)
        grid.show_all()

    # ------------------------------------------------------------------ convergence
    def _fill_convergence(self):
        conv, grid = self.conv, self.page_convergence.grid
        n = len(conv["fractions"])
        series = []
        for k, (fr, hills, prof) in enumerate(zip(conv["fractions"], conv["hills"], conv["profiles"])):
            series.append({"x": conv["grid"], "y": prof, "label": "%d%% (%d hills)" % (round(100 * fr), hills),
                           "color": palette_color(k / max(n - 1, 1)), "style": "line"})
        p = self._plot("fes_checkpoints", height_request=320)
        p.set_lines(series, xlabel="%s %s" % (self.run.cv, self._unit()), ylabel="free energy (kJ/mol)",
                    title="Free energy rebuilt at 10%, 20%, ... of the run")
        self._place(grid, p, 0, 0)

        p = self._plot("rms_change", height_request=320)
        if conv["rms_change"]:
            xs = conv["fractions"][1:]
            p.set_lines([{"x": [100 * x for x in xs], "y": conv["rms_change"], "label": "RMS change",
                          "color": RED, "style": "points"}],
                        xlabel="time of the run (%)", ylabel="RMS change (kJ/mol)",
                        title="Change of the profile between checkpoints (lower is more converged)",
                        ymin=0.0, hline=1.0)
        else:
            p.set_lines([{"x": [], "y": [], "label": "RMS change", "color": RED, "style": "points"}],
                        title="Change of the profile: needs at least two checkpoints")
        self._place(grid, p, 1, 0)

        p = self._plot("bias_time", height_request=280)
        t = self.run.times_ps
        bias = self.run.hills[:, 2]
        window = max(1, min(25, len(bias) // 10))
        smooth = np.convolve(bias, np.ones(window) / window, mode="same") if len(bias) else bias
        p.set_lines([{"x": t, "y": bias, "label": "bias at the hill", "color": GREY, "style": "line", "width": 1.0},
                     {"x": t, "y": smooth, "label": "moving average (%d hills)" % window, "color": BLUE,
                      "style": "line", "width": 2.2}],
                    xlabel="time (ps)", ylabel="bias (kJ/mol)", title="Bias at each hill, in time")
        self._place(grid, p, 0, 1)

        p = self._plot("height_time", height_request=280)
        p.set_lines([{"x": t, "y": self.run.hills[:, 3], "label": "hill height", "color": GREEN,
                      "style": "line"}],
                    xlabel="time (ps)", ylabel="hill height (kJ/mol)",
                    title="Hill height in time (shrinks in well-tempered runs)", ymin=0.0)
        self._place(grid, p, 1, 1)

        p = self._plot("bias_growth", height_request=280)
        h = self.run.hills
        if len(h) > 1:
            growth = h[:, 2] - h[0, 2]
            p.set_lines([{"x": t, "y": growth, "label": "bias - first bias", "color": ORANGE, "style": "line"}],
                        xlabel="time (ps)", ylabel="bias growth (kJ/mol)", title="Growth of the bias since the start",
                        hline=0.0)
        self._place(grid, p, 0, 2)
        grid.show_all()

    # ------------------------------------------------------------------ trajectory
    def _fill_trajectory(self):
        grid = self.page_trajectory_scroll.grid
        if self.traj is None:
            self.frame_slider.set_sensitive(False)
            self.frame_label.set_text("No trajectory read: analyse with the system of the run loaded.")
            return
        d, run = self.traj, self.run
        n = len(d["step"])
        self.frame_slider.set_range(0, max(n - 1, 0))
        self.frame_slider.set_sensitive(n > 1)
        self.frame = min(self.frame, n - 1)
        self.frame_slider.set_value(self.frame)
        t = d["time"]
        unit = self._unit()
        p = self._plot("traj_cv")
        p.set_lines([{"x": t, "y": d["cv"], "label": run.cv, "color": BLUE, "style": "line"}],
                    xlabel="time (ps)", ylabel="%s %s" % (run.cv, unit), title="Collective variable along the trajectory")
        self._place(grid, p, 0, 0)
        p = self._plot("traj_bias")
        p.set_lines([{"x": t, "y": d["bias"], "label": "bias", "color": ORANGE, "style": "line"}],
                    xlabel="time (ps)", ylabel="bias at the frame (kJ/mol)",
                    title="Bias at each frame (hills deposited before it)", ymin=0.0)
        self._place(grid, p, 1, 0)
        p = self._plot("traj_rmsd")
        p.set_lines([{"x": t, "y": d["rmsd"], "label": "RMSD", "color": GREEN, "style": "line"}],
                    xlabel="time (ps)", ylabel="RMSD (Å)", title="RMSD to the first frame (all atoms, superposed)",
                    ymin=0.0)
        self._place(grid, p, 0, 1)
        p = self._plot("traj_rg")
        p.set_lines([{"x": t, "y": d["rg"], "label": "Rg", "color": GREY, "style": "line"}],
                    xlabel="time (ps)", ylabel="radius of gyration (Å)", title="Radius of gyration (mass weighted)")
        self._place(grid, p, 1, 1)
        p = self._plot("traj_disp", height_request=380)
        disp = d["displacement"]
        matrix = [list(row) for row in disp[::-1]]           # . last atom at the top
        natoms = disp.shape[0]
        p.set_heatmap(matrix, xlabel="time (ps)", ylabel="atom (0-based)",
                      title="Displacement of each atom from the first frame (superposed)",
                      value_label="displacement (Å)", row_labels=[str(i) for i in range(natoms - 1, -1, -1)],
                      col_labels=["%.2f" % v for v in t])
        self._place(grid, p, 0, 2, width=2)
        p = self._plot("traj_scatter")
        p.set_scatter(d["cv"], d["rmsd"], c=t, xlabel="%s %s" % (run.cv, unit), ylabel="RMSD (Å)",
                      title="Structure versus collective variable (colour = time)", clabel="time (ps)")
        self._place(grid, p, 0, 3)
        p = self._plot("traj_frames")
        p.set_lines([{"x": t, "y": d["cv"], "label": run.cv, "color": BLUE, "style": "line"},
                     {"x": t, "y": d["rmsd"], "label": "RMSD", "color": GREEN, "style": "line"}],
                    xlabel="time (ps)", ylabel="CV and RMSD", title="CV and RMSD together")
        self._place(grid, p, 1, 3)
        grid.show_all()
        self._update_frame_markers()

    def _update_frame_markers(self):
        if self.traj is None:
            return
        d, i = self.traj, self.frame
        n = len(d["step"])
        if n == 0:
            return
        i = min(max(i, 0), n - 1)
        t = float(d["time"][i])
        cv, bias, rmsd, rg = float(d["cv"][i]), float(d["bias"][i]), float(d["rmsd"][i]), float(d["rg"][i])
        self.plots["traj_cv"].set_markers([(t, cv)])
        self.plots["traj_bias"].set_markers([(t, bias)])
        self.plots["traj_rmsd"].set_markers([(t, rmsd)])
        self.plots["traj_rg"].set_markers([(t, rg)])
        self.plots["traj_scatter"].set_markers([(cv, rmsd)])
        self.plots["traj_frames"].set_markers([(t, cv), (t, rmsd)])
        self.plots["traj_disp"].set_markers([])
        self.frame_label.set_text("frame %d of %d: step %d, time %.3f ps, %s = %.4f %s, bias %.2f kJ/mol, "
                                  "RMSD %.3f Å, Rg %.3f Å" % (i, n - 1, int(d["step"][i]), t, self.run.cv, cv,
                                                              self.run.unit, bias, rmsd, rg))

    # ------------------------------------------------------------------ replicas
    def _fill_replicas(self):
        grid = self.page_replicas.grid
        runs = [self.run] + list(self.others)
        series = []
        for k, r in enumerate(runs):
            F = ma.free_energy(r)
            series.append({"x": ma.grid_user(r), "y": F,
                           "label": os.path.basename(os.path.normpath(r.folder)),
                           "color": PALETTE[k % len(PALETTE)], "style": "line", "width": 2.2})
        p = self._plot("replicas_fes", height_request=420)
        p.set_lines(series, xlabel="%s %s" % (self.run.cv, self._unit()), ylabel="free energy (kJ/mol)",
                    title="Free energy of each run (the same CV)")
        self._place(grid, p, 0, 0, width=2)
        table = Gtk.TextView()
        table.set_editable(False)
        table.set_monospace(True)
        buf = table.get_buffer()
        lines = ["%-22s %7s %10s %12s %8s %12s" % ("run", "hills", "last bias", "minimum", "minima", "max F"),
                 "-" * 75]
        for r in runs:
            c = ma.convergence(r)
            F = c["profiles"][-1]
            mins = ma.basins(c["grid"], F)
            m0 = mins[0] if mins else {"x": float("nan")}
            hs = ma.hill_statistics(r)
            lines.append("%-22s %7d %10.2f %12.3f %8d %12.2f" % (
                os.path.basename(os.path.normpath(r.folder))[:22], len(r.hills), hs.get("last_bias", float("nan")),
                m0["x"], len(mins), float(np.max(F))))
        lines.append("")
        lines.append("minimum: position of the global minimum (%s); minima: local minima of the final profile;"
                     % self._unit())
        lines.append("max F: highest free energy of the profile (kJ/mol), the sampled range of the run")
        buf.set_text("\n".join(lines))
        scroll = Gtk.ScrolledWindow()
        scroll.set_size_request(-1, 160)
        scroll.add(table)
        self._place(grid, scroll, 0, 1, width=2)
        grid.show_all()

    # ------------------------------------------------------------------ summary
    def _fill_summary(self):
        s = self.summary
        st = s["hill_statistics"]
        lines = [
            "Run: %s" % self.run.folder,
            "Collective variable: %s %s   atoms: %s" % (s["cv"], self._unit(), s["atoms"]),
            "Hill: sigma %s, height %s kJ/mol, pace %s steps%s" % (
                s["sigma"], s["height"], s["pace"],
                (", well-tempered gamma = %s" % s["gamma"]) if s["gamma"] else ", standard"),
            "Run: %d steps (%.2f ps) at %.1f K, %d hills" % (s["steps"], s["time_ps"], s["temperature"], st.get("hills", 0)),
            "",
            "Hills",
            "  last bias: %.2f kJ/mol   bias growth in the last quarter: %.2f kJ/mol" % (
                st.get("last_bias", float("nan")), st.get("bias_growth_last_quarter", float("nan"))),
            "  first / last hill height: %.4f / %.4f kJ/mol" % (
                st.get("first_height", float("nan")), st.get("last_height", float("nan"))),
            "  CV range visited by the hills: %.4f to %.4f %s (mean %.4f, sd %.4f)" % (
                st.get("cv_min", float("nan")), st.get("cv_max", float("nan")), self.run.unit,
                st.get("cv_mean", float("nan")), st.get("cv_std", float("nan"))),
            "  mean CV, first half / second half: %.4f / %.4f" % (
                st.get("cv_mean_first_half", float("nan")), st.get("cv_mean_second_half", float("nan"))),
            "",
            "Free energy at the end of the run",
        ]
        for m in s["minima"][:6]:
            extra = (", barrier to the global minimum %.2f kJ/mol" % m["barrier"]) if len(s["minima"]) > 1 else ""
            lines.append("  minimum at %.4f %s, F = %.2f kJ/mol%s" % (m["x"], self.run.unit, m["F"], extra))
        if "barrier_between_deepest" in s:
            lines.append("  highest point between the two deepest minima: %.2f kJ/mol above the higher one"
                         % s["barrier_between_deepest"])
        lines.append("  RMS change of the last 10%% of the run: %s kJ/mol (%d points in the sampled region)" % (
            "%.3f" % s["convergence_rms_last"] if s["convergence_rms_last"] is not None else "n/a",
            s["convergence_points"]))
        if self.traj is not None:
            tr = s["trajectory"]
            lines += ["", "Trajectory", "  frames: %d" % tr["frames"],
                      "  %s: %.4f to %.4f %s" % (self.run.cv, tr["cv_min"], tr["cv_max"], self.run.unit),
                      "  RMSD up to %.3f Å; radius of gyration %.3f to %.3f Å" % (tr["rmsd_max"], tr["rg_min"], tr["rg_max"])]
        lines += ["", "Verdict"] + ["  - " + v for v in s["verdict"]]
        self.summary_view.get_buffer().set_text("\n".join(lines))


def _hist(values, bins=30):
    import numpy as np
    counts, edges = np.histogram(np.asarray(values, dtype=float), bins=bins)
    return counts.astype(float), edges
