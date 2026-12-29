#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: FENEB analysis window
#
#  Copyright 2022-2025 Fernando Bachega
#  GNU General Public License v3 or later.
#
#  Description:
#      Reads the folder of a FENEB run (feneb_history.jsonl, written by the FENEB
#      window's runs; also the history.json of the tutorial scripts) and shows
#      the convergence of the band, the free-energy profile with autocorrelation-
#      corrected errors and bootstrap intervals, the path geometry and the overlap
#      of neighbouring windows. The numerics are in addOns/pyFENEB/FENEBAnalysis.py.
#
import os

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import Gdk, GLib, GObject, Gtk, Pango

import numpy

from util.analysis_plot import AnalysisPlot
from addOns.pyFENEB import FENEBAnalysis as FA
try:                                               # . convergence criterion (text core); absent in older pyFENEB copies
    from addOns.pyFENEB import FENEBConvergence as FC
except ImportError:
    FC = None
from util.radar_plot import RadarPlot

_UNITS = {"kcal/mol": FA.KCAL, "kJ/mol": 1.0}
_LEVEL = {"ok": ("#2e8b57", "OK"), "warning": ("#d98200", "Check"), "problem": ("#c0392b", "Problem")}
_BLUE, _ORANGE, _GREEN, _GREY = (0.145, 0.490, 0.878), (0.957, 0.447, 0.188), (0.0, 0.722, 0.58), (0.5, 0.5, 0.5)


def result_rows(result):
    """ The per-iteration rows of a FENEBConvergence result (windows ending at each iteration). """
    return result.get("rows", [])


def _label(text, xalign=0.0, markup=False):
    label = Gtk.Label(xalign=xalign)
    (label.set_markup if markup else label.set_text)(text)
    return label


class FENEBAnalysisWindow:
    """ Analysis of one or several FENEB runs. """

    def __init__(self, main=None):
        self.main    = main
        self.home    = getattr(main, "home", None)
        self.Visible = False
        self.runs    = []            # . loaded runs; runs[0] is the one analysed
        self.stats   = None
        self._timer  = None
        self.selected = set()        # . selected images (indices)
        self.folder_path = None      # . folder of runs[0]
        self._syncing = False

    # ------------------------------------------------------------------ window
    def open_window(self, folder=None):
        if self.Visible:
            self.window.present()
            if folder: self.load(folder)
            return
        self.window = Gtk.Window(title="FENEB Analysis")
        self.window.set_default_size(1000, 720)
        self.window.connect("destroy", self._on_destroy)
        self.accel = Gtk.AccelGroup()
        self.window.add_accel_group(self.accel)

        # . the menu bar is the first thing in the window; every action is in a menu (no duplicated toolbar)
        self.check_follow = Gtk.CheckMenuItem(label="Follow a running job")
        self.check_follow.set_tooltip_text("Reload the folder every 10 s while the job runs, and keep the last 20 profiles.")
        self.check_follow.connect("toggled", self._on_follow)

        root = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=0)
        self.window.add(root)

        # . menus
        root.pack_start(self._build_menubar(), False, False, 0)
        body = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        root.pack_start(body, True, True, 0)

        # . tabs
        self.notebook = Gtk.Notebook()
        body.pack_start(self.notebook, True, True, 0)
        self.plot_force, self.plot_disp, self.plot_band = AnalysisPlot(), AnalysisPlot(), AnalysisPlot()
        self.plot_profile, self.plot_barrier = AnalysisPlot(), AnalysisPlot()
        self.plot_steps, self.plot_path = AnalysisPlot(), AnalysisPlot()
        self.plots = { "force": self.plot_force, "displacement": self.plot_disp, "band_length": self.plot_band,
                       "profile": self.plot_profile, "barrier_vs_iteration": self.plot_barrier,
                       "window_spacing": self.plot_steps, "path": self.plot_path }

        self.plot_profile.on_click = lambda info: self._toggle([ info["index"] ])
        self.plot_profile.on_box_select = self._on_profile_box
        self.plot_profile.set_tooltip_text("Click a point to select its image. Shift + drag a rectangle to select "
                                           "the images in it; Ctrl + Shift + drag removes them from the selection.")
        self.plot_path.on_click    = lambda info: self._toggle([ info["index"] ])
        self.plot_steps.on_click   = lambda info: self._toggle([ int(info["index"]), int(info["index"]) + 1 ])
        self.plot_profile.on_right_click = lambda info, event: self._plot_menu(self.plot_profile, info, event, 1)
        self.plot_path.on_right_click    = lambda info, event: self._plot_menu(self.plot_path, info, event, 1)
        self.plot_steps.on_right_click   = lambda info, event: self._plot_menu(self.plot_steps, info, event, 2)
        self.plot_barrier.on_right_click = lambda info, event: self._plot_menu(self.plot_barrier, info, event, 0)
        self.plot_force.on_right_click   = lambda info, event: self._plot_menu(self.plot_force, info, event, 0)
        self.plot_disp.on_right_click    = lambda info, event: self._plot_menu(self.plot_disp, info, event, 0)
        self.plot_band.on_right_click    = lambda info, event: self._plot_menu(self.plot_band, info, event, 0)

        self.text_summary = Gtk.TextView(editable=False, monospace=True)
        self.text_summary.set_left_margin(8)
        self.box_diagnostics = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=3, margin=8)
        summary = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        summary.pack_start(self.box_diagnostics, False, False, 0)
        scroll = Gtk.ScrolledWindow(); scroll.add(self.text_summary)
        summary.pack_start(scroll, True, True, 0)
        self._add_tab("Summary", summary)
        self._add_tab("Convergence", self._grid([self.plot_force, self.plot_disp, self.plot_band]))
        self._add_tab("Criterion", self._criterion_page())
        self._add_tab("Profile", self._profile_page())
        self._add_tab("Path", self._grid([self.plot_steps, self.plot_path]))
        self.store = Gtk.ListStore(int, float, float, float, float, float, float, float, float)
        tree = self.tree = Gtk.TreeView(model=self.store)
        tree.get_selection().set_mode(Gtk.SelectionMode.MULTIPLE)
        tree.get_selection().connect("changed", self._on_table_selection)
        self.table_columns = ["Image", "s", "A", "SE", "Low 95%", "High 95%", "Step to next", "Overlap (width)", "Force"]
        for k, title in enumerate(self.table_columns):
            renderer = Gtk.CellRendererText(xalign=1.0)
            column = Gtk.TreeViewColumn(title, renderer)
            column.set_cell_data_func(renderer, self._format_cell, k)
            column.set_resizable(True)
            tree.append_column(column)
        scroll = Gtk.ScrolledWindow(); scroll.add(tree)
        self.page_images = self._add_tab("Images", scroll)
        self.store_runs = Gtk.ListStore(str, int, float, float, float, float)
        tree_runs = Gtk.TreeView(model=self.store_runs)
        for k, title in enumerate(["Run", "Iterations", "Barrier", "SE", "End-point diff.", "Last force"]):
            renderer = Gtk.CellRendererText(xalign=0.0 if k == 0 else 1.0)
            column = Gtk.TreeViewColumn(title, renderer)
            column.set_cell_data_func(renderer, self._format_run_cell, k)
            column.set_resizable(True)
            tree_runs.append_column(column)
        self.label_compare = _label("")
        self.label_compare.set_line_wrap(True)           # . a long message wraps: it must not widen the window
        self.label_compare.set_max_width_chars(70)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=8)
        scroll = Gtk.ScrolledWindow(); scroll.add(tree_runs)
        box.pack_start(scroll, True, True, 0); box.pack_start(self.label_compare, False, False, 0)
        self._add_tab("Compare", box)

        # . status bar: what is loaded, and which images are selected
        status = Gtk.Box(spacing=12)
        self.label_status = _label("Open a FENEB run folder (Ctrl+O).")
        self._limit_label(self.label_status, chars=60)
        status.pack_start(self.label_status, True, True, 0)
        self.label_selection = _label("")
        self._limit_label(self.label_selection)
        status.pack_end(self.label_selection, False, False, 0)
        body.pack_start(status, False, False, 0)

        # . import dialog (its widgets are created once, shown on demand)
        self._build_import_dialog()

        self.Visible = True
        self.window.show_all()
        self.import_dialog.hide()
        if folder:
            self.load(folder)

    @staticmethod
    def _limit_label(label, chars=48):
        """ A long list of selected images is cut with "..." (the full list is in the tooltip):
            the label must never make the window grow. """
        label.set_ellipsize(Pango.EllipsizeMode.END)
        label.set_max_width_chars(chars)
        label.set_width_chars(min(chars, 20))
        label.set_line_wrap(False)

    def _build_menubar(self):
        bar = Gtk.MenuBar()

        def item(menu, label, handler, accel=None, check=False):
            entry = Gtk.CheckMenuItem(label=label) if check else Gtk.MenuItem(label=label)
            if handler is not None: entry.connect("activate", handler)
            if accel:
                key, mods = accel
                entry.add_accelerator("activate", self.accel, Gdk.keyval_from_name(key), mods, Gtk.AccelFlags.VISIBLE)
            menu.append(entry)
            return entry

        def submenu(title, items):
            top = Gtk.MenuItem(label=title)
            menu = Gtk.Menu()
            top.set_submenu(menu)
            bar.append(top)
            for entry in items:
                if entry is None: menu.append(Gtk.SeparatorMenuItem())
                else: entry(menu)
            return menu

        ctrl = Gdk.ModifierType.CONTROL_MASK
        submenu("File", [
            lambda m: item(m, "Open run folder...", self._on_browse, ("o", ctrl)),
            lambda m: item(m, "Add run to compare...", self._on_add_run),
            None,
            lambda m: item(m, "Export report...", self._on_export_report),
            lambda m: item(m, "Export profile (CSV)...", self._on_export_csv),
            lambda m: item(m, "Export convergence analysis...", self._on_export_criterion),
            lambda m: item(m, "Export images...", self._on_export_images)])
        view = submenu("View", [
            lambda m: m.append(self.check_follow),
            None])
        # . the energy unit: a radio group
        unit_menu_item = Gtk.MenuItem(label="Energy unit")
        unit_menu = Gtk.Menu(); unit_menu_item.set_submenu(unit_menu)
        self._unit = "kcal/mol"
        group = None
        self._unit_items = {}
        for unit in _UNITS:
            radio = Gtk.RadioMenuItem(group=group, label=unit)
            group = radio
            radio.set_active(unit == self._unit)
            radio.connect("toggled", self._on_unit_toggled, unit)
            unit_menu.append(radio)
            self._unit_items[unit] = radio
        view.append(unit_menu_item)
        view.show_all()
        unit_menu_item.set_submenu(unit_menu)
        unit_menu_item.show_all()
        submenu("Analysis", [
            lambda m: item(m, "Last 20 iterations", self._on_last20),
            lambda m: item(m, "Suggest start iteration", self._on_suggest),
            None,
            lambda m: item(m, "Select all images", self._on_select_all),
            lambda m: item(m, "Clear selection", self._on_clear_selection),
            None,
            lambda m: item(m, "Import structures...", lambda *_: self._show_import_dialog(), ("i", ctrl))])
        bar.show_all()
        return bar

    def _on_unit_toggled(self, radio, unit):
        if radio.get_active() and self._unit != unit:
            self._unit = unit
            self.refresh()

    def _profile_page(self):
        """ The Profile tab: the averaging window on top, then the profile and the barrier plots. """
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        bar = Gtk.Box(spacing=8, margin_start=6, margin_top=6)
        bar.pack_start(_label("Average profiles from iteration"), False, False, 0)
        self.spin_first = Gtk.SpinButton.new_with_range(0, 100000, 1)
        self.spin_last  = Gtk.SpinButton.new_with_range(0, 100000, 1)
        for spin in (self.spin_first, self.spin_last):
            spin.set_tooltip_text("Profiles of the iterations in this range are averaged. Use only the stationary part "
                                  "of the run: leave the first iterations (the band is still relaxing) out. "
                                  "Default: the last 20 profiles.")
            spin.connect("value-changed", self._on_window_changed)
        bar.pack_start(self.spin_first, False, False, 0)
        bar.pack_start(_label("to"), False, False, 0)
        bar.pack_start(self.spin_last, False, False, 0)
        last20 = Gtk.Button(label="Last 20"); last20.connect("clicked", self._on_last20)
        auto   = Gtk.Button(label="Suggest start")
        auto.set_tooltip_text("Earliest iteration from which the barrier shows no trend beyond its statistical error.")
        auto.connect("clicked", self._on_suggest)
        bar.pack_start(last20, False, False, 0); bar.pack_start(auto, False, False, 0)
        box.pack_start(bar, False, False, 0)
        box.pack_start(self._grid([self.plot_profile, self.plot_barrier]), True, True, 0)
        return box

    # ------------------------------------------------------------------ convergence criterion (FENEBConvergence)
    def _criterion_page(self):
        """ The Criterion tab: preset and window on top; radar of every condition (value / threshold) beside the
        table of tests and prerequisites; below, the worst condition along the run. """
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin=6)
        bar = Gtk.Box(spacing=8)
        bar.pack_start(_label("Preset"), False, False, 0)
        self.combo_preset = Gtk.ComboBoxText()
        for key in self._preset_names(): self.combo_preset.append(key, key)
        self.combo_preset.set_active_id("standard")
        self.combo_preset.connect("changed", self._on_preset_changed)
        bar.pack_start(self.combo_preset, False, False, 0)
        # . custom preset: window and limits of the stopping rule (sensitive only with "custom")
        self.custom_box = Gtk.Box(spacing=4)
        self.custom_spins = {}
        for key, text, lo, hi, step, digits, tip in (
                ("window", "W", 5, 200, 1, 0, "Window: number of iterations the rule looks at."),
                ("rMax", "R", 0, 10, 0.1, 2, "C1 limit on R = SD / s_d (0 = C1 off)."),
                ("driftMax", "drift", 0.05, 10, 0.05, 2, "C2 limit on |drift|, kcal/mol per 10 iterations."),
                ("epsMax", "eps", 0.05, 10, 0.05, 2, "C3 limit on the uncertainty of the mean, kcal/mol.")):
            self.custom_box.pack_start(_label(text), False, False, 0)
            spin = Gtk.SpinButton.new_with_range(lo, hi, step); spin.set_digits(digits)
            default = FC.PRESETS["standard"][key] if FC is not None else 0
            spin.set_value(default if default is not None else 0); spin.set_tooltip_text(tip)
            spin.connect("value-changed", lambda *_: self.runs and self._criterion(self.runs[0]))
            self.custom_spins[key] = spin
            self.custom_box.pack_start(spin, False, False, 0)
        self.custom_box.pack_start(_label("(custom preset only)"), False, False, 0)
        bar.pack_start(_label("Window ending at iteration"), False, False, 0)
        self.spin_crit = Gtk.SpinButton.new_with_range(-1, 100000, 1)
        self.spin_crit.set_value(-1)
        self.spin_crit.set_tooltip_text("-1 = the last iteration. The radar and the table show the window of W iterations "
                                        "that ends here.")
        self.spin_crit.connect("value-changed", lambda *_: self.runs and self._criterion(self.runs[0]))
        bar.pack_start(self.spin_crit, False, False, 0)
        box.pack_start(bar, False, False, 0)
        box.pack_start(self.custom_box, False, False, 0)
        self.label_crit = _label("", markup=True)
        self.label_crit.set_line_wrap(True)
        box.pack_start(self.label_crit, False, False, 0)
        self.label_preset = _label("")                 # . what the selected preset does
        self.label_preset.set_line_wrap(True)
        self.label_preset.get_style_context().add_class("dim-label")
        box.pack_start(self.label_preset, False, False, 0)
        self._on_preset_changed(None)
        paned = Gtk.Box(spacing=8)
        self.radar = RadarPlot()
        paned.pack_start(self.radar, True, True, 0)
        right = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        right.set_size_request(430, -1)
        # . columns: test, quantity, value, limit, result, result colour, tooltip (markup)
        self.store_crit = Gtk.ListStore(str, str, str, str, str, str, str)
        tree = Gtk.TreeView(model=self.store_crit)
        tree.set_tooltip_column(6)
        headers = [("Test", "C1-C3: the stopping rule (all must pass, for the barrier and for dA).\n"
                            "Q1-Q5, C1p: quality checks (end points, sampling, TS resolution, spacing, path, profile noise); "
                            "their limits are in kT and thermal widths, so they adapt to the system. A failure means the "
                            "value may be stable but biased.\nQ2, C1p, N: information (noise source, images still moving, iterations needed for the precision).\n"
                            "P1-P2: configuration (alignment, production).\nHover a row for its definition."),
                   ("Quantity", "barrier: max of the profile - A(image 0).\ndA: A(last image) - A(image 0).\n"
                                "quality: a property of the band in the window shown.\nprotocol: a setting of the run."),
                   ("Value", "Value in the window shown: C2, C3 in kcal/mol; R dimensionless; Q checks in the unit of "
                             "their limit (kT, thermal widths sigma, degrees, images or a ratio); P2 in ps."),
                   ("Limit", "Threshold of the selected preset (C1-C3) or of the limits file (Q). Everything passes at or "
                             "below it, except P2, which passes at or above it."),
                   ("Result", "pass / FAIL; n/a when the run does not record the information.")]
        for k, (title, tip) in enumerate(headers):
            renderer = Gtk.CellRendererText(xalign=0.0 if k in (0, 1, 4) else 1.0)
            column = Gtk.TreeViewColumn(None, renderer, text=k)
            header = _label(title); header.set_tooltip_text(tip); header.show()
            column.set_widget(header)
            if k == 4: column.add_attribute(renderer, "foreground", 5)
            column.set_resizable(True)
            tree.append_column(column)
        scroll = Gtk.ScrolledWindow(); scroll.add(tree); scroll.set_min_content_height(220)
        right.pack_start(scroll, True, True, 0)
        self.label_crit_result = _label("")
        self.label_crit_result.set_line_wrap(True); self.label_crit_result.set_selectable(True)
        right.pack_start(self.label_crit_result, False, False, 0)
        paned.pack_start(right, False, True, 0)
        box.pack_start(paned, True, True, 0)
        self.plot_crit = AnalysisPlot()
        self.plot_crit.set_size_request(300, 170)
        self.plot_crit.set_tooltip_text("Worst condition (largest value / limit among the conditions of the preset) of the "
                                        "window ending at each iteration. The run is converged where the line is at or below 1.")
        box.pack_start(self.plot_crit, False, True, 0)
        self.plots["criterion"] = self.plot_crit
        self.crit_result = None
        return box

    @staticmethod
    def _tip(definition, now):
        """ Tooltip markup of a criterion row: the definition, then the values of this run. """
        return "{}\n\n<b>{}</b>".format(GLib.markup_escape_text(definition), GLib.markup_escape_text(now))

    @staticmethod
    def _preset_names():
        """ The presets of FENEBConvergence (built-in ones first, then those of the limits file), "custom" last. """
        if FC is None: return ["standard"]
        first = ["standard", "simplified", "exploratory", "reference"]
        return first + sorted(k for k in FC.PRESETS if k not in first and k != "custom") + ["custom"]

    def _on_preset_changed(self, _combo):
        """ Describe the selected preset (line under the bar) and list them all in the tooltip. """
        if FC is None: return
        active = self.combo_preset.get_active_id() or "standard"
        self.custom_box.set_sensitive(active == "custom")
        description = FC.PRESET_DESCRIPTIONS.get(active, (active, active))
        calibration = "\nLimits: {}{}".format(FC.CALIBRATION, "" if not FC.LIMITS_SOURCE else " ({})".format(FC.LIMITS_SOURCE))
        self.label_preset.set_text("{}: {}{}".format(active, description[1], calibration))
        lines = []
        for key in self._preset_names():
            text = GLib.markup_escape_text("{}: {}".format(key, FC.PRESET_DESCRIPTIONS.get(key, (key,))[0]))
            lines.append("<b>{}</b>".format(text) if key == active else text)
        self.combo_preset.set_tooltip_markup("Criterion preset (the selected one in bold):\n\n" + "\n\n".join(lines))
        if _combo is not None and self.runs: self._criterion(self.runs[0])

    def _criterion(self, run):
        self.store_crit.clear(); self.crit_result = None
        if FC is None:
            self.label_crit.set_text("FENEBConvergence is not available in this pyFENEB copy."); self.radar.clear(); return
        if not run.hasProfiles:
            self.label_crit.set_text("The run has no free-energy profiles."); self.radar.clear(); return
        preset = self.combo_preset.get_active_id() or "standard"
        at, wanted = None, int(self.spin_crit.get_value())
        if wanted >= 0:
            iterations = list(run.ProfileMatrix()[0])
            at = iterations.index(wanted) if wanted in iterations else None
        overrides = {}
        if preset == "custom":
            overrides = {key: spin.get_value() for key, spin in self.custom_spins.items()}
            overrides["window"] = int(overrides["window"])
            if overrides["rMax"] <= 0: overrides["rMax"] = None
        result = self.crit_result = FC.Evaluate(run, preset, at=at, **overrides)
        cfg = result["settings"]
        def define(key):                         # . the definition with the limits of this preset
            text = FC.TEST_DESCRIPTIONS.get(key, key)
            limits = [("rMax", cfg.get("rMax"), "{:g}"), ("driftMax", cfg.get("driftMax"), "{:g} kcal/mol"),
                      ("epsMax", cfg.get("epsMax"), "{:g} kcal/mol")]
            for name, value, fmt in limits:
                text = text.replace(name, "(not used in this preset)" if value is None else fmt.format(value))
            for name, value in cfg["quality"].items():
                text = text.replace("{" + name + "}", "{:g}".format(value))
            return text
        word = {"converged": ("#2e8b57", "CONVERGED"), "converged earlier": ("#d98200", "MET EARLIER, FAILS NOW"),
                "not converged": ("#c0392b", "NOT CONVERGED"), "insufficient": ("#d98200", "TOO SHORT")}[result["status"]]
        self.label_crit.set_markup('<span foreground="{}"><b>{}</b></span>  {}'.format(word[0], word[1], GLib.markup_escape_text(result["message"])))
        green, red, grey = "#2e8b57", "#c0392b", "#888888"
        cur = result.get("current")
        if cur is None:
            self.radar.set_axes([], ""); self.plot_crit.clear(); self.label_crit_result.set_text("")
        else:
            W = result["settings"]["window"]
            first = result["iterations"][cur["index"] - W + 1]
            self.radar.set_axes(result["radar"], "Window {}-{} ({} preset)".format(first, cur["iteration"], preset))
            for key, name in (("barrier", "barrier"), ("dA", "dA")):
                st = cur[key]
                for test, value, limit, ok in cur[key + "Checks"]:
                    now = ("{} = {:.3f} (limit {:g}): {}.\nWindow of {}: mean {:.2f}, SD {:.2f}, s_d {:.2f}, R {:.2f}, "
                           "drift {:+.2f}, eps {:.2f} kcal/mol.").format(
                        {"C1": "R", "C2": "|drift|", "C3": "eps"}[test], value, limit, "passes" if ok else "fails",
                        name, st["mean"], st["sd"], st["s_d"], st["R"], st["drift"], st["eps"])
                    self.store_crit.append([{"C1": "C1  R", "C2": "C2  |drift|", "C3": "C3  eps"}[test], name, "{:.3f}".format(value),
                                            "<= {:g}".format(limit), "pass" if ok else "FAIL", green if ok else red,
                                            self._tip(define(test), now)])
            b, a = cur["barrier"], cur["dA"]
            text = "Current window: barrier {:.2f} +- {:.2f}, dA {:.2f} +- {:.2f} kcal/mol.".format(b["mean"], b["eps"], a["mean"], a["eps"])
            if result["stop"] is not None:
                sb, sa = result["stop"]["barrier"], result["stop"]["dA"]
                text += "\nStop (iteration {}): barrier {:.2f} +- {:.2f}, dA {:.2f} +- {:.2f} kcal/mol.".format(
                    result["stop"]["iteration"], sb["mean"], sb["eps"], sa["mean"], sa["eps"])
            text += "\n" + result["diagnostics"]["text"] + "."
            self.label_crit_result.set_text(text)
            rows = [r for r in result_rows(result)]
            x = [r["iteration"] for r in rows]
            worst = [max(v / l for k in ("barrier", "dA") for _t, v, l, _o in r[k + "Checks"]) for r in rows]
            self.plot_crit.set_lines([{"label": "worst condition / limit", "x": numpy.array(x), "y": numpy.array(worst), "color": _BLUE}],
                                     "Iteration (end of window)", "Value / limit", "Criterion along the run", ymin=0.0, hline=1.0)
        sc = result["scale"]
        units = "kT = {:.3f} kcal/mol at {:g} K; sigma = {} (thermal width for k = {})".format(
            sc["kT"], sc["temperature"], "n/a" if sc["sigmaMean"] is None else "{:.4f}".format(sc["sigmaMean"]),
            "n/a" if sc["forceConstant"] is None else "{:g}".format(sc["forceConstant"]))
        for q in result.get("quality", []):
            ok = q["passed"]
            value = "" if q["value"] is None else ("{:.0f}".format(q["value"]) if q["name"] == "N" else "{:.3g}".format(q["value"]))
            limit = "" if q["threshold"] is None else "<= {:g} {}".format(q["threshold"], q["unit"]).strip()
            if q["name"] == "C1p" and value: value = "{:.0%}".format(q["value"])
            self.store_crit.append([q["name"] + "  " + q["label"], "quality", value, limit,
                                    "info" if q.get("info") else {True: "pass", False: "FAIL", None: "n/a"}[ok],
                                    {True: green, False: red, None: grey}[ok],
                                    self._tip(define(q["name"]), "This run: " + q["text"] + ".\nNatural units: " + units + ".")])
        for p in result["prerequisites"]:
            ok = p["passed"]
            self.store_crit.append([p["name"] + "  " + p["label"], "protocol", "" if p.get("value") is None or isinstance(p["value"], list) else
                                    ("{:.2f}".format(p["value"]) if not isinstance(p["value"], bool) else ("on" if p["value"] else "off")),
                                    "" if p.get("threshold") is None else "{:g}".format(p["threshold"]),
                                    {True: "pass", False: "FAIL", None: "n/a"}[ok], {True: green, False: red, None: grey}[ok],
                                    self._tip(define(p["name"]), "This run: " + p["text"] + ".")])

    def _on_export_criterion(self, *_):
        if not self.runs or FC is None or self.crit_result is None: return
        dialog = Gtk.FileChooserDialog(title="Folder for the convergence analysis", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Save", Gtk.ResponseType.OK)
        if self.folder_path and os.path.isdir(self.folder_path): dialog.set_current_folder(self.folder_path)
        if dialog.run() == Gtk.ResponseType.OK:
            folder = dialog.get_filename()
            try:
                paths = FC.WriteFiles(self.crit_result, folder)
                if self.crit_result.get("radar"):
                    self.radar.save_png(os.path.join(folder, "convergence_radar.png"))
                self.label_status.set_text("Convergence analysis written to {} ({} files).".format(folder, len(paths) + 1))
            except Exception as error:
                self._error("Could not write the analysis: {}".format(error))
        dialog.destroy()

    def _build_import_dialog(self):
        """ "Import structures": the source, the stride, the system and the name, with its own button. """
        self.import_dialog = Gtk.Dialog(title="Import structures as an EasyHybrid object", transient_for=self.window)
        self.import_dialog.set_default_size(640, 0)
        self.import_dialog.connect("delete-event", lambda d, _e: d.hide() or True)
        self.import_dialog.connect("response", lambda d, _r: d.hide())
        self.import_dialog.add_button("Close", Gtk.ResponseType.CLOSE)
        content = self.import_dialog.get_content_area()
        content.set_spacing(8); content.set_margin_start(12); content.set_margin_end(12)
        content.set_margin_top(10); content.set_margin_bottom(6)
        self.label_import_selection = _label("")
        self._limit_label(self.label_import_selection)
        content.pack_start(self.label_import_selection, False, False, 0)
        row = Gtk.Box(spacing=8)
        row.pack_start(_label("Source:"), False, False, 0)
        self.combo_source = Gtk.ComboBoxText()
        self._sources = [ ("band", "Band: one structure per image (the path)"),
                          ("window", "Sampling trajectory of each image"),
                          ("windows_last", "Last sampled structure of each image") ]
        for _key, text in self._sources: self.combo_source.append_text(text)
        self.combo_source.set_active(0)
        self.combo_source.set_tooltip_text("Band: the geometry of every selected image after the last iteration, as a path "
                                           "(like an NEB). Sampling trajectory: the frames of the last restrained MD of each image.")
        self.combo_source.connect("changed", lambda *_: self._update_import_state())
        row.pack_start(self.combo_source, True, True, 0)
        content.pack_start(row, False, False, 0)
        row = Gtk.Box(spacing=8)
        row.pack_start(_label("Frame stride:"), False, False, 0)
        self.spin_stride = Gtk.SpinButton.new_with_range(1, 1000, 1)
        self.spin_stride.set_tooltip_text("Frame stride for the sampling trajectories (they have one frame every ptGeo frequency steps).")
        row.pack_start(self.spin_stride, False, False, 0)
        row.pack_start(_label("(sampling trajectories only)"), False, False, 0)
        content.pack_start(row, False, False, 0)
        row = Gtk.Box(spacing=8)
        row.pack_start(_label("System:"), False, False, 0)
        self.combo_system = Gtk.ComboBoxText()
        self.combo_system.set_tooltip_text("EasyHybrid system whose topology the structures belong to (same atoms as the FENEB run).")
        row.pack_start(self.combo_system, True, True, 0)
        content.pack_start(row, False, False, 0)
        row = Gtk.Box(spacing=8)
        row.pack_start(_label("Name:"), False, False, 0)
        self.entry_object_name = Gtk.Entry(hexpand=True)
        row.pack_start(self.entry_object_name, True, True, 0)
        content.pack_start(row, False, False, 0)
        self.button_import = Gtk.Button(label="Import as object")
        self.button_import.connect("clicked", self._on_import)
        self.import_dialog.get_action_area().pack_end(self.button_import, False, False, 0)
        self._fill_systems()
        content.show_all()

    def _show_import_dialog(self):
        if not self.Visible: return
        self._fill_systems()
        self._update_import_state()
        self.import_dialog.show_all()
        self.import_dialog.present()

    def _add_tab(self, title, widget):
        return self.notebook.append_page(widget, Gtk.Label(label=title))

    @staticmethod
    def _grid(plots):
        grid = Gtk.Grid(column_homogeneous=True, row_homogeneous=True, column_spacing=6, row_spacing=6, margin=6)
        for k, plot in enumerate(plots):
            plot.set_size_request(300, 240)
            grid.attach(plot, k % 2, k // 2, 1, 1)
        return grid

    def _on_destroy(self, *_):
        self.Visible = False
        self._stop_timer()

    # ------------------------------------------------------------------ loading
    def _on_browse(self, _button):
        dialog = Gtk.FileChooserDialog(title="FENEB run folder", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Select", Gtk.ResponseType.OK)
        if dialog.run() == Gtk.ResponseType.OK:
            self.folder_path = dialog.get_filename()
            self.load(dialog.get_filename())
        dialog.destroy()

    def _on_add_run(self, _button):
        dialog = Gtk.FileChooserDialog(title="Run to compare (folder)", transient_for=self.window,
                                       action=Gtk.FileChooserAction.SELECT_FOLDER)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Add", Gtk.ResponseType.OK)
        if dialog.run() == Gtk.ResponseType.OK:
            try:
                self.runs.append(FA.LoadRun(dialog.get_filename()))
                self.refresh()
            except Exception as error:
                self._error(str(error))
        dialog.destroy()

    def load(self, path, keep_window=False):
        path = os.path.expanduser(path.strip())
        try:
            run = FA.LoadRun(path)
        except Exception as error:
            self._error("Could not read {}: {}".format(path, error)); return
        if len(run) == 0:
            self._error("The run has no iterations yet."); return
        if os.path.isdir(path): run.name = os.path.basename(os.path.normpath(path)) or path
        self.runs = [run] + self.runs[1:] if self.runs else [run]
        self.folder_path = path
        if self.Visible: self.window.set_title("FENEB Analysis - {}".format(os.path.basename(os.path.normpath(path))))
        first, last = FA.DefaultWindow(run)
        iterations = run.iterations
        for spin in (self.spin_first, self.spin_last):
            spin.set_range(int(iterations[0]), int(iterations[-1]))
        if not keep_window or self.spin_last.get_value() < iterations[-1]:
            self._set_window(first, last)
        self.refresh()

    def _set_window(self, first, last):
        self._block = True
        if first is not None: self.spin_first.set_value(first)
        if last is not None:  self.spin_last.set_value(last)
        self._block = False

    def _on_window_changed(self, *_):
        if not getattr(self, "_block", False): self.refresh()

    def _on_last20(self, *_):
        if self.runs:
            self._set_window(*FA.DefaultWindow(self.runs[0])); self.refresh()

    def _on_suggest(self, *_):
        if not self.runs: return
        start, found = FA.SuggestAveragingWindow(self.runs[0])
        self._set_window(start, int(self.runs[0].iterations[-1]))
        self.refresh()
        self.label_status.set_text("Suggested start: iteration {}{}.".format(
            start, "" if found else " (no stationary stretch found: the run is probably too short or still drifting)"))

    def _on_follow(self, button):
        if button.get_active():
            self._timer = GLib.timeout_add_seconds(10, self._on_tick)
        else:
            self._stop_timer()

    def _stop_timer(self):
        if self._timer is not None:
            GLib.source_remove(self._timer); self._timer = None

    def _on_tick(self):
        if self.runs and self.folder_path:
            self.load(self.folder_path)
            self._on_last20()
        return True

    def _error(self, text):
        self.label_status.set_text(text)

    # ------------------------------------------------------------------ analysis and drawing
    @property
    def unit(self):
        return self._unit

    def refresh(self):
        if not self.runs: return
        run = self.runs[0]
        scale = _UNITS[self.unit]
        first, last = int(self.spin_first.get_value()), int(self.spin_last.get_value())
        self.stats = FA.ProfileStatistics(run, first, last, repeats=500) if run.hasProfiles else None
        self._summary(run, first, last)
        self._convergence_plots(run)
        self._criterion(run)
        self._profile_plots(run, scale)
        self._path_plots(run, scale)
        self._table(run, scale)
        self._compare(scale)
        self.selected = { i for i in self.selected if i < run.numberOfImages }
        self._update_markers()
        self.label_status.set_text("{}: {} iterations{}.".format(
            run.name, len(run), "" if run.converged is None else (", converged" if run.converged else ", not converged")))

    def _summary(self, run, first, last):
        for child in self.box_diagnostics.get_children(): self.box_diagnostics.remove(child)
        for level, text in FA.ConvergenceDiagnostics(run):
            color, word = _LEVEL[level]
            label = _label('<span foreground="{}"><b>{}</b></span>  {}'.format(color, word, GLib.markup_escape_text(text)), markup=True)
            label.set_line_wrap(True)
            label.set_max_width_chars(90)
            self.box_diagnostics.pack_start(label, False, False, 0)
        if not run.hasProfiles:
            note = _label("This run has no free-energy profile (the improved tangent or a trajectory folder is needed to sample "
                          "every image).")
            self.box_diagnostics.pack_start(note, False, False, 0)
        self.box_diagnostics.show_all()
        self.text_summary.get_buffer().set_text(FA.Report(run, first, last, repeats=300, unit=self.unit))

    def _convergence_plots(self, run):
        it = run.iterations
        series = [ {"label": "max image force", "x": it, "y": run.rmsForce, "color": _BLUE},
                   {"label": "averaged force", "x": it, "y": run.averagedForce, "color": _ORANGE},
                   {"label": "sampling noise", "x": it, "y": run.noise, "color": _GREY, "dash": True} ]
        self.plot_force.set_lines(series, "Iteration", "Perpendicular force", "Force on the band", ymin=0.0, hline=run.forceTolerance)
        self.plot_disp.set_lines([ {"label": "displacement", "x": it, "y": run.displacement, "color": _GREEN} ],
                                 "Iteration", "RMS displacement", "Band displacement per window", ymin=0.0)
        self.plot_band.set_lines([ {"label": "band length", "x": it, "y": run.bandLength, "color": _BLUE} ],
                                 "Iteration", "Length", "Band length")

    def _profile_plots(self, run, scale):
        stats = self.stats
        if stats is None:
            self.plot_profile.clear(); self.plot_barrier.clear(); return
        s, A = stats["s"], stats["A"] / scale
        series = [ {"label": "95% interval", "x": s, "y": stats["AHigh"] / scale, "color": _GREY, "dash": True, "width": 1.0},
                   {"x": s, "y": stats["ALow"] / scale, "color": _GREY, "dash": True, "width": 1.0},
                   {"label": "mean profile", "x": s, "y": A, "color": _BLUE, "width": 2.2},
                   {"x": s, "y": A, "color": _BLUE, "style": "points"} ]
        self.plot_profile.set_lines(series, "Arc length s (normalized)", "Free energy ({})".format(self.unit),
                                    "Free-energy profile (iterations {}-{})".format(stats["iterations"][0], stats["iterations"][-1]))
        iterations, S, All = run.ProfileMatrix()
        barrier = (All - All[:, :1]).max(axis=1) / scale
        mark = [ b if stats["iterations"][0] <= i <= stats["iterations"][-1] else float("nan") for i, b in zip(iterations, barrier) ]
        self.plot_barrier.set_lines([ {"label": "barrier per iteration", "x": iterations, "y": barrier, "color": _GREY},
                                      {"label": "averaged window", "x": iterations, "y": mark, "color": _ORANGE, "width": 2.4} ],
                                     "Iteration", "Barrier ({})".format(self.unit), "Barrier along the run",
                                     hline=stats["barrier"]["mean"] / scale)

    def _path_plots(self, run, scale):
        path, overlap = FA.PathGeometry(run), FA.WindowOverlap(run)
        if path is None:
            self.plot_steps.clear(); self.plot_path.clear(); return
        x = numpy.arange(len(path["steps"])) + 0.5
        if overlap is not None:
            self.plot_steps.set_lines([ {"x": x, "y": overlap["ratio"], "color": _BLUE, "style": "bars"} ],
                                      "Window pair (i, i+1)", "Spacing / thermal width",
                                      "Overlap of neighbouring windows", hline=2.0)
        else:
            self.plot_steps.set_lines([ {"x": x, "y": path["steps"], "color": _BLUE, "style": "bars"} ],
                                      "Window pair (i, i+1)", "Distance in the RCS", "Spacing of the windows")
        images = path["images"]
        if images.shape[1] == 2:
            c = self.stats["A"] / scale if self.stats is not None and len(self.stats["A"]) == len(images) else None
            self.plot_path.set_scatter(images[:, 0], images[:, 1], c, "RCS 1", "RCS 2", "Path in the RCS (iteration {})".format(path["iteration"]),
                                       "A ({})".format(self.unit))
        else:
            self.plot_path.set_lines([ {"x": numpy.arange(len(path["cumulative"])), "y": path["cumulative"], "color": _BLUE},
                                       {"x": numpy.arange(len(path["cumulative"])), "y": path["cumulative"], "color": _BLUE, "style": "points"} ],
                                     "Image", "Distance travelled in the RCS", "Path length (iteration {})".format(path["iteration"]))

    def _table(self, run, scale):
        self.store.clear()
        if self.stats is None: return
        path, overlap = FA.PathGeometry(run), FA.WindowOverlap(run)
        forces = None
        for record in reversed(run.records):
            if record.get("imageForceNorms") is not None:
                forces = record["imageForceNorms"]; break
        nan = float("nan")
        for i in range(len(self.stats["A"])):
            self.store.append([ i, float(self.stats["s"][i]), float(self.stats["A"][i] / scale), float(self.stats["ASE"][i] / scale),
                                float(self.stats["ALow"][i] / scale), float(self.stats["AHigh"][i] / scale),
                                float(path["steps"][i]) if path is not None and i < len(path["steps"]) else nan,
                                float(overlap["ratio"][i]) if overlap is not None and i < len(overlap["ratio"]) else nan,
                                float(forces[i]) if forces is not None and forces[i] is not None else nan ])

    @staticmethod
    def _format_cell(column, renderer, model, iter_, k):
        value = model.get_value(iter_, k)
        renderer.set_property("text", "{:d}".format(value) if k == 0 else ("-" if value != value else "{:.3f}".format(value)))

    @staticmethod
    def _format_run_cell(column, renderer, model, iter_, k):
        value = model.get_value(iter_, k)
        renderer.set_property("text", value if k == 0 else ("{:d}".format(value) if k == 1 else ("-" if value != value else "{:.3f}".format(value))))

    def _compare(self, scale):
        self.store_runs.clear()
        first, last = int(self.spin_first.get_value()), int(self.spin_last.get_value())
        usable = []
        for k, run in enumerate(self.runs):
            window = (first, last) if k == 0 else FA.DefaultWindow(run)
            stats = FA.ProfileStatistics(run, window[0], window[1], repeats=200) if run.hasProfiles else None
            if stats is None: continue
            usable.append(run)
            self.store_runs.append([ run.name, len(run), stats["barrier"]["mean"] / scale, stats["barrier"]["se"] / scale,
                                     stats["reaction"]["mean"] / scale, float(run.rmsForce[-1]) ])
        comparison = FA.CompareRuns(usable, None, None) if len(usable) > 1 else None
        self.label_compare.set_text(
            "Replicas: barrier {:.2f} +- {:.2f} {} (mean and SD between runs; each run over its own last 20 profiles)".format(
                comparison["mean"] / scale, comparison["sd"] / scale, self.unit) if comparison is not None else
            "Add runs (other seeds or protocols) to compare their barriers. The run-to-run SD is the honest error of "
            "the method; the error bars of one run only measure its sampling.")

    # ------------------------------------------------------------------ context menu of the plots
    def _plot_menu(self, plot, info, event, span):
        """ Right-click on a plot: select / show the image under the pointer, clear, save the plot.
            span: how many images the point stands for (2 for a window pair, 1 for an image, 0 for none). """
        images = []
        if info is not None and span:
            first = int(info["index"]) if "index" in info else None
            if first is not None:
                images = [ first + k for k in range(span) ]
        menu = Gtk.Menu()
        if images:
            label = ("Deselect" if all(i in self.selected for i in images) else "Select") + (
                " image {}".format(images[0]) if len(images) == 1 else " images {} and {}".format(*images))
            entry = Gtk.MenuItem(label=label)
            entry.connect("activate", lambda *_: self._toggle(images))
            menu.append(entry)
            entry = Gtk.MenuItem(label="Show in the Images tab")
            entry.connect("activate", lambda *_: self._show_images(images))
            menu.append(entry)
        if self.runs:
            entry = Gtk.MenuItem(label="Select all")
            entry.connect("activate", self._on_select_all)
            menu.append(entry)
        if self.selected:
            entry = Gtk.MenuItem(label="Clear selection")
            entry.connect("activate", self._on_clear_selection)
            menu.append(entry)
        if images or self.selected or self.runs:
            menu.append(Gtk.SeparatorMenuItem())
        if plot is self.plot_profile:
            entry = Gtk.MenuItem(label="Import structures...")
            entry.set_tooltip_text("Create an EasyHybrid object from the selected images (Ctrl+I)")
            entry.connect("activate", lambda *_: self._show_import_dialog())
            menu.append(entry)
            menu.append(Gtk.SeparatorMenuItem())
        entry = Gtk.MenuItem(label="Save plot as image...")
        entry.connect("activate", lambda *_: self._save_plot(plot))
        menu.append(entry)
        menu.show_all()
        menu.popup(None, None, None, None, event.button, event.time)

    def _show_images(self, images):
        """ Shows the Images tab with these rows selected. """
        self.notebook.set_current_page(self.page_images)
        self._set_selection(images)

    def _save_plot(self, plot):
        dialog = Gtk.FileChooserDialog(title="Save plot as image", transient_for=self.window, action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Save", Gtk.ResponseType.OK)
        dialog.set_do_overwrite_confirmation(True)
        dialog.set_current_name("feneb_plot.png")
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        if path:
            if not path.lower().endswith((".png", ".svg")): path += ".png"
            plot.export(path)

    # ------------------------------------------------------------------ selection of images
    def _toggle(self, images):
        images = [ i for i in images if 0 <= i < (self.runs[0].numberOfImages if self.runs else 0) ]
        if all(i in self.selected for i in images): self.selected -= set(images)
        else: self.selected |= set(images)
        self._update_markers()

    def _on_profile_box(self, hits, remove):
        """ Shift + drag on the profile: add the images in the rectangle (Ctrl + Shift: remove them). """
        n = self.runs[0].numberOfImages if self.runs else 0
        images = { h["index"] for h in hits if 0 <= h["index"] < n }
        if not images: return
        if remove: self.selected -= images
        else: self.selected |= images
        self._update_markers()

    def _set_selection(self, images):
        self.selected = set(int(i) for i in images)
        self._update_markers()

    def _on_select_all(self, *_):
        if self.runs: self.selected = set(range(self.runs[0].numberOfImages)); self._update_markers()

    def _on_clear_selection(self, *_):
        self.selected = set(); self._update_markers()

    def _on_table_selection(self, selection):
        if self._syncing: return
        model, paths = selection.get_selected_rows()
        self.selected = { model[p][0] for p in paths }
        self._update_markers(from_table=True)

    def _update_markers(self, from_table=False):
        chosen = sorted(self.selected)
        scale = _UNITS[self.unit]
        if self.stats is not None:
            self.plot_profile.set_markers([ (self.stats["s"][i], self.stats["A"][i] / scale) for i in chosen if i < len(self.stats["s"]) ])
        path = FA.PathGeometry(self.runs[0]) if self.runs else None
        if path is not None and path["images"].shape[1] == 2:
            self.plot_path.set_markers([ tuple(path["images"][i]) for i in chosen if i < len(path["images"]) ])
        else:
            self.plot_path.set_markers([])
        overlap = FA.WindowOverlap(self.runs[0]) if self.runs else None
        if path is not None:
            ratios = overlap["ratio"] if overlap is not None else path["steps"]
            self.plot_steps.set_markers([ (k + 0.5, ratios[k]) for k in range(len(ratios)) if k in self.selected and k + 1 in self.selected ])
        if not from_table:
            self._syncing = True
            selection = self.tree.get_selection(); selection.unselect_all()
            for row in self.store:
                if row[0] in self.selected: selection.select_iter(row.iter)
            self._syncing = False
        self.label_selection.set_text(
            "Images: {}.".format(", ".join(str(i) for i in chosen)) if chosen else
            "No image selected (click points in the plots, or rows in the Images tab)")
        self.label_selection.set_tooltip_text(", ".join(str(i) for i in chosen) or None)
        self._update_import_state()

    # ------------------------------------------------------------------ import as an EasyHybrid object
    @property
    def _session(self):
        return getattr(self.main, "p_session", None)

    def _fill_systems(self):
        self.combo_system.remove_all()
        self._system_ids = []
        session = self._session
        if session is None or not getattr(session, "psystem", None): return
        for sid, system in session.psystem.items():
            self.combo_system.append_text("{}: {}".format(sid, getattr(system, "label", "system")))
            self._system_ids.append(sid)
        active = getattr(session, "active_id", None)
        self.combo_system.set_active(self._system_ids.index(active) if active in self._system_ids else 0)

    def update(self, parameters=None):
        """ Called by the main window when the project changes: refresh the list of systems. """
        if self.Visible: self._fill_systems()

    def _run_folder(self):
        path = os.path.expanduser(self.folder_path or "")
        return path if os.path.isdir(path) else os.path.dirname(path)

    def _update_import_state(self):
        if not hasattr(self, "button_import"): return
        folders = FA.TrajectoryFolders(self._run_folder()) if self.runs else {"band": None, "windows": {}}
        source = self._sources[max(0, self.combo_source.get_active())][0]
        available = folders["band"] is not None if source == "band" else bool(folders["windows"])
        reasons = []
        if self._session is None or not self._system_ids: reasons.append("no EasyHybrid system loaded")
        if not self.selected: reasons.append("no image selected")
        if not available: reasons.append("this run folder has no {} (only runs made with the FENEB window write structures)".format(
            "band.ptGeo" if source == "band" else "data_collection_traj/window*.ptGeo"))
        self.button_import.set_sensitive(not reasons)
        self.button_import.set_tooltip_text("; ".join(reasons).capitalize() if reasons else "Create a new object with these structures.")
        self.spin_stride.set_sensitive(source == "window")
        self.label_import_selection.set_text("Selected images: {}.".format(
            ", ".join(str(i) for i in sorted(self.selected))) if self.selected else "No image selected yet: click points in the plots, or rows in the Images tab.")
        self.label_import_selection.set_tooltip_text(", ".join(str(i) for i in sorted(self.selected)) or None)
        chosen = sorted(self.selected)
        if chosen and self.runs:
            tag = "_".join(str(i) for i in chosen) if len(chosen) <= 4 else "{}to{}_n{}".format(chosen[0], chosen[-1], len(chosen))
            self.entry_object_name.set_text("{}_{}_img{}".format(self.runs[0].name, {"band": "band", "window": "traj", "windows_last": "last"}[source], tag))

    def _on_import(self, _button):
        session = self._session
        chosen = sorted(self.selected)
        source = self._sources[self.combo_source.get_active()][0]
        name = self.entry_object_name.get_text().strip() or "feneb_images"
        try:
            frames, labels = FA.ImageStructures(self._run_folder(), chosen, source, int(self.spin_stride.get_value()))
            system_id = self._system_ids[self.combo_system.get_active()]
            parameters = { "system_id": system_id, "new_vobj_name": name, "data_path": self._run_folder(),
                           "vobject": None, "vobject_id": None }
            vobject = session._add_frames_to_object(parameters, frames, "The FENEB structures")
            for method in ("refresh_number_of_frames", "refresh_trajectory_scalebar"):
                try: getattr(self.main.main_treeview, method)()
                except Exception: pass
        except Exception as error:
            self.label_status.set_text("Import failed: {}".format(error))
            try: self.main.simple_dialog.error(msg="FENEB import failed: {}".format(error))
            except Exception: pass
            return
        self.label_status.set_text("Imported {} frames from {} image(s) as \"{}\".".format(len(frames), len(chosen), name))

    # ------------------------------------------------------------------ export
    def _save_dialog(self, title, name):
        dialog = Gtk.FileChooserDialog(title=title, transient_for=self.window, action=Gtk.FileChooserAction.SAVE)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Save", Gtk.ResponseType.OK)
        dialog.set_do_overwrite_confirmation(True)
        dialog.set_current_name(name)
        if self.runs and self.folder_path and os.path.isdir(self.folder_path):
            dialog.set_current_folder(self.folder_path)
        path = dialog.get_filename() if dialog.run() == Gtk.ResponseType.OK else None
        dialog.destroy()
        return path

    def _on_export_report(self, _button):
        if not self.runs: return
        path = self._save_dialog("Export report", "feneb_report.txt")
        if path:
            open(path, "w").write(FA.Report(self.runs[0], int(self.spin_first.get_value()), int(self.spin_last.get_value()),
                                           repeats=1000, unit=self.unit) + "\n")

    def _on_export_csv(self, _button):
        if self.stats is None: return
        path = self._save_dialog("Export profile", "feneb_profile.csv")
        if path: FA.WriteProfileCSV(path, self.stats, self.unit)

    def _on_export_images(self, _button):
        if not self.runs: return
        path = self._save_dialog("Export images (the name is the prefix)", "feneb")
        if path:
            prefix = path[:-4] if path.lower().endswith(".png") else path
            for name, plot in self.plots.items():
                if plot.kind is not None: plot.export("{}_{}.png".format(prefix, name))
