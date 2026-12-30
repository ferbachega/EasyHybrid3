#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: "Prepare AMBER System (Metalloprotein)" dialog
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description (2026-11-21):
#      System > Force Field > Define Force Field > Prepare AMBER System
#      (Metalloprotein)... -- a guided AMBER/tleap path for a raw structure
#      (PDB without bonds) that has a metal site tleap/ff14SB/ff19SB simply
#      has no parameters for. Same shape as prepare_dyff_dialog.py's
#      "Prepare DYFF System" (same analyze-then-build flow, same metal-site
#      table), but ends in a real tleap run (util/tleap_runner.py) instead
#      of a DYFF system:
#
#        pdynamo/dyff_prep.py (hydrogens, protonation, metal sites with
#        their donor bonds, truncated residues; chemistry only, not DYFF
#        typing) -> a new EasyHybrid system -> util/amber_metal_prep.py
#        per bonded metal site (capped QM fragment, Hessian -> modified-
#        Seminario bond/angle force constants, RESP charge on the metal)
#        -> a one-atom .mol2 + .frcmod per metal -> util/tleap_runner.py
#        (protein force field + those extra files + explicit metal-donor
#        bonds + solvation/ions) -> a real AMBER system, imported back.
#
#      Ordinary organic ligands/non-standard residues are NOT auto-
#      parametrized here (that needs its own, separately verifiable
#      choices -- atom typing, charge method, equivalencing) -- the dialog
#      asks for them to be prepared first with the existing "Prepare
#      Ligand (Antechamber)" window and attached below as "Additional
#      files", exactly like the existing plain "Prepare AMBER System
#      (tLeap)" window already does.
#

import os
import shutil
import threading
import traceback

import gi
gi.require_version("Gtk", "3.0")
from gi.repository import GLib, Gtk
from util.window_parent import dialog_parent, make_independent

from gui.widgets.custom_widgets import SystemComboBox
from gui.widgets.custom_widgets import CoordinatesComboBox
from gui.widgets.custom_widgets import FolderChooserButton
from util import tleap_runner
from util import antechamber_runner as AR
from util import amber_metal_prep as AMP
from ehbackend.pDynamo2EasyHybrid.helpers import export_special_PDB


def _residue_atom_index(residue, atom_name):
    """ The 0-based SYSTEM atom index of `atom_name` within a
        pdynamo.structure_prep PrepResidue -- residue.source_atoms are
        the ORIGINAL pDynamo Atom objects of that residue (parallel to
        residue.source_names), so their own .index is authoritative;
        no label/name matching into a rebuilt system is needed since
        this is the SAME system analyze_structure() was called on. """
    for atom, name in zip(residue.source_atoms, residue.source_names):
        if name == atom_name and getattr(atom, "index", None) is not None:
            return atom.index
    return None


def _highlight_atom_indices(main, vobject, indices):
    """ Highlights a set of 0-based SYSTEM atom indices of `vobject` in the
        3D view, as a selection on vm_session (the general-purpose
        selection, not the 4-slot picking buffer -- the set can be
        arbitrarily large). """
    if not indices:
        return
    atoms = [vobject.atoms[i] for i in indices if i in vobject.atoms]
    vm_session = main.vm_session
    selection = vm_session.selections[vm_session.current_selection]
    selection.selecting_by_atom(atoms, True)
    selection._build_selected_atoms_coords_and_selected_objects_from_selected_atoms()
    vm_session.vm_glcore.queue_draw()


def _highlight_metal_sites(main, vobject, residues, metal_sites):
    """ Highlights every metal + its donor atoms (every site in
        `metal_sites`) in the 3D view. """
    indices = set()
    for site in metal_sites:
        metal_residue = residues[site["residue"]]
        for atom in metal_residue.source_atoms:
            if getattr(atom, "index", None) is not None:
                indices.add(atom.index)
        for j, atom_name, _distance in site["donors"]:
            index = _residue_atom_index(residues[j], atom_name)
            if index is not None:
                indices.add(index)
    _highlight_atom_indices(main, vobject, indices)


def _highlight_residues(main, vobject, residues, residue_indices):
    """ Highlights every atom of the given PrepResidue indices in the 3D view. """
    indices = set()
    for i in residue_indices:
        for atom in residues[i].source_atoms:
            if getattr(atom, "index", None) is not None:
                indices.add(atom.index)
    _highlight_atom_indices(main, vobject, indices)


def _atom_label(atom):
    """ A short human label ("A:CYS.3 SG") for a vismol atom -- used for the
        manual-bond list and its tleap note, not for any lookup. """
    chain = atom.chain.name if getattr(atom, "chain", None) is not None else "-"
    residue = atom.residue
    if residue is None:
        return atom.name
    return "{}:{}.{} {}".format(chain, residue.name, residue.index, atom.name)


def _picked_atom_pair(main, vobject):
    """ (index_i, index_j) -- the 0-based SYSTEM indices of the exactly 2
        atoms of `vobject` currently selected in the 3D view (the general-
        purpose selection the Viewing/Picking toggle uses, not the 4-slot
        picking buffer). Raises ValueError with a user-facing message
        otherwise. A vismol atom's own .index is 1-based (see
        vismol/model/atom.py), hence the -1 to match vobject.atoms' keys. """
    vm_session = main.vm_session
    selection = vm_session.selections[vm_session.current_selection]
    atoms = [a for a in selection.selected_atoms if a.vm_object is vobject]
    if len(atoms) != 2:
        raise ValueError("Select exactly 2 atoms of this system in the 3D view first (found {}). Use the "
                          "Viewing/Picking toggle above the 3D view, switch to Picking, then click the two "
                          "atoms to connect.".format(len(atoms)))
    return sorted(a.index - 1 for a in atoms)


def prepare_amber_metal_system(main):
    """ Menu entry: System > Force Field > Define Force Field > Prepare
        AMBER System (Metalloprotein)... """
    system = main.p_session.psystem.get(main.p_session.active_id)
    if system is None:
        main.simple_dialog.error(msg="No active system.")
        return
    if getattr(system, "qcModel", None) is not None:
        main.simple_dialog.error(msg="The system has a QC model: remove the QC region before preparing a new force field.")
        return
    PrepareAmberMetalSystemDialog(main).run(system)


class PrepareAmberMetalSystemDialog:

    def __init__(self, main):
        self.main = main

    # -------------------------------------------------------------------------
    #  A N A L Y Z E  +  O P T I O N S   D I A L O G
    # -------------------------------------------------------------------------
    def run(self, system):
        try:
            info = AMP.analyze_structure(system)
        except Exception as error:
            traceback.print_exc()
            self.main.simple_dialog.error(msg="Prepare AMBER System: the structure could not be analyzed:\n{}".format(error))
            return
        analysis = info["analysis"]
        residues = analysis.residues
        kinds = {}
        for r in residues:
            kinds[r.kind] = kinds.get(r.kind, 0) + 1

        vobject = next((v for v in self.main.vm_session.vm_objects_dic.values()
                         if getattr(v, "e_id", None) == system.e_id), None)

        # . NOT modal, and never run with dialog.run() below -- the "Manual
        #   connectivity" tool on the Overview page needs the user to click atoms in
        #   the main window's 3D view (Viewing/Picking toggle) WHILE this dialog stays
        #   open; modal=True (or .run(), which grabs input on its own regardless of
        #   the modal property -- a GTK3 gotcha) would block exactly that, freezing
        #   the rest of the interface. Same non-blocking pattern as e.g.
        #   esp_charges_window.py, which reads the live 3D selection the same way.
        dialog = Gtk.Dialog(title="Prepare AMBER System (Metalloprotein)", modal=False)
        make_independent(dialog)
        dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Prepare and run tleap", Gtk.ResponseType.OK)
        dialog.set_default_size(980, 640)

        # . a sidebar of named steps (Gtk.StackSidebar/Gtk.Stack) instead of one long
        #   scrolling box with every section stacked on top of the other -- the user's
        #   own complaint ("muito poluida"): only the selected step's section is shown
        #   at a time. Free navigation (not a strict Next/Back Gtk.Assistant), since the
        #   sections are independent choices, not a linear sequence; the validation loop
        #   below still runs once, on "Prepare and run tleap", and jumps the sidebar to
        #   whichever step has the invalid field so the user lands on it directly.
        hbox = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL)
        stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE)
        sidebar = Gtk.StackSidebar()
        sidebar.set_stack(stack)
        hbox.pack_start(sidebar, False, False, 0)
        hbox.pack_start(stack, True, True, 0)
        dialog.get_content_area().pack_start(hbox, True, True, 0)

        def new_page(name, title):
            page_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=10)
            scrolled = Gtk.ScrolledWindow()
            scrolled.set_vexpand(True)
            scrolled.add(page_box)
            stack.add_titled(scrolled, name, title)
            return page_box

        def label(text, bold=False, wrap=True):
            w = Gtk.Label(xalign=0)
            w.set_line_wrap(wrap)
            w.set_max_width_chars(110)
            w.set_markup("<b>{}</b>".format(GLib.markup_escape_text(text)) if bold else GLib.markup_escape_text(text))
            return w

        page_overview = new_page("overview", "Overview")
        page_overview.pack_start(label(
            "{}: {} residues ({}); {} chain break(s); {} disulfide(s). Hydrogens, protonation, metal sites and "
            "truncated residues are prepared first; the protein's own residues then go to tleap/ff14SB-ff19SB "
            "as usual.".format(system.label, len(residues), ", ".join("{} {}".format(n, k) for k, n in sorted(kinds.items())),
                                len(analysis.chain_breaks), len(analysis.disulfides))), False, False, 0)

        # . covalently bound residues the preparation cannot link
        remove_cov = None
        if info["covalent"]:
            page_overview.pack_start(label("Covalently bound residues without a library component", True), False, False, 0)
            page_overview.pack_start(label(", ".join(residues[i].label for i in info["covalent"]) +
                                  ": terminal caps (ACE, NME, NH2) or covalent ligands. The preparation cannot link them."),
                            False, False, 0)
            remove_cov = Gtk.CheckButton(label="Remove them (a removed cap leaves a free N- or C-terminus)")
            remove_cov.set_active(True)
            page_overview.pack_start(remove_cov, False, False, 0)

        # . truncated residues
        complete = None
        if info["truncated"]:
            page_overview.pack_start(label("Truncated residues", True), False, False, 0)
            page_overview.pack_start(label(", ".join("{} (missing {})".format(l, " ".join(m)) for _, l, m in info["truncated"][:20]) +
                                  (" ..." if len(info["truncated"]) > 20 else "")), False, False, 0)
            complete = Gtk.CheckButton(label="Complete the truncated residues (the missing atoms are placed "
                                              "geometrically -- minimize and check them before production)")
            complete.set_active(True)
            page_overview.pack_start(complete, False, False, 0)

        # . non-standard residues: a plain inspection list (every PrepResidue that is
        #   not a standard amino acid or water), one table for the categories info[]
        #   otherwise only reports as counts/warnings further down -- the user's own
        #   request for a way to SEE what is unusual here before deciding anything on
        #   the other pages.
        non_standard = [i for i, r in enumerate(residues) if r.kind not in ("amino acid", "water")]
        if non_standard:
            page_overview.pack_start(Gtk.Separator(), False, False, 2)
            page_overview.pack_start(label("Non-standard residues ({})".format(len(non_standard)), True), False, False, 0)
            store_ns = Gtk.ListStore(str, str)
            for i in non_standard:
                store_ns.append([residues[i].label, residues[i].kind])
            view_ns = Gtk.TreeView(model=store_ns)
            for col, title in ((0, "Residue"), (1, "Kind")):
                view_ns.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=col))
            scroll_ns = Gtk.ScrolledWindow()
            scroll_ns.set_min_content_height(140)
            scroll_ns.add(view_ns)
            page_overview.pack_start(scroll_ns, False, False, 0)
            if vobject is not None:
                button_show_ns = Gtk.Button(label="Show selected (or all) in the 3D view")

                def on_show_ns(_widget):
                    selmodel, model_paths = view_ns.get_selection().get_selected_rows()
                    chosen = [non_standard[p.get_indices()[0]] for p in model_paths] or non_standard
                    _highlight_residues(self.main, vobject, residues, chosen)
                button_show_ns.connect("clicked", on_show_ns)
                page_overview.pack_start(button_show_ns, False, False, 0)

        # . manual connectivity: a bond the automatic detection (disulfides by SG-SG
        #   distance, metal donors by covalent/ionic-radius sums -- see dyff_prep.py)
        #   does not make on its own, e.g. a metal-donor contact just outside its
        #   distance cutoff, or an unusual crosslink. Picked in the 3D view (the
        #   general-purpose selection, same one _highlight_metal_sites uses), not
        #   typed in by hand -- the user's own request. Plain explicit tleap "bond"
        #   commands, same mechanism as the metal-donor bonds (no automatic donor-
        #   residue protonation-variant rename, unlike those -- the user is expected
        #   to already have the right protonation state for a manual pair).
        page_overview.pack_start(Gtk.Separator(), False, False, 2)
        page_overview.pack_start(label("Manual connectivity", True), False, False, 0)
        page_overview.pack_start(label(
            "For a bond the automatic detection above does not make on its own (e.g. a metal-donor contact "
            "just outside the normal distance cutoff, a Fe-S cluster, or any other unusual crosslink) -- "
            "switch the Viewing/Picking toggle above the 3D view to Picking, click the two atoms to connect, "
            "then \"Add bond from 3D selection\" below. Each pair becomes an explicit tleap bond command."),
            False, False, 0)
        store_bonds = Gtk.ListStore(str, str)
        manual_bonds = []   # [ (index_i, index_j) ], 0-based SYSTEM atom indices
        view_bonds = Gtk.TreeView(model=store_bonds)
        for col, title in ((0, "Atom 1"), (1, "Atom 2")):
            view_bonds.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=col))
        scroll_bonds = Gtk.ScrolledWindow()
        scroll_bonds.set_min_content_height(80)
        scroll_bonds.add(view_bonds)
        page_overview.pack_start(scroll_bonds, False, False, 0)
        box_bonds_buttons = Gtk.Box(spacing=6)
        button_add_bond = Gtk.Button(label="Add bond from 3D selection")
        button_remove_bond = Gtk.Button(label="Remove selected")
        box_bonds_buttons.pack_start(button_add_bond, False, False, 0)
        box_bonds_buttons.pack_start(button_remove_bond, False, False, 0)
        page_overview.pack_start(box_bonds_buttons, False, False, 0)

        def on_add_bond(_widget):
            if vobject is None:
                self.main.simple_dialog.info(msg="The structure has no 3D object to pick atoms from.")
                return
            try:
                i, j = _picked_atom_pair(self.main, vobject)
            except ValueError as error:
                self.main.simple_dialog.info(msg=str(error))
                return
            manual_bonds.append((i, j))
            store_bonds.append([_atom_label(vobject.atoms[i]), _atom_label(vobject.atoms[j])])
        button_add_bond.connect("clicked", on_add_bond)

        def on_remove_bond(_widget):
            _selmodel, it = view_bonds.get_selection().get_selected()
            if it is None:
                return
            bond_path = store_bonds.get_path(it)
            del manual_bonds[bond_path.get_indices()[0]]
            store_bonds.remove(it)
        button_remove_bond.connect("clicked", on_remove_bond)

        free_ligands = [i for i in info["ligands"] if i not in set(info["covalent"])]

        page_force = new_page("force_field", "Force field")
        page_force.pack_start(label("Force field", True), False, False, 0)

        # . same check/wording as the plain "Prepare AMBER System (tLeap)" window --
        # . a missing/wrong $AMBERHOME in the environment EasyHybrid was launched from
        #   leaves every force-field/water-model combo below silently empty, with no
        #   error anywhere, which otherwise looks exactly like something broke.
        label_amber_status = label("")
        if not tleap_runner.amberhome_is_valid():
            label_amber_status.set_markup(GLib.markup_escape_text(
                "$AMBERHOME is not set (or does not point to a real AmberTools install) in the "
                "environment this EasyHybrid was launched from -- the force field/water model "
                "lists below are empty because of this. Set $AMBERHOME (e.g. in the terminal/"
                "profile EasyHybrid is started from) and reopen this window."))
            page_force.pack_start(label_amber_status, False, False, 0)

        grid = Gtk.Grid(column_spacing=8, row_spacing=6)
        row = 0

        def add_row(widget_label, widget):
            nonlocal row
            grid.attach(Gtk.Label(label=widget_label, xalign=0), 0, row, 1, 1)
            grid.attach(widget, 1, row, 1, 1)
            row += 1

        combo_protein_ff = Gtk.ComboBoxText()
        self._populate_combo(combo_protein_ff, tleap_runner.list_leaprc_files("protein."), preferred="protein.ff14SB")
        add_row("Protein force field:", combo_protein_ff)

        combo_gaff_ff = Gtk.ComboBoxText()
        self._populate_combo(combo_gaff_ff, ["None"] + list(AR.ATOM_TYPES), preferred="gaff2" if free_ligands else "None")
        add_row("Ligand force field (any ligand .mol2/.frcmod, auto- or manually-prepared):", combo_gaff_ff)

        ph = Gtk.SpinButton.new_with_range(0.0, 14.0, 0.1)
        ph.set_digits(1)
        ph.set_value(7.4)
        add_row("pH (ligand/metal-site hydrogens):", ph)

        # . same gl_parameters persistence as the plain tLeap window -- editable here
        #   instead of only auto-detected, since PATH/$AMBERHOME/bin not finding it is
        #   common (e.g. a terminal EasyHybrid was launched from never sourced the
        #   AmberTools setup script) and there was previously no way to fix that from
        #   this dialog at all.
        entry_tleap = Gtk.Entry()
        tleap_default = self.main.vm_session.vm_config.gl_parameters.get("tleap_command") or tleap_runner.find_tleap_executable()
        entry_tleap.set_text(tleap_default or "")
        if not tleap_default:
            entry_tleap.set_placeholder_text("e.g. /home/you/amber.../bin/tleap")
        button_browse_tleap = Gtk.Button(label="Browse...")

        def on_browse_tleap(_widget):
            chooser = Gtk.FileChooserDialog(title="tleap executable", parent=dialog, action=Gtk.FileChooserAction.OPEN)
            chooser.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
            if chooser.run() == Gtk.ResponseType.OK:
                entry_tleap.set_text(chooser.get_filename())
            chooser.destroy()
        button_browse_tleap.connect("clicked", on_browse_tleap)
        box_tleap = Gtk.Box(spacing=4)
        box_tleap.pack_start(entry_tleap, True, True, 0)
        box_tleap.pack_start(button_browse_tleap, False, False, 0)
        add_row("tleap executable:", box_tleap)

        page_force.pack_start(grid, False, False, 0)

        page_force.pack_start(Gtk.Separator(), False, False, 2)
        page_force.pack_start(label("Additional files (pre-parametrized ligands/cofactors: .mol2 + .frcmod, or .lib/.off)",
                                     True), False, False, 0)
        liststore_extra = Gtk.ListStore(str, str)
        extra_files = []
        treeview_extra = Gtk.TreeView(model=liststore_extra)
        for col, title in ((0, "File"), (1, "Type")):
            treeview_extra.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=col))
        page_force.pack_start(treeview_extra, False, False, 0)
        button_add_file = Gtk.Button(label="Add file...")
        page_force.pack_start(button_add_file, False, False, 0)

        def on_add_file(widget):
            chooser = Gtk.FileChooserDialog(title="Add parameter file (.frcmod / .lib / .off / .mol2)",
                                             parent=dialog, action=Gtk.FileChooserAction.OPEN)
            chooser.set_select_multiple(True)
            chooser.add_buttons(Gtk.STOCK_CANCEL, Gtk.ResponseType.CANCEL, Gtk.STOCK_OPEN, Gtk.ResponseType.OK)
            if chooser.run() == Gtk.ResponseType.OK:
                for path in chooser.get_filenames():
                    ext = os.path.splitext(path)[1].lower().lstrip(".")
                    extra_files.append(path)
                    liststore_extra.append([os.path.basename(path), ext])
            chooser.destroy()
        button_add_file.connect("clicked", on_add_file)

        grid2 = Gtk.Grid(column_spacing=8, row_spacing=6)
        row = 0
        grid, row = grid2, 0
        combo_hessian = Gtk.ComboBoxText()
        self._populate_combo(combo_hessian, list(AMP.HESSIAN_METHODS), preferred="GFN2-xTB")
        add_row("Hessian method (bond/angle force constants):", combo_hessian)
        combo_engine = Gtk.ComboBoxText()
        self._populate_combo(combo_engine, list(AMP.CHARGE_ENGINES), preferred="xTB")
        add_row("Metal charge (RESP) backend:", combo_engine)
        entry_xtb = Gtk.Entry()
        try:
            from pdynamo import esp_charges as EC
            entry_xtb.set_text(EC.find_xtb() or "")
        except Exception:
            pass
        add_row("xtb executable:", entry_xtb)
        entry_orca = Gtk.Entry()
        try:
            from pdynamo import esp_charges as EC
            entry_orca.set_text(EC.find_orca() or "")
        except Exception:
            pass
        add_row("orca executable (only if ORCA is chosen above):", entry_orca)

        # . metal sites (editable) -- same table "Prepare DYFF System" uses
        store = None
        page_metal = None
        if info["metals"]:
            page_metal = new_page("metal_sites", "Metal sites")
            page_metal.pack_start(label(
                "Bonded: explicit metal-donor bonds, with bond/angle parameters fit from a QM Hessian on the "
                "capped site (modified Seminario) and a RESP-fit charge on the metal (see the options below); "
                "the metal gets its own new AMBER atom type. Ionic: no bonds, the metal is one of AMBER's own "
                "standard ions (point charge + Lennard-Jones) -- only available for the elements/charges AMBER "
                "ships (Zn2+, Cu2+, Mn2+, Ni2+, Co2+, Cd2+, Fe2+, Fe3+, plus Mg2+/Ca2+ as already offered by the "
                "plain tLeap window). Check the charge (oxidation state) and the spin multiplicity."),
                            False, False, 0)
            store = Gtk.ListStore(str, str, str, int, int, int)     # site, element, donors, model index, charge, multiplicity
            for site in info["metals"]:
                donors = ", ".join("{} {} {:.2f}".format(residues[j].label.split(":")[-1], n, d) for j, n, d in site["donors"]) \
                    or "none found"
                default_model = 0 if site["model"] == "bonded" and (site["element"], site["charge"]) not in AMP.TRANSITION_METAL_IONS \
                    else (0 if site["model"] == "bonded" else 1)
                store.append([site["label"], site["element"], donors, default_model, site["charge"], site["multiplicity"]])
            models = Gtk.ListStore(str)
            models.append(["bonded"])
            models.append(["ionic"])
            view = Gtk.TreeView(model=store)
            for col, title in ((0, "Site"), (1, "Metal"), (2, "Donors (A)")):
                view.append_column(Gtk.TreeViewColumn(title, Gtk.CellRendererText(), text=col))
            model_cell = Gtk.CellRendererCombo(model=models, text_column=0, has_entry=False, editable=True)

            def model_text(column, cell, tree_model, it, data):
                cell.set_property("text", ["bonded", "ionic"][tree_model[it][3]])

            def model_edited(cell, path, text):
                store[path][3] = 0 if text == "bonded" else 1
            model_cell.connect("edited", model_edited)
            col = Gtk.TreeViewColumn("Model", model_cell)
            col.set_cell_data_func(model_cell, model_text)
            view.append_column(col)
            for idx, title, lo, hi in ((4, "Charge", -4, 8), (5, "Multiplicity", 1, 8)):
                cell = Gtk.CellRendererSpin(editable=True, adjustment=Gtk.Adjustment(0, lo, hi, 1, 1, 0))

                def edited(cell, path, text, idx=idx):
                    try:
                        store[path][idx] = int(float(text))
                    except ValueError:
                        pass
                cell.connect("edited", edited)
                view.append_column(Gtk.TreeViewColumn(title, cell, text=idx))
            page_metal.pack_start(view, False, False, 0)
            page_metal.pack_start(label("Double-click a Model/Charge/Multiplicity cell to edit it."), False, False, 0)

            if vobject is not None:
                button_show_3d = Gtk.Button(label="Show metal(s) + donors in the 3D view")

                def on_show_3d(_widget):
                    _highlight_metal_sites(self.main, vobject, residues, info["metals"])
                button_show_3d.connect("clicked", on_show_3d)
                page_metal.pack_start(button_show_3d, False, False, 0)
                # . shown once automatically, as soon as the table above is built --
                #   the user's own request: see the donors while deciding model/
                #   charge/multiplicity, not only after clicking something extra.
                _highlight_metal_sites(self.main, vobject, residues, info["metals"])
            page_metal.pack_start(Gtk.Separator(), False, False, 2)
            page_metal.pack_start(label("Metal site QM options (applied to every \"bonded\" site)", True), False, False, 0)
            page_metal.pack_start(grid2, False, False, 0)
        if info.get("metal_clusters"):
            names = ", ".join(c["label"] for c in info["metal_clusters"])
            page_overview.pack_start(label("Not supported yet: Fe-S cluster(s) {}. Remove them or use Prepare DYFF System / "
                                  "an active-site model in the Builder.".format(names), True), False, False, 0)
        if info["metal_cofactors"]:
            names = sorted({residues[i].name for i in info["metal_cofactors"]})
            page_overview.pack_start(label("Not supported yet: metal-containing cofactors {} (heme, a Fe-S cubane, ...). "
                                  "Remove them or use Prepare DYFF System / an active-site model in the "
                                  "Builder.".format(", ".join(names)), True), False, False, 0)
        if info.get("unrecognized_metals"):
            page_overview.pack_start(label("Metal(s) without a default model: {}. Kept as plain point ions, with no "
                                  "metal-donor bonds and no QM refinement.".format(
                                  ", ".join("{} ({})".format(residues[i].label, e) for i, _, e in info["unrecognized_metals"])),
                                  True), False, False, 0)

        checkbox_parametrize_ligands = None
        entry_antechamber = None
        entry_parmchk2 = None
        ligand_names = []
        if free_ligands:
            ligand_names = sorted({residues[i].name for i in free_ligands})
            page_ligands = new_page("ligands", "Ligands")
            page_ligands.pack_start(label(
                "Ligands/non-standard residues found: {}. Parametrized automatically below (AM1-BCC charges via "
                "sqm, gaff/gaff2 types via antechamber, chosen in the Force field section) unless unchecked -- "
                "or uncheck and prepare them yourself with Extras > Prepare Ligand (Antechamber)... instead, "
                "adding the resulting .mol2/.frcmod pair to Additional files in the Force field section. "
                "Hydrogens and bond orders for them are built by this preparation step either way.".format(
                    ", ".join(ligand_names)),
                True), False, False, 0)
            checkbox_parametrize_ligands = Gtk.CheckButton(
                label="Parametrize automatically (AM1-BCC/gaff2, antechamber + sqm)")
            checkbox_parametrize_ligands.set_active(True)
            page_ligands.pack_start(checkbox_parametrize_ligands, False, False, 0)
            grid_ligand = Gtk.Grid(column_spacing=8, row_spacing=6)
            entry_antechamber = Gtk.Entry()
            entry_antechamber.set_text(
                self.main.vm_session.vm_config.gl_parameters.get("antechamber_command") or AR.find_antechamber_executable() or "")
            grid_ligand.attach(Gtk.Label(label="antechamber executable:", xalign=0), 0, 0, 1, 1)
            grid_ligand.attach(entry_antechamber, 1, 0, 1, 1)
            entry_parmchk2 = Gtk.Entry()
            entry_parmchk2.set_text(
                self.main.vm_session.vm_config.gl_parameters.get("parmchk2_command") or AR.find_parmchk2_executable() or "")
            grid_ligand.attach(Gtk.Label(label="parmchk2 executable:", xalign=0), 0, 1, 1, 1)
            grid_ligand.attach(entry_parmchk2, 1, 1, 1, 1)
            page_ligands.pack_start(grid_ligand, False, False, 0)

            def on_parametrize_toggled(widget):
                grid_ligand.set_sensitive(widget.get_active())
            checkbox_parametrize_ligands.connect("toggled", on_parametrize_toggled)

        page_solvation = new_page("solvation", "Solvation and ions")
        page_solvation.pack_start(label("Solvation and ions", True), False, False, 0)
        grid3 = Gtk.Grid(column_spacing=8, row_spacing=6)
        checkbox_solvate = Gtk.CheckButton(label="Solvate")
        grid3.attach(checkbox_solvate, 0, 0, 2, 1)
        combo_water = Gtk.ComboBoxText()
        self._populate_combo(combo_water, tleap_runner.list_leaprc_files("water."), preferred="water.tip3p")
        grid3.attach(Gtk.Label(label="Water model:", xalign=0), 0, 1, 1, 1)
        grid3.attach(combo_water, 1, 1, 1, 1)
        combo_box_type = Gtk.ComboBoxText()
        combo_box_type.append("box", "Rectangular box")
        combo_box_type.append("oct", "Truncated octahedron")
        combo_box_type.set_active_id("box")
        grid3.attach(Gtk.Label(label="Box type:", xalign=0), 0, 2, 1, 1)
        grid3.attach(combo_box_type, 1, 2, 1, 1)
        spin_buffer = Gtk.SpinButton.new_with_range(5.0, 30.0, 0.5)
        spin_buffer.set_value(10.0)
        grid3.attach(Gtk.Label(label="Buffer (A):", xalign=0), 0, 3, 1, 1)
        grid3.attach(spin_buffer, 1, 3, 1, 1)
        radio_ions_none = Gtk.RadioButton.new_with_label(None, "No ions")
        radio_ions_neutralize = Gtk.RadioButton.new_with_label_from_widget(radio_ions_none, "Neutralize")
        radio_ions_add = Gtk.RadioButton.new_with_label_from_widget(radio_ions_none, "Add")
        for k, w in enumerate((radio_ions_none, radio_ions_neutralize, radio_ions_add)):
            grid3.attach(w, 0, 4 + k, 2, 1)
        radio_ions_neutralize.set_active(True)
        combo_cation = Gtk.ComboBoxText()
        self._populate_combo(combo_cation, tleap_runner.COMMON_CATIONS)
        spin_n_cation = Gtk.SpinButton.new_with_range(0, 200, 1)
        combo_anion = Gtk.ComboBoxText()
        self._populate_combo(combo_anion, tleap_runner.COMMON_ANIONS)
        spin_n_anion = Gtk.SpinButton.new_with_range(0, 200, 1)
        grid_ions_add = Gtk.Grid(column_spacing=6)
        grid_ions_add.attach(combo_cation, 0, 0, 1, 1)
        grid_ions_add.attach(spin_n_cation, 1, 0, 1, 1)
        grid_ions_add.attach(combo_anion, 2, 0, 1, 1)
        grid_ions_add.attach(spin_n_anion, 3, 0, 1, 1)
        grid3.attach(grid_ions_add, 0, 7, 2, 1)
        grid_ions_add.set_sensitive(False)
        radio_ions_add.connect("toggled", lambda w: grid_ions_add.set_sensitive(w.get_active()))
        combo_water.set_sensitive(False)
        combo_box_type.set_sensitive(False)
        spin_buffer.set_sensitive(False)

        def on_solvate_toggled(widget):
            active = widget.get_active()
            combo_water.set_sensitive(active)
            combo_box_type.set_sensitive(active)
            spin_buffer.set_sensitive(active)
        checkbox_solvate.connect("toggled", on_solvate_toggled)
        page_solvation.pack_start(grid3, False, False, 0)

        page_output = new_page("output", "Output")
        grid4 = Gtk.Grid(column_spacing=8, row_spacing=6)
        box_work_folder = Gtk.Box()
        work_folder_chooser = FolderChooserButton(self.main, "folder", self.main.home)
        box_work_folder.pack_start(work_folder_chooser.btn, False, False, 0)
        scratch = os.environ.get("PDYNAMO3_SCRATCH")
        if scratch and os.path.isdir(scratch):
            work_folder_chooser.set_folder(folder=scratch)
        grid4.attach(Gtk.Label(label="Working folder:", xalign=0), 0, 0, 1, 1)
        grid4.attach(box_work_folder, 1, 0, 1, 1)
        name_entry = Gtk.Entry()
        name_entry.set_text("{}_AMBER".format(system.label or "system"))
        grid4.attach(Gtk.Label(label="New system name:", xalign=0), 0, 1, 1, 1)
        grid4.attach(name_entry, 1, 1, 1, 1)
        page_output.pack_start(grid4, False, False, 0)

        stack.set_visible_child_name("overview")

        # . "response" signal instead of dialog.run()'s blocking loop -- .run() grabs
        #   input for as long as it blocks, which would undo the modal=False above.
        #   A bad field re-shows this same handler's message and returns without
        #   destroying the dialog, so a mistake never discards what was already
        #   chosen (same behavior as the old retry loop, just non-blocking).
        def on_response(_dialog, response):
            if response != Gtk.ResponseType.OK:
                dialog.destroy()
                return
            tleap_command = entry_tleap.get_text().strip()
            work_folder = work_folder_chooser.get_folder()
            parametrize_ligands = checkbox_parametrize_ligands is not None and checkbox_parametrize_ligands.get_active()
            antechamber_command = entry_antechamber.get_text().strip() if entry_antechamber is not None else None
            parmchk2_command = entry_parmchk2.get_text().strip() if entry_parmchk2 is not None else None
            if not (tleap_command and os.path.isfile(tleap_command) and os.access(tleap_command, os.X_OK)):
                stack.set_visible_child_name("force_field")
                self.main.simple_dialog.info(msg="Please provide a valid path to the tleap executable (checked: "
                                                  "\"{}\").".format(tleap_command or "(empty)"))
                return
            if not work_folder:
                stack.set_visible_child_name("output")
                self.main.simple_dialog.info(msg="Please choose a working folder.")
                return
            if parametrize_ligands and not (antechamber_command and os.path.isfile(antechamber_command)
                                             and os.access(antechamber_command, os.X_OK)):
                stack.set_visible_child_name("ligands")
                self.main.simple_dialog.info(msg="Please provide a valid path to the antechamber executable "
                                                  "(checked: \"{}\"), or uncheck \"Parametrize "
                                                  "automatically\".".format(antechamber_command or "(empty)"))
                return
            if parametrize_ligands and not (parmchk2_command and os.path.isfile(parmchk2_command)
                                             and os.access(parmchk2_command, os.X_OK)):
                stack.set_visible_child_name("ligands")
                self.main.simple_dialog.info(msg="Please provide a valid path to the parmchk2 executable "
                                                  "(checked: \"{}\"), or uncheck \"Parametrize "
                                                  "automatically\".".format(parmchk2_command or "(empty)"))
                return
            if parametrize_ligands and combo_gaff_ff.get_active_text() in (None, "None"):
                stack.set_visible_child_name("force_field")
                self.main.simple_dialog.info(msg="Please pick \"Ligand force field\" (gaff or gaff2) to "
                                                  "parametrize ligands automatically.")
                return
            # . persisted the same way the plain tLeap window already does, so the
            #   path does not need to be found/typed again next time either window
            #   opens.
            self.main.vm_session.vm_config.gl_parameters["tleap_command"] = tleap_command
            if parametrize_ligands:
                self.main.vm_session.vm_config.gl_parameters["antechamber_command"] = antechamber_command
                self.main.vm_session.vm_config.gl_parameters["parmchk2_command"] = parmchk2_command

            from pdynamo import dyff_prep as DP
            if remove_cov is not None and remove_cov.get_active():
                DP.remove_residues(info, list(info["covalent"]))
            if store is not None:
                for k, row_ in enumerate(store):
                    info["metals"][k]["model"] = "bonded" if row_[3] == 0 else "ionic"
                    info["metals"][k]["charge"], info["metals"][k]["multiplicity"] = int(row_[4]), int(row_[5])

            options = {
                "complete": complete.get_active() if complete is not None else True,
                "ph": ph.get_value(),
                "protein_ff": combo_protein_ff.get_active_text(),
                "hessian_method": combo_hessian.get_active_text(),
                "charge_engine": combo_engine.get_active_text(),
                "xtb_command": entry_xtb.get_text().strip() or None,
                "orca_command": entry_orca.get_text().strip() or None,
                "extra_files": list(extra_files),
                "name": name_entry.get_text().strip() or "{}_AMBER".format(system.label or "system"),
                "work_folder": work_folder,
                "tleap_command": tleap_command,
                "parametrize_ligands": parametrize_ligands,
                "ligand_names": list(ligand_names),
                "gaff_ff": None if combo_gaff_ff.get_active_text() in (None, "None") else combo_gaff_ff.get_active_text(),
                "antechamber_command": antechamber_command,
                "parmchk2_command": parmchk2_command,
                "manual_bonds": list(manual_bonds),
            }
            if checkbox_solvate.get_active():
                options["solvate"] = {"water_model": (combo_water.get_active_text() or "water.tip3p")[len("water."):],
                                       "box_type": combo_box_type.get_active_id() or "box", "buffer": spin_buffer.get_value()}
            else:
                options["solvate"] = None
            if radio_ions_neutralize.get_active():
                options["ions"] = {"mode": "neutralize"}
            elif radio_ions_add.get_active():
                options["ions"] = {"mode": "add", "cation": combo_cation.get_active_text(),
                                    "n_cation": int(spin_n_cation.get_value()), "anion": combo_anion.get_active_text(),
                                    "n_anion": int(spin_n_anion.get_value())}
            else:
                options["ions"] = None
            dialog.destroy()
            self._build(system, info, options)

        dialog.connect("response", on_response)
        dialog.show_all()

    def _populate_combo(self, combo, items, preferred=None):
        combo.remove_all()
        active_index = 0
        for index, item in enumerate(items):
            combo.append_text(item)
            if preferred is not None and item == preferred:
                active_index = index
        if items:
            combo.set_active(active_index)

    # -------------------------------------------------------------------------
    #  P R E P A R E   ( raw structure -> clean pDynamo system )
    # -------------------------------------------------------------------------
    def _build(self, system, info, options):
        self.main.statusbar_main.push(1, "Prepare AMBER System: building {}...".format(options["name"]))

        def work():
            try:
                new_system, report = AMP.prepare_structure(info, label=options["name"],
                                                            complete_truncated=options["complete"], ph=options["ph"])
                GLib.idle_add(self._built, system, new_system, report, options, None)
            except Exception as error:
                traceback.print_exc()
                GLib.idle_add(self._built, system, None, None, options, str(error))
        threading.Thread(target=work, daemon=True).start()

    def _built(self, source, new_system, report, options, error):
        if error:
            self.main.simple_dialog.error(msg="Prepare AMBER System failed:\n{}".format(error[-800:]))
            return False
        if report.get("undefined"):
            self.main.simple_dialog.error(msg="Prepare AMBER System: {} atoms could not be given coordinates "
                                               "(their names do not match the residue templates); no system was "
                                               "created:\n{}".format(len(report["undefined"]), "\n".join(report["undefined"][:8])))
            return False
        folder = options["work_folder"]
        try:
            new_system = self.main.p_session.add_prepared_pdynamo_system(new_system, name=options["name"],
                                                                          tag="AMBER", working_folder=folder)
        except Exception as exc:
            traceback.print_exc()
            self.main.simple_dialog.error(msg="The structure was prepared but could not be added:\n{}".format(exc))
            return False
        vobject = next((v for v in self.main.vm_session.vm_objects_dic.values()
                         if getattr(v, "e_id", None) == new_system.e_id), None)
        if vobject is None:
            self.main.simple_dialog.error(msg="The prepared structure has no 3D object; cannot continue.")
            return False
        self.main.statusbar_main.push(1, "Prepare AMBER System: running the metal-site QM pipeline...")
        threading.Thread(target=self._assemble, args=(new_system, vobject, report, options), daemon=True).start()
        return False

    # -------------------------------------------------------------------------
    #  A S S E M B L E   ( metal-site QM -> tleap )
    # -------------------------------------------------------------------------
    def _assemble(self, system, vobject, report, options):
        try:
            result = self._run_pipeline(system, vobject, report, options)
            GLib.idle_add(self._assembled, system, result, None)
        except Exception as error:
            traceback.print_exc()
            GLib.idle_add(self._assembled, system, None, str(error))

    def _run_pipeline(self, system, vobject, report, options):
        folder = options["work_folder"]
        os.makedirs(folder, exist_ok=True)
        pdb_path = os.path.join(folder, options["name"] + "_input.pdb")
        export_special_PDB(vobject=vobject, frame=-1, output=pdb_path)

        # . a metal residue's own PDB line can come out with a chain-ID field
        #   WIDER than the usual single character (its own segment label,
        #   observed on 1ZNF's Zn, 2026-11-21), which shifts every column
        #   after it -- tleap's strict column reader then silently loads a
        #   GARBLED coordinate for that one atom instead of erroring (confirmed
        #   on a real run: the saved Zn ended up at (x, 0.0, 8.0), nowhere near
        #   its donors). Rebuilt from the real, known-good coordinate before
        #   anything else (TER insertion, renaming) touches this file.
        metal_fixes = [(s["metal_index"], system.coordinates3[s["metal_index"], 0], system.coordinates3[s["metal_index"], 1],
                        system.coordinates3[s["metal_index"], 2], s["element"])
                       for s in report.get("metal_sites", []) if s.get("metal_index") is not None]
        if metal_fixes:
            AMP.fix_malformed_atom_lines(pdb_path, metal_fixes)

        tleap_runner.insert_ter_records(pdb_path)

        bonded_sites = [s for s in report.get("metal_sites", []) if s["model"] == "bonded" and s.get("metal_index") is not None]
        extra_files = list(options["extra_files"])
        bonds = []
        notes = []
        warnings_out = []
        used_residue_names = set()

        # . a metal residue right after the protein, in the SAME chain, gets no TER
        #   from insert_ter_records() above (it only looks at chain-ID/solvent
        #   boundaries) -- tleap then needs the LAST protein residue's own TER to
        #   apply its C-terminal (OXT) variant. Done for every metal site (bonded
        #   or ionic), before anything else reads this PDB.
        all_metal_indices = [s["metal_index"] for s in report.get("metal_sites", []) if s.get("metal_index") is not None]
        if all_metal_indices:
            AMP.insert_ter_before_atoms(pdb_path, all_metal_indices)

        # . ordinary ligands/non-standard residues (antechamber, AM1-BCC/gaff2 by
        #   default) -- done early, before the metal-site atom-type probe below:
        #   that probe's own "saveamberparm refuses the whole unit while even one
        #   atom anywhere is untyped" problem (see derive_atom_types()'s docstring)
        #   applies just as much to an unparametrized ligand as to the metal itself.
        if options.get("parametrize_ligands") and options.get("ligand_names"):
            ligand_groups = AMP.ligand_atom_groups(vobject, options["ligand_names"])
            ligand_first_atoms = []
            for residue_name, atom_indices in ligand_groups.items():
                ligand_pdb = os.path.join(folder, residue_name + "_ligand.pdb")
                AMP.write_ligand_subset_pdb(vobject, atom_indices, residue_name, ligand_pdb)
                net_charge = int(sum(int(getattr(system.atoms[i], "formalCharge", 0) or 0) for i in atom_indices))
                output_mol2 = os.path.join(folder, residue_name + ".mol2")
                result = AR.run_antechamber(
                    input_path=ligand_pdb, output_mol2_path=output_mol2, charge_method="bcc", net_charge=net_charge,
                    multiplicity=1, residue_name=residue_name, atom_type=options["gaff_ff"],
                    antechamber_command=options["antechamber_command"], workdir=folder, input_format="pdb")
                if not result["ok"]:
                    raise RuntimeError('antechamber failed for ligand "{}" (net charge {:+d}):\n{}'.format(
                        residue_name, net_charge, (result["stdout"] + result["stderr"])[-1200:]))
                output_frcmod = os.path.join(folder, residue_name + ".frcmod")
                result2 = AR.run_parmchk2(mol2_path=result["mol2"], output_frcmod_path=output_frcmod,
                                          atom_type=options["gaff_ff"], parmchk2_command=options["parmchk2_command"],
                                          workdir=folder)
                if not result2["ok"]:
                    raise RuntimeError('parmchk2 failed for ligand "{}":\n{}'.format(
                        residue_name, (result2["stdout"] + result2["stderr"])[-1200:]))
                extra_files += [result["mol2"], result2["frcmod"]]
                ligand_first_atoms.append(atom_indices[0])
                notes.append('ligand "{}": {} atom(s), net charge {:+d}, AM1-BCC/{}'.format(
                    residue_name, len(atom_indices), net_charge, options["gaff_ff"]))
            if ligand_first_atoms:
                AMP.insert_ter_before_atoms(pdb_path, ligand_first_atoms)

        # . tleap's own `bond mol.<N>.<name>` addressing numbers residues
        #   SEQUENTIALLY by what is actually present in the file (confirmed on
        #   a real tleap run, 1ZNF, 2026-11-21: "Creating new UNIT for residue:
        #   ZN sequence: 26", not the system's own residue index 27) -- NOT by
        #   each atom's own vismol .residue.index, which keeps its ORIGINAL
        #   value with a gap wherever a covalent-cap residue was removed
        #   (dyff_prep.remove_residues(), used for e.g. an ACE/NH2 cap). Built
        #   once, right after exporting the PDB: a rename (donor-variant,
        #   ionic-element) only relabels a residue's own text, it never changes
        #   which atoms belong together, so the residue POSITIONS stay valid
        #   for every edit this function makes afterwards.
        residue_of = AMP.pdb_residue_sequence(pdb_path)

        for i, j in options.get("manual_bonds", []):
            if i not in residue_of or j not in residue_of:
                warnings_out.append("manual bond {} - {}: one of the two atoms was removed from the "
                                     "prepared structure (e.g. by \"Remove covalently bound residues\") "
                                     "and was skipped.".format(i, j))
                continue
            atom_i, atom_j = vobject.atoms[i], vobject.atoms[j]
            bonds.append(((residue_of[i], atom_i.name), (residue_of[j], atom_j.name)))
            notes.append("manual bond: {} - {}".format(_atom_label(atom_i), _atom_label(atom_j)))

        if bonded_sites:
            for site in bonded_sites:
                for d in site["donors"]:
                    if d["bonded"] and d["index"] is not None:
                        donor_atom = vobject.atoms[d["index"]]
                        # . a plain "HIS"/"CYS"/"LYS" does not tell tleap which
                        #   tautomer/protonation state is present; the donor atom
                        #   itself is the one with no proton (apply_site_protonation()
                        #   already removed it) -- rename to the AMBER variant whose
                        #   template actually matches, BEFORE the atom-type probe
                        #   below reads this same file.
                        variant = AMP.donor_residue_variant(donor_atom.residue.name, d["atom"])
                        if variant:
                            AMP.rename_pdb_residue(pdb_path, donor_atom.residue.index, variant)

            # . PASS 1: Hessian + bond/angle fit for every bonded site, in LOCAL
            #   (fragment) terms only -- the REAL AMBER type of anything other
            #   than the metal itself is not known yet (that is what PASS 2,
            #   below, uses the atom-type probe for). Collects, across every
            #   site, every atom (besides the metal) that actually appears in a
            #   bond or angle term -- NOT just the donors themselves: a donor-
            #   centred angle M-donor-X (e.g. Zn-SG-CB) needs CB's own type too,
            #   and that is not one of the "donors" dyff_prep.build() reports
            #   (confirmed missing on a real tleap run, 1ZNF, 2026-11-21: "Could
            #   not find angle parameter for atom types: CT-SH-ZN" -- the CB/CT
            #   side had silently had no type available to look up at all).
            site_qm = []
            needed_positions = {}
            for site in bonded_sites:
                donors = [d for d in site["donors"] if d["bonded"] and d["index"] is not None]
                if not donors:
                    continue
                fragment = AMP.metal_fragment(system, site["metal_index"], [d["index"] for d in donors], shell=1)
                metal_local = fragment["atoms"].index(site["metal_index"])
                cap_locals = [k for k, p in enumerate(fragment["parent_index"]) if p < 0]
                # . the fragment's OWN net charge (metal + donor residues' own formal charges,
                #   e.g. a deprotonated Cys thiolate) -- not just the metal's own oxidation
                #   state -- same quantity build_subsystem() already computes for exactly this
                #   purpose (fragment["charge"]), consistent with how DYFF's own fragment-based
                #   Hessian/RESP calls use it elsewhere in this codebase.
                fragment_charge = fragment["charge"]
                xyz_opt, hessian = AMP.run_hessian(fragment, options["hessian_method"], fragment_charge,
                                                    site["multiplicity"], folder, xtb_command=options["xtb_command"],
                                                    orca_command=options["orca_command"], fixed=cap_locals,
                                                    log_dir=folder)
                bond_terms, angle_terms, warns = AMP.metal_bond_angle_terms(
                    hessian, xyz_opt, fragment["bonds"], metal_local,
                    [fragment["atoms"].index(d["index"]) for d in donors])
                resp_charge, rrms = AMP.metal_resp_charge(fragment, metal_local, fragment_charge, site["multiplicity"],
                                                           engine=options["charge_engine"], workdir=folder)
                warnings_out += ["{}: {}".format(site["metal"], w) for w in warns]
                site_qm.append({"site": site, "fragment": fragment, "metal_local": metal_local,
                                "bond_terms": bond_terms, "angle_terms": angle_terms,
                                "resp_charge": resp_charge, "rrms": rrms})
                locals_needed = {other for other, _r0, _k in bond_terms}
                for a_local, b_local, c_local, *_rest in angle_terms:
                    locals_needed |= {a_local, b_local, c_local}
                locals_needed.discard(metal_local)
                for local_index in locals_needed:
                    system_index = fragment["atoms"][local_index]
                    needed_positions[system_index] = vobject.atoms[system_index].name

            # . every metal residue (bonded or ionic) is still present in pdb_path
            #   with none of its real parameters yet -- tleap's saveamberparm
            #   refuses to write ANY topology, not even a partial one, while a
            #   single atom anywhere in the unit is untyped (confirmed on a real
            #   run, 1ZNF, 2026-11-21), so a trivial placeholder (mass + a generic
            #   Lennard-Jones radius, no bonds, charge 0) goes in for the probe
            #   only -- its own numbers are irrelevant, it exists purely so the
            #   protein's OTHER atoms can be typed and written out at all.
            probe_extra_files = []
            probe_residue_names = set()
            for k, site in enumerate(report.get("metal_sites", [])):
                if site.get("metal_index") is None:
                    continue
                metal_atom = vobject.atoms[site["metal_index"]]
                # . the .mol2's FILE BASENAME is what tleap's loadpdb actually
                #   matches against the PDB's own residue name (see
                #   tleap_runner.build_tleap_script's docstring) -- it must be
                #   this metal's real residue name, not an arbitrary one, or
                #   tleap never associates the placeholder with it at all and
                #   the "Checking Unit" abort this exists to avoid still
                #   happens. Two sites sharing one element/name reuse the same
                #   placeholder (harmless -- the probe never uses its numbers).
                residue_name = metal_atom.residue.name.strip()[:3] or site["element"][:2].upper()
                if residue_name in probe_residue_names:
                    continue
                probe_residue_names.add(residue_name)
                placeholder_type = "M{}".format(len(probe_residue_names))
                xyz = [system.coordinates3[site["metal_index"], c] for c in range(3)]
                mol2_path = os.path.join(folder, residue_name + ".mol2")
                frcmod_path = os.path.join(folder, residue_name + ".frcmod")
                AMP.write_metal_mol2(mol2_path, residue_name, placeholder_type, xyz, 0.0, atom_name=metal_atom.name)
                AMP.write_metal_frcmod(frcmod_path, placeholder_type, site["element"], [], [], 1.5, 0.05,
                                       comment="probe placeholder, not used in the real build")
                probe_extra_files += [mol2_path, frcmod_path]

            donor_positions = list(needed_positions.items())
            # . ligand .mol2/.frcmod files (already parametrized above, if any) are
            #   included here too -- otherwise the probe hits the exact same "one
            #   untyped atom aborts the whole saveamberparm" problem on THEM instead.
            atom_types = AMP.derive_atom_types(pdb_path, options["protein_ff"], options.get("gaff_ff"), options["tleap_command"],
                                                folder, donor_positions,
                                                extra_files=probe_extra_files + extra_files) if donor_positions else {}

            # . PASS 2: now that every non-metal atom's real AMBER type is known,
            #   assemble each site's BOND/ANGL lines and write its .mol2/.frcmod.
            for entry in site_qm:
                site = entry["site"]
                fragment = entry["fragment"]
                metal_local = entry["metal_local"]
                bond_terms = entry["bond_terms"]
                angle_terms = entry["angle_terms"]
                resp_charge, rrms = entry["resp_charge"], entry["rrms"]
                donors = [d for d in site["donors"] if d["bonded"] and d["index"] is not None]

                element = site["element"]
                atom_type = element[:2].upper()

                def real_type(local_index):
                    """ The metal's own new type at its own local index, otherwise
                        the real AMBER type derived by derive_atom_types(). """
                    if local_index == metal_local:
                        return atom_type
                    return atom_types.get(fragment["atoms"][local_index])

                bond_lines = []
                for other_local, r0, k in bond_terms:
                    other_type = real_type(other_local)
                    if other_type:
                        bond_lines.append((other_type, r0, k))
                angle_lines = []
                for a_local, b_local, c_local, theta0, k, is_default in angle_terms:
                    ta, tb, tc = real_type(a_local), real_type(b_local), real_type(c_local)
                    if ta and tb and tc:
                        angle_lines.append((ta, tb, tc, theta0, k, is_default))

                vdw = AMP.ion_nonbon_params(element, site["charge"],
                                             (options["solvate"]["water_model"] if options["solvate"] else "tip3p")) \
                    or (1.5, 0.05)
                metal_xyz = [system.coordinates3[site["metal_index"], k] for k in range(3)]
                metal_atom_for_name = vobject.atoms[site["metal_index"]]
                residue_name = metal_atom_for_name.residue.name.strip()[:3] or atom_type
                metal_pdb_name = metal_atom_for_name.name
                if residue_name in used_residue_names:
                    # . two "bonded" sites of the same element would otherwise share one
                    #   PDB residue name -- tleap would then apply whichever one's .mol2/
                    #   .frcmod was loaded LAST to every residue of that name, silently
                    #   wrong for the other site(s). Disambiguate: a short, distinct name,
                    #   and rename this site's own PDB atom/residue to match (the explicit
                    #   `bond` command below must then use this NEW name too, not the
                    #   vismol object's own .name, which the in-place PDB edit does not
                    #   update).
                    new_name = "{}{}".format(atom_type[:2], len(used_residue_names) + 1)[:3]
                    _rename_pdb_atom(pdb_path, site["metal_index"], new_name)
                    warnings_out.append("{}: renamed to \"{}\" in the prepared PDB to tell it apart from another "
                                         "{} site (tleap matches residues by name).".format(site["metal"], new_name, element))
                    residue_name = new_name
                    metal_pdb_name = new_name
                used_residue_names.add(residue_name)
                mol2_path = os.path.join(folder, residue_name + ".mol2")
                frcmod_path = os.path.join(folder, residue_name + ".frcmod")
                AMP.write_metal_mol2(mol2_path, residue_name, atom_type, metal_xyz, resp_charge, atom_name=metal_pdb_name)
                AMP.write_metal_frcmod(frcmod_path, atom_type, element, bond_lines, angle_lines, vdw[0], vdw[1],
                                       comment="{} site, RESP rrms {:.3f}, Hessian {}".format(
                                           site["metal"], rrms, options["hessian_method"]))
                extra_files += [mol2_path, frcmod_path]
                for d in donors:
                    donor_atom = vobject.atoms[d["index"]]
                    bonds.append(((residue_of[site["metal_index"]], metal_pdb_name),
                                  (residue_of[d["index"]], donor_atom.name)))
                notes.append("{}: bonded ({} donor(s), RESP charge {:+.3f} e, rrms {:.3f})".format(
                    site["metal"], len(donors), resp_charge, rrms))

        for site in report.get("metal_sites", []):
            if site["model"] != "ionic" or site.get("metal_index") is None:
                continue
            element = site["element"]
            key = (element, site["charge"])
            if key not in AMP.TRANSITION_METAL_IONS:
                warnings_out.append("{}: no AMBER ion parameters for {} {:+d} -- left untouched in the PDB; "
                                     "tleap will likely fail to type it.".format(site["metal"], element, site["charge"]))
                continue
            pdb_name, _lib_name, _charge = AMP.TRANSITION_METAL_IONS[key]
            _rename_pdb_atom(pdb_path, site["metal_index"], pdb_name)
            water_model = options["solvate"]["water_model"] if options["solvate"] else "tip3p"
            ion_frcmod = AMP.ion_frcmod_path(water_model)
            if ion_frcmod:
                # . AMBER's own name ("frcmod.ions234lm_126_<water>") has no ".frcmod"
                #   SUFFIX -- tleap_runner.build_tleap_script's extra_files dispatch picks
                #   loadamberparams vs. loadoff by file extension, so it would silently
                #   skip this file under its real name. Copied once per run under a
                #   name that does end in ".frcmod".
                copied = os.path.join(folder, "ions_{}.frcmod".format(water_model))
                if not os.path.isfile(copied):
                    shutil.copyfile(ion_frcmod, copied)
                extra_files.append(copied)
            notes.append("{}: ionic ({})".format(site["metal"], pdb_name))

        # . atomic_ions.lib (AMBER's own ion templates, needed for an "ionic"
        #   site's residue name -- e.g. a Ca2+ "CA" unit) is NOT added as an
        #   extra_files loadoff here on purpose: tleap_runner.build_tleap_script
        #   already sources leaprc.water.tip3p unconditionally (it loads
        #   atomic_ions.lib itself), which happens BEFORE any extra_files are
        #   read. Adding a second, explicit loadoff of the same file here would
        #   run AFTER a "bonded" site's own custom mol2 unit (also loaded from
        #   extra_files, same list) -- confirmed on a real tleap run (8TLN,
        #   2026-11-22, Zn "bonded" + 4 Ca "ionic" together): atomic_ions.lib
        #   also defines a unit literally named "ZN" (AMBER's own ion
        #   template, type "Zn2+"), so this second loadoff SILENTLY
        #   OVERWROTE the custom "ZN" variable our own loadmol2 had just
        #   defined, losing its bonded parametrization entirely ("Could not
        #   find bond parameter for atom types: NB - Zn2+" -- the real
        #   custom unit's own frcmod names its bonds "NB-ZN", never
        #   "NB-Zn2+", because it was never actually the active unit).

        script = tleap_runner.build_tleap_script(
            pdb_path, protein_ff=options["protein_ff"], gaff_ff=options.get("gaff_ff"), extra_files=extra_files, bonds=bonds,
            solvate=options["solvate"], ions=options["ions"], output_basename=options["name"])
        result = tleap_runner.run_tleap(script, workdir=options["work_folder"], tleap_command=options["tleap_command"],
                                        output_basename=options["name"])
        return {"tleap": result, "script": script, "notes": notes, "warnings": warnings_out}

    def _assembled(self, system, result, error):
        if error:
            self.main.simple_dialog.error(msg="Prepare AMBER System: the metal-site/tleap step failed:\n{}".format(error[-1500:]))
            return False
        tleap_result = result["tleap"]
        if not tleap_result["ok"]:
            self.main.simple_dialog.error_details(
                parent=dialog_parent(self.main),
                msg="tleap did not produce a valid AMBER system (prmtop/inpcrd).",
                details=result["script"] + "\n\n----- tleap output -----\n\n" + tleap_result["stdout"] + tleap_result["stderr"],
                title="tLeap Error")
            return False
        try:
            self.main.p_session.load_a_new_pDynamo_system_from_dict(
                input_files={"amber_prmtop": tleap_result["prmtop"], "coordinates": tleap_result["inpcrd"]},
                system_type=0, name=system.label + "_tleap", tag="AMBER",
                working_folder=os.path.dirname(tleap_result["prmtop"]))
        except Exception as error:
            traceback.print_exc()
            self.main.simple_dialog.info(msg="tleap succeeded, but the resulting system could not be imported:\n{}".format(error))
            return False
        text = "Prepare AMBER System: done. " + "; ".join(result["notes"]) + "."
        for w in result["warnings"]:
            text += " WARNING: " + w
        self.main.bottom_notebook.status_teeview_add_new_item(message=text, system=system)
        self.main.statusbar_main.push(1, text)
        return False


def _rename_pdb_atom(pdb_path, atom_index, new_name):
    """ In-place: renames the PDB atom-name column (and residue-name column
        to the same short name) of the atom at this 0-based SYSTEM atom
        index -- used for an "ionic" metal site, so its residue matches
        one of AMBER's own atomic_ions.lib entries by name, and for
        disambiguating two "bonded" sites of the same element.

        Matched by PDB SERIAL NUMBER (atom_index + 1, columns 7-11), not
        by residue number -- a one-atom metal residue can have a WIDER
        chain-ID field than the usual single letter (observed on 1ZNF's
        Zn, 2026-11-21: its own two-character segment label), which shifts
        the residue-number columns on that one line; the serial number is
        unaffected, since it always comes first. The write itself only
        touches columns 12-20 (atom name, altloc, residue name), all
        BEFORE the chain field, so it is unaffected by that same quirk. """
    serial = int(atom_index) + 1
    with open(pdb_path) as handle:
        lines = handle.readlines()
    out = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            try:
                this_serial = int(line[6:11])
            except ValueError:
                this_serial = None
            if this_serial == serial:
                line = line[:12] + " {:<3s}".format(new_name) + line[16:17] + "{:<3s}".format(new_name) + line[20:]
        out.append(line)
    with open(pdb_path, "w") as handle:
        handle.writelines(out)
