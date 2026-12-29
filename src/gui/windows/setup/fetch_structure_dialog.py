#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  File > Fetch Structure...: downloads a structure from the PDB (by PDB id) or the
#  AlphaFold DB (by UniProt accession) and opens it as File > Open would.
#  The download runs in its own thread; the load and any error dialog run back in
#  the GTK main loop.
import threading

from gi.repository import GLib, Gtk

from util.structure_fetch import FetchError, fetch, parse_pdb_id, parse_uniprot_id

SOURCES = [
    ("pdb", "PDB id (RCSB), e.g. 1AKI"),
    ("alphafold", "AlphaFold DB, UniProt accession, e.g. P69905"),
]


def _message(main, text, secondary, kind=Gtk.MessageType.ERROR):
    dialog = Gtk.MessageDialog(transient_for=main.window, modal=True,
                               message_type=kind, buttons=Gtk.ButtonsType.OK, text=text)
    dialog.format_secondary_text(secondary)
    dialog.run()
    dialog.destroy()


def open_fetch_structure_dialog(main):
    """Shows the Fetch Structure dialog. `main` is the MainWindow."""
    dialog = Gtk.Dialog(title="Fetch Structure", transient_for=main.window, modal=True)
    dialog.set_default_size(460, -1)
    dialog.add_buttons("Cancel", Gtk.ResponseType.CANCEL, "Fetch", Gtk.ResponseType.OK)
    dialog.set_default_response(Gtk.ResponseType.OK)

    box = dialog.get_content_area()
    box.set_spacing(8)
    box.set_border_width(12)

    grid = Gtk.Grid(column_spacing=10, row_spacing=8)
    box.pack_start(grid, True, True, 0)

    grid.attach(Gtk.Label(label="Source:", xalign=0), 0, 0, 1, 1)
    source_combo = Gtk.ComboBoxText()
    for _, label in SOURCES:
        source_combo.append_text(label)
    source_combo.set_active(0)
    grid.attach(source_combo, 1, 0, 1, 1)

    grid.attach(Gtk.Label(label="Identifier:", xalign=0), 0, 1, 1, 1)
    entry = Gtk.Entry()
    entry.set_placeholder_text("PDB id or UniProt accession")
    entry.set_activates_default(True)
    entry.set_hexpand(True)
    grid.attach(entry, 1, 1, 1, 1)

    note = Gtk.Label(label="Downloads go to ~/.easyhybrid/fetched/ and open as a new system.",
                     xalign=0, wrap=True)
    note.get_style_context().add_class("dim-label")
    grid.attach(note, 0, 2, 2, 1)

    dialog.show_all()
    response = dialog.run()
    source = SOURCES[source_combo.get_active()][0]
    identifier = entry.get_text().strip()
    dialog.destroy()

    if response != Gtk.ResponseType.OK:
        return

    # Validate here so a typo is reported at once, not after a network round trip.
    try:
        if source == "pdb":
            identifier = parse_pdb_id(identifier)
        else:
            identifier = parse_uniprot_id(identifier)
    except FetchError as error:
        _message(main, "Invalid identifier", str(error))
        return

    def worker():
        try:
            path = fetch(source, identifier)
        except FetchError as error:
            GLib.idle_add(_message, main, "Could not fetch {}".format(identifier), str(error))
            return
        GLib.idle_add(_load, main, path)

    threading.Thread(target=worker, daemon=True).start()


def _load(main, path):
    """Runs in the GTK main loop: opens the downloaded file as File > Open does."""
    main.vm_session.load(path)
    return False
