#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
#  Own window that follows a DYFF preparation while it runs: the xTB steps reported
#  through the progress callback (residue_library.rest_parameters' say), the elapsed
#  time, the log folder, and the final result or error. It does not block EasyHybrid.
#  Hiding it does not stop the job; show() brings it back (the main window calls it
#  when the user tries to use a locked system).
#

import os
import subprocess
import time

from gi.repository import GLib, Gtk, Pango


class DYFFProgressWindow:
    """ One window per DYFF job. All methods must run in the GTK main loop
        (the worker thread hands its messages over with GLib.idle_add). """

    def __init__(self, main, system_label, folder=None):
        self.main = main
        self.label = system_label
        self.folder = folder
        self.started = time.time()
        self.finished = False
        self.window = Gtk.Window(title="DYFF preparation: {}".format(system_label))
        self.window.set_default_size(760, 440)
        try:
            self.window.set_transient_for(main.window)
        except Exception:
            pass
        self.window.connect("delete-event", self._on_delete)

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin=12)
        self.header = Gtk.Label(xalign=0)
        self.header.set_markup("<b>Preparing \"{}\"</b> — running".format(GLib.markup_escape_text(system_label)))
        box.pack_start(self.header, False, False, 0)

        self.elapsed = Gtk.Label(xalign=0)
        self.elapsed.get_style_context().add_class("dim-label")
        box.pack_start(self.elapsed, False, False, 0)

        self.note = Gtk.Label(xalign=0, wrap=True)
        self.note.set_text("The system is locked until this finishes: export and simulations "
                           "wait for the parameters. The rest of EasyHybrid stays usable.")
        self.note.get_style_context().add_class("dim-label")
        box.pack_start(self.note, False, False, 0)

        self.buffer = Gtk.TextBuffer()
        self.textview = Gtk.TextView(buffer=self.buffer, editable=False, cursor_visible=False,
                                     wrap_mode=Gtk.WrapMode.WORD_CHAR)
        self.textview.override_font(Pango.FontDescription("monospace 10"))
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.AUTOMATIC, Gtk.PolicyType.AUTOMATIC)
        scroll.add(self.textview)
        box.pack_start(scroll, True, True, 0)

        row = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=8)
        self.button_logs = Gtk.Button(label="Open log folder")
        self.button_logs.connect("clicked", self._on_open_logs)
        self.button_logs.set_sensitive(bool(folder))
        row.pack_start(self.button_logs, False, False, 0)
        self.button_close = Gtk.Button(label="Hide")
        self.button_close.connect("clicked", lambda *_: self.window.hide())
        row.pack_end(self.button_close, False, False, 0)
        box.pack_start(row, False, False, 0)

        self.window.add(box)
        self.window.show_all()
        self.add("started: xTB and the residue library are running; this window follows the steps.")
        GLib.timeout_add(1000, self._tick)

    def add(self, text):
        """ One timestamped line in the report. """
        stamp = time.strftime("%H:%M:%S")
        self.buffer.insert(self.buffer.get_end_iter(), "{}  {}\n".format(stamp, text))
        mark = self.buffer.create_mark(None, self.buffer.get_end_iter(), False)
        self.textview.scroll_to_mark(mark, 0.0, False, 0.0, 1.0)

    def finish(self, message):
        """ The job ended without error: the result line and the summary. """
        self.finished = True
        self.header.set_markup("<b>\"{}\" is ready</b>".format(GLib.markup_escape_text(self.label)))
        self.note.set_text("The system is unlocked: export and simulations are available.")
        self.add("done: " + message)
        self._tick()

    def fail(self, error):
        """ The job ended with an error: the system stays locked. """
        self.finished = True
        self.header.set_markup("<b>Failed</b> — the parameters were not applied")
        self.note.set_text("The system stays locked (its force field is incomplete). Remove it or prepare it again.")
        self.add("ERROR: " + str(error)[-1500:])
        self._tick()

    def show(self):
        self.window.show_all()
        self.window.present()
        GLib.timeout_add(1000, self._tick)

    def _tick(self):
        if not self.window.get_visible():
            return False
        seconds = int(time.time() - self.started)
        self.elapsed.set_text("elapsed {:d} min {:02d} s".format(seconds // 60, seconds % 60)
                              if not self.finished else "finished after {:d} min {:02d} s".format(seconds // 60, seconds % 60))
        return not self.finished

    def _on_open_logs(self, *_):
        if self.folder and os.path.isdir(self.folder):
            subprocess.Popen(["xdg-open", self.folder])

    def _on_delete(self, *_):
        self.window.hide()
        return True
