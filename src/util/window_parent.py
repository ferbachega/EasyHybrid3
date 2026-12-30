#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: attaching secondary windows to the main window
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      How each kind of EasyHybrid window relates to the others:
#
#      make_independent()  work windows (simulations, analyses, managers, setups that stay
#                          open): their own entry in the taskbar, minimised, raised and
#                          stacked on their own. Window managers treat a transient child
#                          as a dialog: no taskbar entry, no minimise button, and raising
#                          one brings the main window and all its other children along.
#      attach_to_main()    small palettes that act on the 3D view and must stay above it.
#      dialog_parent()     the parent for a message or file dialog: the window the user is
#                          working in. With the main window as the parent, the dialog could
#                          open behind the window that asked for it.
#
def attach_to_main(window, main):
    """ Make `window` a transient child of the main window of `main`
        (the object that has a `.window` attribute, as every EasyHybrid
        session object does). Does nothing when there is no main window
        to attach to, e.g. in a unit test. Returns `window`.
    """
    parent = getattr(main, "window", None)
    if parent is not None and window is not None:
        window.set_transient_for(parent)
    return window


def make_independent(window):
    """ Make `window` (a Gtk.Window or Gtk.Dialog, before it is shown) a normal window
        of the desktop, not tied to the main one. Returns `window`. """
    from gi.repository import Gdk
    window.set_transient_for(None)
    window.set_type_hint(Gdk.WindowTypeHint.NORMAL)
    window.set_skip_taskbar_hint(False)
    return window


def dialog_parent(main=None, widget=None):
    """ The parent window for a dialog: the window that contains `widget`, else the
        EasyHybrid window that has the focus, else the main window (or None). """
    from gi.repository import Gtk
    if widget is not None:
        top = widget.get_toplevel()
        if isinstance(top, Gtk.Window) and top.get_visible():
            return top
    for window in Gtk.Window.list_toplevels():
        if window.is_active() and window.get_visible():
            return window
    return getattr(main, "window", None)
