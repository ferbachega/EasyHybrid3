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
#      attach_to_main() makes a secondary window a transient child of the
#      main EasyHybrid window. The window manager then keeps it above its
#      parent, minimises it with the parent and stacks it correctly against
#      the other EasyHybrid windows -- without the "always on top" flag,
#      which put every such window above all the others, so popups opened
#      later could end up hidden behind them.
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
