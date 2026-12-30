""" attach_to_main(): secondary windows become transient children of the main window
    (not 'always on top'). GTK-free: the window and the parent are stubs. """
import types
from unittest import mock

from util.window_parent import attach_to_main


def test_attaches_as_transient_of_main_window():
    parent = object()
    window = mock.Mock()
    result = attach_to_main(window, types.SimpleNamespace(window=parent))
    window.set_transient_for.assert_called_once_with(parent)
    window.set_keep_above.assert_not_called()
    assert result is window


def test_no_main_window_is_a_no_op():
    window = mock.Mock()
    attach_to_main(window, None)
    attach_to_main(window, types.SimpleNamespace())
    window.set_transient_for.assert_not_called()
    window.set_keep_above.assert_not_called()


def _gtk():
    import pytest
    gi = pytest.importorskip("gi")
    gi.require_version("Gtk", "3.0")
    from gi.repository import Gdk, Gtk
    if not Gtk.init_check([])[0]:
        pytest.skip("no display")
    return Gtk, Gdk


def test_independent_window_is_a_normal_window():
    from util.window_parent import make_independent
    Gtk, Gdk = _gtk()
    main, window = Gtk.Window(), Gtk.Dialog()
    window.set_transient_for(main)
    assert make_independent(window) is window
    assert window.get_transient_for() is None
    assert window.get_type_hint() == Gdk.WindowTypeHint.NORMAL
    assert not window.get_skip_taskbar_hint()
    window.destroy(), main.destroy()


def test_dialog_opens_over_the_window_of_its_button():
    from util.window_parent import dialog_parent
    Gtk, _Gdk = _gtk()
    main = types.SimpleNamespace(window=Gtk.Window())
    asking, button = Gtk.OffscreenWindow(), Gtk.Button()
    asking.add(button)
    asking.show_all()
    assert dialog_parent(main, widget=button) is asking
    # nothing focused and no widget: the main window
    assert dialog_parent(main) is main.window
    # a button not placed in a window yet
    assert dialog_parent(main, widget=Gtk.Button()) is main.window
    asking.destroy(), main.window.destroy()


def test_no_work_window_is_tied_to_the_main_window():
    """ New windows should use make_independent() (or attach_to_main() for a small palette). """
    import os
    import re
    root = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src", "gui")
    allowed = {"dyff_progress_window.py", "recover_sessions_window.py", "main_window.py"}
    found = []
    for folder, _dirs, files in os.walk(root):
        for name in files:
            if name.endswith(".py") and name not in allowed:
                with open(os.path.join(folder, name), encoding="utf-8") as f:
                    if re.search(r"^[^#\n]*window\.set_transient_for", f.read(), re.M):
                        found.append(name)
    assert not found
