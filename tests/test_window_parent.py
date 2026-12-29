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
