"""Tests for automation/journal.py: which commands are kept, and the script they produce."""
import os
import subprocess
import sys

import pytest

SRC = os.path.join(os.path.dirname(__file__), "..", "src")
sys.path.insert(0, SRC)

from automation import journal  # noqa: E402


@pytest.fixture(autouse=True)
def fresh():
    journal.clear()
    yield
    journal.clear()


def test_read_only_commands_are_not_kept():
    journal.record("state", {})
    journal.record("screenshot", {"path": "x.png"})
    journal.record("atoms", {"obj": 1})
    assert journal.steps() == []


def test_changing_commands_are_kept_in_order_without_wait():
    journal.record("new_system", {"coordinates": "/a/b.mol", "force_field": "opls", "name": "bALA"})
    journal.record("optimize", {"obj": 0, "wait": False})
    names = [s["method"] for s in journal.steps()]
    assert names == ["new_system", "optimize"]
    assert "wait" not in journal.steps()[1]["params"]


def test_script_replays_steps_and_waits_for_simulations(tmp_path):
    journal.record("new_system", {"coordinates": "/a/b.mol", "force_field": "opls", "name": "bALA"})
    journal.record("optimize", {"obj": 0})
    out = tmp_path / "replay.py"
    count = journal.export(str(out))
    assert count == 2
    text = out.read_text()
    assert 'eh.call(\'new_system\', coordinates=\'/a/b.mol\', force_field=\'opls\', name=\'bALA\')' in text
    assert "eh.call('optimize', obj=0, wait=True)" in text
    assert text.index("new_system") < text.index("optimize")
    compile(text, str(out), "exec")          # valid Python


def test_empty_journal_writes_a_valid_script(tmp_path):
    out = tmp_path / "empty.py"
    assert journal.export(str(out)) == 0
    compile(out.read_text(), str(out), "exec")
