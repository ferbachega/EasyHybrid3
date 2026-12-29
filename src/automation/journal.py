#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  Session journal: the commands that changed the session, sent to the control server,
#  in order. export_script() writes them as a Python script that replays them with the
#  control-server client (src/automation/client.py). Read-only commands are not kept.
#
#  Limit: only commands sent to the control server are journaled. Actions done by
#  clicking in the GUI are not (they have no command form yet).
import os
import threading
import time

# Commands that only read the session (or read the screen / job state): not replayed.
READ_ONLY = {
    "describe", "help", "settings", "ping", "state", "atoms", "measure", "value", "energy",
    "jobs", "job_status", "job_summary", "pes", "us_check", "dock_results", "remotes",
    "remote_detect", "remote_partitions", "remote_jobs", "screenshot", "render_structure",
    "windows", "dialogs", "events", "wait", "result", "dialog_respond", "first_entry",
    "interactions", "interactions_trajectory", "interactions_transitions",
    "export_script", "journal_clear",
}

# Simulations return a job at once; the script asks for them to be waited for.
SIMULATIONS = ("optimize", "scan", "md", "neb", "umbrella", "feneb")

_lock = threading.Lock()
_steps = []


def record(method, params):
    """Keeps one successful state-changing command (not read-only, not waiting parameters)."""
    if method in READ_ONLY or not method or method.startswith("_"):
        return
    kept = {k: v for k, v in (params or {}).items() if k not in ("wait", "timeout", "_timeout")}
    with _lock:
        _steps.append({"method": method, "params": kept, "time": time.strftime("%Y-%m-%d %H:%M:%S")})


def steps():
    with _lock:
        return [dict(s, params=dict(s["params"])) for s in _steps]


def clear():
    with _lock:
        _steps.clear()


def _line(step):
    method, params = step["method"], dict(step["params"])
    if method in SIMULATIONS:
        params.setdefault("wait", True)     # the script waits for the job, as the GUI user would
    args = ", ".join("{}={!r}".format(k, v) for k, v in params.items())
    return "eh.call({!r}{})".format(method, (", " + args) if args else "")


def script_text(client_dir, collected):
    """The Python script for these steps. client_dir: folder containing client.py."""
    lines = [
        '#!/usr/bin/env python3',
        '"""Script written by EasyHybrid from the commands sent to its control server.',
        '',
        'It replays them in order against a running EasyHybrid:',
        '    python3 easyhybrid.py --control     (in another terminal, or the GUI with control on)',
        '    python3 <this file>',
        '',
        'Object and system ids follow creation order, so replay in a fresh session.',
        'Written: {}; {} command(s)."""'.format(time.strftime("%Y-%m-%d %H:%M:%S"), len(collected)),
        'import sys',
        'sys.path.insert(0, {!r})'.format(client_dir),
        'from client import EasyHybridClient',
        '',
        'eh = EasyHybridClient()',
        '',
    ]
    for index, step in enumerate(collected, 1):
        lines.append("# {:3d}  {}  {}".format(index, step["time"], step["method"]))
        lines.append(_line(step))
    lines.append("")
    return "\n".join(lines)


def export(path):
    """Writes the journal as a script at path. Returns the number of commands written."""
    collected = steps()
    client_dir = os.path.dirname(os.path.abspath(__file__))
    text = script_text(client_dir, collected)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    os.chmod(path, 0o755)
    return len(collected)
