#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  Settings of the AI control layer (2026-10-28), chosen in Edit > AI Control
#  Server and saved in ~/.easyhybrid/ai_settings.json (not in .config.json:
#  the MCP server reads them without EasyHybrid running, and several
#  EasyHybrid windows may be open). Standard library only.
#
#    mode              "economical" or "detailed": the presets below
#    summaries         long tables and matrices left out of the replies (the
#                      files they come from are named; detail="full" brings them)
#    auto_wait         optimize/scan/md/neb/umbrella wait for the job and
#                      return its result in the same call
#    wait_limit        seconds a call waits before returning "still running"
#    screenshot_width  screenshots scaled down to this width (0: full size)
#    short_tools       one-line tool descriptions in the MCP tool list (the
#                      "help" tool gives the full text); new Claude Code sessions
#    compact_json      replies without indentation
#    dialogs           information/"Finished!" dialogs still shown
#    operator_model    model of the Claude Code subagent that runs the commands:
#                      "session" (no subagent), "haiku", "sonnet" or "opus"
#    allow_python      the `python` command (arbitrary code inside EasyHybrid) is
#                      accepted; off by default (2026-12-29)

import json
import os

CONTROL_DIR = os.path.join(os.path.expanduser("~"), ".easyhybrid")
SETTINGS_FILE = os.path.join(CONTROL_DIR, "ai_settings.json")
AGENT_FILE = os.path.join(os.path.expanduser("~"), ".claude", "agents", "easyhybrid-operator.md")
AGENT_MARK = "<!-- written by EasyHybrid (Edit > AI Control Server); changes here are overwritten -->"

PRESETS = {
    "economical": {"summaries": True, "auto_wait": True, "wait_limit": 600, "screenshot_width": 1000,
                   "short_tools": True, "compact_json": True},
    "detailed":   {"summaries": False, "auto_wait": False, "wait_limit": 600, "screenshot_width": 0,
                   "short_tools": False, "compact_json": False},
}
# . commands that run arbitrary code: refused unless allow_python
CODE_COMMANDS = ("python",)

MODELS = (("session", "Same as the Claude Code session (no subagent)"),
          ("haiku", "Claude Haiku: cheapest and fastest, for routine runs"),
          ("sonnet", "Claude Sonnet: balanced"),
          ("opus", "Claude Opus: most capable, most expensive"))

DEFAULTS = dict(PRESETS["economical"], mode="economical", dialogs=False, operator_model="session", allow_python=False,
                # . Edit > AI Assistant (local model): automation/local_agent.py
                local_provider="ollama", local_url="http://localhost:11434", local_model="",
                local_num_ctx=16384, local_confirm=True)


def load(path=None):
    """ The saved settings over the defaults (unknown keys ignored). """
    out = dict(DEFAULTS)
    try:
        with open(path or SETTINGS_FILE) as f:
            saved = json.load(f)
        out.update({k: v for k, v in saved.items() if k in DEFAULTS})
    except (OSError, ValueError):
        pass
    return out


def save(settings, path=None):
    path = path or SETTINGS_FILE
    os.makedirs(os.path.dirname(path), mode=0o700, exist_ok=True)
    clean = {k: settings[k] for k in DEFAULTS if k in settings}
    with open(path, "w") as f:
        json.dump(clean, f, indent=1)
    return clean


def apply_preset(settings, mode):
    """ settings with the values of a preset ("economical"/"detailed"). """
    out = dict(settings)
    out.update(PRESETS[mode])
    out["mode"] = mode
    return out


AGENT_TEXT = """---
name: easyhybrid-operator
description: Runs EasyHybrid through its MCP tools (mcp__easyhybrid__*): loads systems, starts and waits for optimizations, scans, MD, NEB, FENEB, umbrella sampling and metadynamics, computes MBAR/WHAM free energies, and returns a short summary with the numbers. Use it for the execution steps of EasyHybrid work; decide the protocol and interpret the results in the main session.
model: {model}
---
{mark}

You operate EasyHybrid (QC/MM and molecular simulations, pDynamo3) through the `easyhybrid` MCP tools.

- Start with `state` (systems = sys ids, objects = obj ids). Atom indices are 0-based.
- Simulations: optimize, scan, md, neb, feneb, umbrella, metadynamics. With auto-wait on they return
  the finished result; otherwise call `wait`, then `import_result` (not for umbrella), then `pes` or
  `job_summary`.
- Umbrella sampling: after it finishes, `us_check`; report its verdict, and do not report a PMF
  as reliable when the verdict is "fail". Then `mbar` (barrier and reaction free energy with error
  bars, warnings) and, for comparison, `wham`. Always pass on the warnings of `mbar`.
- FENEB: `job_summary` gives the barrier and the convergence verdict. Metadynamics: `metadynamics_analysis`.
- A reply with "pending" means a dialog is open: `dialogs`, then `dialog_respond`, then `result`.
- Use the `help` tool for the arguments of a command. Prefer numbers to screenshots.
- Energies are in kJ/mol, distances in A. Write "QC/MM", never "QM/MM".

Reply with a short summary: what was run, the ids of new objects and jobs, the key numbers,
and any warning from the tools. Do not paste whole tool outputs.
"""


def write_operator_agent(model, path=None):
    """ Writes (model haiku/sonnet/opus) or removes ("session") the Claude Code
        subagent. Only a file EasyHybrid wrote itself is overwritten or removed.
        Returns the path written, None when removed or left alone. """
    path = path or AGENT_FILE
    ours = True
    if os.path.exists(path):
        try:
            with open(path) as f:
                ours = AGENT_MARK in f.read()
        except OSError:
            ours = False
    if not ours:
        return None
    if model == "session":
        if os.path.exists(path):
            os.unlink(path)
        return None
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(AGENT_TEXT.format(model=model, mark=AGENT_MARK))
    return path


# ---------------------------------------------------------------- MCP clients (2026-12-29)
MCP_NAME = "easyhybrid"
MCP_SERVER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mcp_server.py")


def mcp_command(python=None):
    """ [python, mcp_server.py]: the command an MCP client runs (the Python of this EasyHybrid). """
    import sys
    return [python or sys.executable, MCP_SERVER]


def claude_add_command(python=None, scope="user"):
    """ The `claude mcp add` command line (user scope: the tools exist in every folder). """
    return ["claude", "mcp", "add", "--scope", scope, MCP_NAME, "--"] + mcp_command(python)


def claude_status(timeout=20):
    """ ( "missing" | "absent" | "registered", text ): Claude Code installed? EasyHybrid registered? """
    import shutil
    import subprocess
    exe = shutil.which("claude")
    if exe is None:
        return "missing", "Claude Code (the `claude` command) was not found on this computer."
    try:
        out = subprocess.run([exe, "mcp", "get", MCP_NAME], capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as error:
        return "absent", "Could not ask Claude Code: {}".format(error)
    text = (out.stdout or "") + (out.stderr or "")
    if out.returncode == 0 and MCP_SERVER in text:
        scope = next((line.split(":", 1)[1].strip() for line in text.splitlines() if line.strip().lower().startswith("scope")), "")
        if scope and not scope.lower().startswith("user"):
            return "local", ("EasyHybrid is registered in Claude Code only for one folder ({}). Press Register to "
                             "have the tools in every folder.".format(scope))
        return "registered", "EasyHybrid is registered in Claude Code for this user (every folder)."
    if out.returncode == 0:
        return "absent", "An MCP server named '{}' exists in Claude Code but points elsewhere.".format(MCP_NAME)
    return "absent", "EasyHybrid is not registered in Claude Code (in this folder)."


def claude_register(python=None, timeout=30):
    """ Registers the MCP server in Claude Code for this user (replacing an older user-scope entry).
        Returns ( ok, text ). """
    import shutil
    import subprocess
    exe = shutil.which("claude")
    if exe is None:
        return False, "Claude Code (the `claude` command) was not found on this computer."
    subprocess.run([exe, "mcp", "remove", "--scope", "user", MCP_NAME], capture_output=True, text=True, timeout=timeout)
    command = claude_add_command(python)
    out = subprocess.run([exe] + command[1:], capture_output=True, text=True, timeout=timeout)
    if out.returncode != 0:
        return False, (out.stderr or out.stdout or "claude mcp add failed").strip()
    return True, "Registered for this user: new Claude Code sessions have the EasyHybrid tools in every folder."
