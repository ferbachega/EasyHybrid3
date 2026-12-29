#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  Remote machine profiles, saved in ~/.easyhybrid/remotes.json. No password
#  is stored: authentication is by ssh key, and "host" is best an alias of
#  ~/.ssh/config (user, key, port and ProxyJump come from there).

import json
import os
import time

CONTROL_DIR = os.path.join(os.path.expanduser("~"), ".easyhybrid")
PROFILES_FILE = os.path.join(CONTROL_DIR, "remotes.json")

SCHEDULERS = ("direct", "slurm")

DEFAULT_PROFILE = {
    "name": "",
    "host": "",                 # ssh destination: alias of ~/.ssh/config, or user@host
    "workdir": "",              # remote folder for the code and the jobs (absolute, or relative to $HOME)
    "python": "python3",        # interpreter that imports pDynamo
    "setup": "",                # shell lines run before python: module load, source pDynamo env, conda...
    "scheduler": "direct",      # direct (background process) or slurm
    "cpus": 1,                  # default CPUs of a job (2D scans and umbrella sampling use them)
    "slurm": {"partition": "", "account": "", "time": "24:00:00", "mem": "", "extra": ""},
    "fetch_exclude": [],        # rsync patterns left on the remote machine when fetching, e.g. "*.dcd"
    # . external QC programs on the remote machine (empty: whatever the setup lines define);
    #   exported as PDYNAMO3_ORCACOMMAND / PDYNAMO3_XTBCOMMAND / PDYNAMO3_DFTBCOMMAND
    "qc_programs": {"orca": "", "xtb": "", "dftb": ""},
    # . pDynamo: the remote installation (its compiled modules suit the remote Python); with
    #   sync_pdynamo, jobs use a copy of it in <workdir>/pdynamo3 with this computer's Python
    #   files and parameters on top (local fixes and DYFF parameters), the original untouched
    "pdynamo_home": "",
    "sync_pdynamo": False,
}

QC_PROGRAM_VARIABLES = {"orca": "PDYNAMO3_ORCACOMMAND", "xtb": "PDYNAMO3_XTBCOMMAND", "dftb": "PDYNAMO3_DFTBCOMMAND"}


def _merge(profile):
    out = json.loads(json.dumps(DEFAULT_PROFILE))
    for key, value in (profile or {}).items():
        if key in ("slurm", "qc_programs") and isinstance(value, dict):
            out[key].update(value)
        elif key in out:
            out[key] = value
    return out


def load_all(path=None):
    """ {name: profile} """
    try:
        with open(path or PROFILES_FILE) as f:
            data = json.load(f)
    except (OSError, ValueError):
        return {}
    return {p["name"]: _merge(p) for p in data.get("profiles", []) if p.get("name")}


def get(name, path=None):
    profiles = load_all(path)
    if name not in profiles:
        raise KeyError("No remote machine named '{}' (known: {}).".format(name, ", ".join(profiles) or "none"))
    return profiles[name]


def validate(profile):
    """ List of problems (empty when the profile is usable). """
    problems = []
    if not profile.get("name"):
        problems.append("the profile has no name")
    if not profile.get("host"):
        problems.append("no ssh host")
    if not profile.get("workdir"):
        problems.append("no remote work folder")
    if profile.get("sync_pdynamo") and not profile.get("pdynamo_home"):
        problems.append("syncing pDynamo needs the folder of pDynamo on the remote machine")
    if profile.get("scheduler") not in SCHEDULERS:
        problems.append("scheduler must be one of {}".format(", ".join(SCHEDULERS)))
    try:
        if int(profile.get("cpus", 1)) < 1:
            problems.append("cpus must be at least 1")
    except (TypeError, ValueError):
        problems.append("cpus must be a number")
    return problems


def save(profile, path=None):
    """ Adds or replaces a profile (by name). """
    profile = _merge(profile)
    problems = validate(profile)
    if problems:
        raise ValueError("; ".join(problems))
    path = path or PROFILES_FILE
    profiles = load_all(path)
    profiles[profile["name"]] = profile
    os.makedirs(os.path.dirname(path), mode=0o700, exist_ok=True)
    with open(path, "w") as f:
        json.dump({"profiles": list(profiles.values())}, f, indent=1)
    return profile


def remove(name, path=None):
    path = path or PROFILES_FILE
    profiles = load_all(path)
    if profiles.pop(name, None) is None:
        return False
    with open(path, "w") as f:
        json.dump({"profiles": list(profiles.values())}, f, indent=1)
    return True


# ---------------------------------------------------------------- export / import
#  One profile in a JSON file, to copy to another computer. The file keeps the
#  profile's own settings (scheduler, partitions, QC programs, paths); what is left
#  out: the state of the cluster (nothing of the kind is stored here) and any
#  ssh key or password (never stored). Paths are kept as they are: on import the
#  user checks them with Test Connection.

EXPORT_FORMAT = "easyhybrid-remote-profile"
EXPORT_VERSION = 1


def export_profile(name, path, path_profiles=None, keep_host=True):
    """ Writes the profile 'name' to the JSON file 'path'. keep_host=False leaves the
        ssh host empty, for sharing a cluster without the address of the account. """
    profile = get(name, path_profiles)
    if not keep_host:
        profile["host"] = ""
    document = {"format": EXPORT_FORMAT, "format_version": EXPORT_VERSION,
                "exported": time.strftime("%Y-%m-%d %H:%M:%S"), "profile": profile}
    with open(path, "w") as f:
        json.dump(document, f, indent=1)
    return path


def read_export(path):
    """ The profile in an exported file, checked: (profile, notes). Raises ValueError
        when the file is not an EasyHybrid profile export or is not usable. """
    try:
        with open(path) as f:
            document = json.load(f)
    except (OSError, ValueError) as error:
        raise ValueError("Cannot read {}: {}".format(path, error))
    if not isinstance(document, dict) or document.get("format") != EXPORT_FORMAT:
        raise ValueError("{} is not an EasyHybrid remote profile.".format(path))
    if int(document.get("format_version", 0)) > EXPORT_VERSION:
        raise ValueError("{} was written by a newer EasyHybrid (format {}).".format(
            path, document.get("format_version")))
    profile = _merge(document.get("profile") or {})
    notes = []
    if not profile.get("host"):
        notes.append("No ssh host in the file: set the alias of the account on this computer before using it.")
    else:
        notes.append("ssh host '{}': it must exist in ~/.ssh/config of this computer (Add SSH Host creates it).".format(
            profile["host"]))
    notes.append("Paths (workdir, pdynamo_home, QC programs) come from the other computer: check them with Test Connection.")
    return profile, notes


def import_profile(path, path_profiles=None, as_name=None, overwrite=False, host=None):
    """ Adds the profile of an exported file to this computer. Returns (profile, notes).
        host: the ssh alias of the account on this computer (needed when the file has none).
        An existing profile with the same name is kept unless overwrite=True. """
    profile, notes = read_export(path)
    if as_name:
        profile["name"] = as_name
    if host:
        profile["host"] = host
    if not profile.get("host"):
        raise ValueError("The file has no ssh host: give the alias of the account on this computer with host=.")
    if not profile.get("name"):
        raise ValueError("The file has no profile name: give one with as_name.")
    existing = load_all(path_profiles)
    if profile["name"] in existing and not overwrite:
        raise ValueError("A remote machine named '{}' already exists (use another name or overwrite).".format(
            profile["name"]))
    save(profile, path_profiles)
    return profile, notes


def main(argv=None):
    import argparse
    import sys
    parser = argparse.ArgumentParser(description="Export or import one remote machine profile (JSON).")
    sub = parser.add_subparsers(dest="command", required=True)
    e = sub.add_parser("export", help="write a profile to a JSON file")
    e.add_argument("name")
    e.add_argument("file")
    e.add_argument("--no-host", action="store_true", help="leave out the ssh address of the account")
    i = sub.add_parser("import", help="add a profile from a JSON file")
    i.add_argument("file")
    i.add_argument("--as", dest="as_name", default=None, help="name to give the machine on this computer")
    i.add_argument("--host", default=None, help="ssh alias of the account on this computer")
    i.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "export":
            print("Exported '{}' to {}".format(args.name, export_profile(args.name, args.file, keep_host=not args.no_host)))
        else:
            profile, notes = import_profile(args.file, as_name=args.as_name, overwrite=args.overwrite,
                                            host=args.host)
            print("Imported '{}' (host '{}').".format(profile["name"], profile["host"]))
            for note in notes:
                print("  - " + note)
    except (ValueError, KeyError) as error:
        print("Error: {}".format(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
