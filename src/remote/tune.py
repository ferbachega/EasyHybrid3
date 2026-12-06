#  EasyHybrid: where a remote job should run
#
#  Reads the state of a SLURM cluster (read-only: sinfo, squeue) and ranks the
#  nodes and partitions where a job of a given size would start soonest:
#  usable state (idle or mixed), enough idle CPUs and free memory, a time limit
#  that covers the job, and the fewest pending jobs in the partition.
#  Nothing is submitted and no profile is changed: the suggestion is shown, and
#  the user decides.
#
#  placements(snapshot, cpus, mem_mb, hours) -> [ranked dicts, best first]
#  snapshot(transport, profile)              -> {partitions, nodes, pending}
#
#  Command line:  python3 -m remote.tune <profile> [--cpus N] [--mem 4G] [--time 2:00:00]

import argparse
import re
import sys

from remote import schedulers
from remote.jobs import _slurm_megabytes

USABLE_STATES = ("idle", "mixed")
UNUSABLE_PREFIXES = ("down", "drain", "fail", "maint", "reserv", "powering", "planned", "perfctrl")


def _hours(text):
    """ SLURM time limit -> hours: '28-00:00:00', '482:00:00', '1:30:00', '30' (minutes), 'infinite'. """
    if not text or str(text).lower() in ("infinite", "unlimited", "n/a", "(null)"):
        return float("inf")
    text = str(text).strip()
    days = 0
    if "-" in text:
        days_text, text = text.split("-", 1)
        days = int(days_text)
    fields = [int(v) for v in re.findall(r"\d+", text)]
    if not fields:
        return float("inf")
    if len(fields) == 1:                       # . a bare number is minutes in --time
        return days * 24 + fields[0] / 60.0
    if len(fields) == 2:                       # . hours:minutes
        return days * 24 + fields[0] + fields[1] / 60.0
    return days * 24 + fields[0] + fields[1] / 60.0 + fields[2] / 3600.0


def _state_ok(state):
    base = (state or "").rstrip("*~#$@^%+").lower()
    if base.startswith(UNUSABLE_PREFIXES):
        return False
    return base in USABLE_STATES


def placements(snap, cpus, mem_mb=None, hours=None, partition=None, special=False):
    """ Every node of every partition, ranked for a job of cpus CPUs, mem_mb MB and
        hours of wall time. A candidate is 'usable' when it can start the job now.
        Best first: usable, fewer pending jobs in its partition, the smallest node
        that still fits (big-memory nodes stay free for jobs that need them), then
        more idle CPUs.
        By default GPU nodes and the '*wholeq' partitions (assumed exclusive-node
        queues, from their names) are left out; special=True includes them. """
    limits = {p["name"]: _hours(p.get("time_limit")) for p in snap.get("partitions", [])}
    pending = snap.get("pending", {})
    rows = []
    for n in snap.get("nodes", []):
        if partition and n["partition"] != partition:
            continue
        reasons = []
        if not special and (n.get("gres") or "whole" in n["partition"]):
            reasons.append("GPU or whole-node queue (use --special)")
        if not _state_ok(n["state"]):
            reasons.append("state {}".format(n["state"]))
        if n["cpus_idle"] is None or n["cpus_idle"] < cpus:
            reasons.append("{} idle CPUs (need {})".format(n["cpus_idle"], cpus))
        if mem_mb and n["mem_free_mb"] is not None and n["mem_free_mb"] < mem_mb:
            reasons.append("{} MB free (need {})".format(n["mem_free_mb"], mem_mb))
        limit = limits.get(n["partition"], float("inf"))
        if hours and limit < hours:
            reasons.append("partition limit {:.0f} h (need {:.1f})".format(limit, hours))
        rows.append({"node": n["node"], "partition": n["partition"], "state": n["state"],
                     "cpus_idle": n["cpus_idle"], "mem_free_mb": n["mem_free_mb"],
                     "mem_total_mb": n["mem_total_mb"] or 0, "gres": n.get("gres"),
                     "pending": pending.get(n["partition"], 0), "usable": not reasons,
                     "reasons": reasons})
    rows.sort(key=lambda r: (not r["usable"], r["pending"], r["mem_total_mb"], -(r["cpus_idle"] or 0),
                             r["partition"], r["node"]))
    return rows


def snapshot(transport, profile):
    """ The cluster as the scheduler reports it now (read-only). """
    sched = schedulers.get(profile.get("scheduler", "slurm"))
    if sched.name != "slurm":
        raise RuntimeError("Node availability is only read for SLURM clusters (profile '{}' uses {}).".format(
            profile.get("name"), profile.get("scheduler")))
    return {"partitions": sched.partitions(transport), "nodes": sched.nodes(transport),
            "pending": sched.pending_by_partition(transport)}


def format_table(rows, limit=15):
    head = "{:<8} {:<12} {:<10} {:>9} {:>10} {:>8}  {}".format(
        "node", "partition", "state", "idle CPU", "free MB", "pending", "")
    lines = [head]
    for r in rows[:limit]:
        note = "ok" if r["usable"] else "; ".join(r["reasons"])
        lines.append("{:<8} {:<12} {:<10} {:>9} {:>10} {:>8}  {}".format(
            r["node"], r["partition"], r["state"], r["cpus_idle"], r["mem_free_mb"] if r["mem_free_mb"] is not None else "-",
            r["pending"], note))
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Suggest where a remote job should run (read-only).")
    parser.add_argument("profile", help="remote machine name, as in Remote Machines")
    parser.add_argument("--cpus", type=int, default=1)
    parser.add_argument("--mem", default=None, help="memory of the whole job, e.g. 4G or 512M")
    parser.add_argument("--time", default=None, help="wall time, e.g. 2:00:00 or 1-00:00:00")
    parser.add_argument("--partition", default=None, help="only this partition")
    parser.add_argument("--special", action="store_true", help="include GPU nodes and the *wholeq queues")
    args = parser.parse_args(argv)

    from remote.jobs import RemoteJobs
    jobs = RemoteJobs()
    profile = jobs.profile(args.profile)
    transport = jobs.transport(profile)
    snap = snapshot(transport, profile)
    rows = placements(snap, cpus=args.cpus, mem_mb=_slurm_megabytes(args.mem) if args.mem else None,
                      hours=_hours(args.time) if args.time else None, partition=args.partition,
                      special=args.special)
    usable = [r for r in rows if r["usable"]]
    print("Best candidates for {} CPUs, mem {}, time {}:".format(args.cpus, args.mem or "-", args.time or "-"))
    print(format_table(rows))
    if usable:
        best = usable[0]
        print("\nSuggestion: partition {} on node {} ({} idle CPUs, {} pending jobs there).".format(
            best["partition"], best["node"], best["cpus_idle"], best["pending"]))
    else:
        print("\nNo node can start this job now. Lower the CPUs or the memory, or wait.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
