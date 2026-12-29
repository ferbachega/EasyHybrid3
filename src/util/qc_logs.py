#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: QC-program logs of a job (ORCA, xTB)
#
#  A job that uses an external QC program keeps a copy of that program's log in
#  the same folder as its pDynamo log, with the same basename (see
#  backup_orca_files / backup_xtb_files in pdynamo/p_methods/_common.py):
#      <base>.log  ->  <base>.orca.log   or   <base>.xtb.log
#
#  Two things can make the wrong log show up:
#    * the engine is taken from the system's CURRENT QC model, which may have
#      changed since the job ran;
#    * a log left in the folder by an earlier run (with the same basename) is
#      picked up as if it belonged to this job.
#  So the engine is recorded in the job when it is created (qc_engine), the
#  creation time is recorded too (created_at), and only a log of that engine,
#  written at or after the job was created, is accepted.

import glob
import os

# . engine -> (label, extensions written by the backup, in order of preference)
_QC_ENGINES = {
    "ORCA": ("ORCA", (".orca.log", ".orca.out")),
    "xTB":  ("xTB",  (".xtb.log",  ".xtb.out")),
}


def qc_engine_name(system):
    """'ORCA', 'xTB' or None: the QC program that a job on this system uses."""
    try:
        tag = system.qcModel.SummaryItems()[0][0].upper()
    except Exception:
        return None
    if "ORCA" in tag:
        return "ORCA"
    if "XTB" in tag:
        return "xTB"
    return None


def _read_text(path):
    try:
        with open(path, "r", errors="replace") as handle:
            return handle.read()
    except Exception:
        return None


# . Remote jobs: the log's time comes from the remote clock (rsync -a keeps it), so a
#   small difference between the two clocks is allowed. Local jobs are checked exactly.
REMOTE_CLOCK_TOLERANCE = 300.0


def job_qc_log(pdynamo_logfile, job):
    """(label, text) of the QC log of a job record (an e_job_history entry), or ("QC", None)."""
    job = job or {}
    tolerance = REMOTE_CLOCK_TOLERANCE if job.get("remote") else 0.0
    created = job.get("created_at")
    since = (created - tolerance) if created else None
    return find_qc_log(pdynamo_logfile, job.get("qc_engine"), since)


def find_qc_log(pdynamo_logfile, qc_engine, created_at):
    """(label, text) of the QC log of one job, or ("QC", None).

    qc_engine  -- the engine recorded in the job ('ORCA' or 'xTB'). None (not
                  recorded, e.g. a job saved by an older version) gives no QC log:
                  the engine is never guessed.
    created_at -- time the job was created (seconds since the epoch). A log older
                  than this is a residue of an earlier run and is ignored.
    """
    if not pdynamo_logfile or qc_engine not in _QC_ENGINES:
        return "QC", None
    label, extensions = _QC_ENGINES[qc_engine]
    folder = os.path.dirname(pdynamo_logfile)
    base = os.path.basename(pdynamo_logfile)
    if base.endswith(".log") or base.endswith(".out"):
        base = base[:-4]
    since = created_at or 0.0

    def usable(path):
        return os.path.isfile(path) and os.path.getmtime(path) >= since

    # 1) by name: the backup's own name for this job.
    for extension in extensions:
        path = os.path.join(folder, base + extension)
        if usable(path):
            text = _read_text(path)
            if text is not None:
                return label, text

    # 2) any log of the same engine in the folder that is newer than this job.
    if os.path.isdir(folder):
        for extension in extensions[:1]:
            for path in sorted(glob.glob(os.path.join(folder, "*" + extension))):
                if os.path.abspath(path) == os.path.abspath(pdynamo_logfile) or not usable(path):
                    continue
                text = _read_text(path)
                if text is not None:
                    return label, text

    return "QC", None
