#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#
#  How a job is started, followed and cancelled on the remote machine.
#  The job folder holds the script written here; the runner (runner.py)
#  writes status.json, which says whether the simulation itself succeeded.
#  The scheduler only says queued / running / gone.
#
#    direct  a background process (nohup setsid), for workstations
#    slurm   sbatch / squeue / sacct / scancel
#
#  A new scheduler: a class with script(), submit(), states(), cancel()
#  and an entry in SCHEDULERS.

import re
import shlex


def _q(text):
    return shlex.quote(str(text))


def _body(profile, job_dir, code_dir, job=None, command=None):
    """ The shell lines shared by every scheduler: environment, then the command
        (default: the runner of the job; umbrella array jobs give their own). """
    job = job or {}
    lines = ["set -o pipefail", "cd {}".format(_q(job_dir))]
    setup = (profile.get("setup") or "").strip()
    if setup:
        lines += ["# . environment (profile 'setup')", setup]
    from remote.profiles import QC_PROGRAM_VARIABLES
    for key, variable in QC_PROGRAM_VARIABLES.items():
        path = ((profile.get("qc_programs") or {}).get(key) or "").strip()
        if path:
            lines.append("export {}={}".format(variable, _q(path)))
    pdynamo_dir = profile.get("_pdynamo_dir")
    if pdynamo_dir:
        # . the synced pDynamo copy wins over the PYTHONPATH of the setup lines
        lines += ["export PDYNAMO3_HOME={}".format(_q(pdynamo_dir)),
                  "export PDYNAMO3_PARAMETERS=$PDYNAMO3_HOME/parameters",
                  "export PDYNAMO3_STYLE=$PDYNAMO3_PARAMETERS/ccsStyleSheets/defaultStyle.css",
                  "export PYTHONPATH=$PDYNAMO3_HOME${PYTHONPATH:+:$PYTHONPATH}"]
    lines += ["export PYTHONPATH={}:{}${{PYTHONPATH:+:$PYTHONPATH}}".format(_q(code_dir), _q(code_dir + "/dyffdock")),
              "export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}",
              # . several ORCA mpiruns at once (2D scan, umbrella windows): no core binding,
              #   or they all pile up on the same cores
              ("export OMPI_MCA_hwloc_base_binding_policy=none" if job.get("qc_engine") == "ORCA"
               and int(job.get("processes") or 1) > 1 else "# ."),
              command or "{} -u -m remote.runner {} > runner.log 2>&1".format(profile.get("python") or "python3",
                                                                             _q(job_dir))]
    return "\n".join(lines) + "\n"


class Direct:
    """ A background process on the remote machine (no queue). """
    name = "direct"
    script_name = "run.sh"

    def script(self, profile, job, job_dir, code_dir):
        return "#!/bin/bash -l\n# EasyHybrid job {}\n".format(job["id"]) + _body(profile, job_dir, code_dir, job)

    def max_cpus(self, transport, profile, job):
        """ CPUs of the machine (nproc), or None when unknown. """
        rc, out, _ = transport.run("nproc")
        return (int(out.strip()), None) if rc == 0 and out.strip().isdigit() else (None, None)

    def files(self, profile, job, job_dir, code_dir):
        return {self.script_name: self.script(profile, job, job_dir, code_dir)}

    def submit(self, transport, job_dir, job=None):
        # . bash -l: the profile's 'setup' may use "module", defined by login shells
        cmd = "cd {0} && nohup setsid bash -l {1} > scheduler.log 2>&1 < /dev/null & echo $!".format(_q(job_dir), self.script_name)
        rc, out, err = transport.run(cmd)
        pid = out.strip().splitlines()[-1] if out.strip() else ""
        if rc != 0 or not pid.isdigit():
            raise RuntimeError("Could not start the job: {}".format((err or out).strip()))
        return pid

    def states(self, transport, ids):
        """ {id: "RUNNING" or "GONE"} """
        if not ids:
            return {}
        cmd = "for p in {}; do if kill -0 $p 2>/dev/null; then echo $p RUNNING; else echo $p GONE; fi; done".format(
            " ".join(_q(i) for i in ids))
        _, out, _ = transport.run(cmd)
        return dict(line.split() for line in out.splitlines() if len(line.split()) == 2)

    def cancel(self, transport, job_id, job=None):
        # . the whole process group (setsid made the job its leader)
        transport.run("kill -TERM -- -{0} 2>/dev/null || kill -TERM {0}".format(_q(job_id)), check=False)


class Slurm:
    name = "slurm"
    script_name = "job.slurm"

    def script(self, profile, job, job_dir, code_dir):
        s = dict(profile.get("slurm") or {})
        cpus = int(job.get("cpus") or profile.get("cpus") or 1)
        # . parallel ORCA runs mpirun, and Open MPI counts SLURM tasks (slots), not CPUs
        mpi = job.get("qc_engine") == "ORCA" and int(job.get("qc_threads") or 1) > 1
        lines = ["#!/bin/bash -l",
                 "#SBATCH --job-name=eh_{}".format(re.sub(r"[^A-Za-z0-9_.-]", "_", job.get("name") or job["id"])[:40]),
                 "#SBATCH --nodes=1",
                 "#SBATCH --ntasks={}".format(cpus if mpi else 1),
                 "#SBATCH --cpus-per-task={}".format(1 if mpi else cpus),
                 "#SBATCH --output=scheduler.log"]
        for key, flag in (("partition", "--partition"), ("account", "--account"), ("time", "--time"), ("mem", "--mem")):
            value = job.get(key) or s.get(key)
            if value:
                lines.append("#SBATCH {}={}".format(flag, value))
        for extra in (s.get("extra") or "").splitlines():
            if extra.strip():
                lines.append(extra.strip() if extra.strip().startswith("#SBATCH") else "#SBATCH " + extra.strip())
        lines.append("# EasyHybrid job {}".format(job["id"]))
        return "\n".join(lines) + "\n" + _body(profile, job_dir, code_dir, job)

    def files(self, profile, job, job_dir, code_dir):
        """ A plain job: one script. An array job (job["array_tasks"], umbrella
            windows split over SLURM array tasks, see remote/umbrella_array.py):
            setup -> array of window tasks -> collect. """
        if not job.get("array_tasks"):
            return {self.script_name: self.script(profile, job, job_dir, code_dir)}
        return self._array_files(profile, job, job_dir, code_dir)

    def _header(self, profile, job, name, cpus, array=None):
        s = dict(profile.get("slurm") or {})
        lines = ["#!/bin/bash -l",
                 "#SBATCH --job-name={}".format(re.sub(r"[^A-Za-z0-9_.-]", "_", name)[:40]),
                 "#SBATCH --nodes=1",
                 "#SBATCH --ntasks=1",
                 "#SBATCH --cpus-per-task={}".format(cpus)]
        if array is None:
            lines.append("#SBATCH --output=scheduler.log")
        else:
            # . one log per window task; the array's tasks are not all alive at once
            lines += ["#SBATCH --output=scheduler_%A_%a.log", "#SBATCH --array={}".format(array)]
        # . a task whose predecessor failed is cancelled, not left pending forever
        lines.append("#SBATCH --kill-on-invalid-dep=yes")
        for key, flag in (("partition", "--partition"), ("account", "--account"), ("time", "--time"), ("mem", "--mem")):
            value = job.get(key) or s.get(key)
            if value:
                lines.append("#SBATCH {}={}".format(flag, value))
        for extra in (s.get("extra") or "").splitlines():
            if extra.strip():
                lines.append(extra.strip() if extra.strip().startswith("#SBATCH") else "#SBATCH " + extra.strip())
        return lines

    def _array_files(self, profile, job, job_dir, code_dir):
        n = int(job["array_tasks"])
        cpus = int(job.get("array_cpus") or 1)
        py = profile.get("python") or "python3"
        base = job["id"]
        commands = {
            "setup": "{} -u -m remote.umbrella_array {} {} {} {} > umbrella_array.log 2>&1".format(
                py, "make", _q(job_dir), n, cpus),
            "array": "{} -u -m remote.umbrella_array {} {} $SLURM_ARRAY_TASK_ID > runner.log 2>&1".format(
                py, "run", _q(job_dir)),
            "collect": "{} -u -m remote.umbrella_array {} {} >> umbrella_array.log 2>&1".format(py, "collect", _q(job_dir)),
        }
        headers = {
            "setup": self._header(profile, job, job.get("name") or base, 1),
            "array": self._header(profile, job, (job.get("name") or base) + "_win", cpus, array="0-{}".format(n - 1)),
            "collect": self._header(profile, job, (job.get("name") or base) + "_collect", 1),
        }
        files = {}
        for stage in ("setup", "array", "collect"):
            lines = headers[stage] + ["# EasyHybrid job {} ({})".format(base, stage)]
            files[stage + ".slurm"] = "\n".join(lines) + "\n" + _body(profile, job_dir, code_dir, job,
                                                                      command=commands[stage])
        return files

    def submit(self, transport, job_dir, job=None):
        """ Submits the job; returns the id to follow (the last job of an array
            chain). For an array job the ids of its three jobs go into job["array_ids"]. """
        if job and job.get("array_tasks"):
            return self._submit_array(transport, job_dir, job)
        rc, out, err = transport.run("cd {} && sbatch --parsable {}".format(_q(job_dir), self.script_name))
        job_id = out.strip().split(";")[0] if out.strip() else ""
        if rc != 0 or not job_id.isdigit():
            raise RuntimeError("sbatch failed: {}".format((err or out).strip()))
        return job_id

    def _sbatch(self, transport, job_dir, name, dependency=None):
        flags = "--parsable" + (" --dependency={}".format(dependency) if dependency else "")
        rc, out, err = transport.run("cd {} && sbatch {} {}".format(_q(job_dir), flags, name))
        job_id = out.strip().split(";")[0] if out.strip() else ""
        if rc != 0 or not job_id.isdigit():
            raise RuntimeError("sbatch {} failed: {}".format(name, (err or out).strip()))
        return job_id

    def _submit_array(self, transport, job_dir, job):
        setup = self._sbatch(transport, job_dir, "setup.slurm")
        array = self._sbatch(transport, job_dir, "array.slurm", "afterok:{}".format(setup))
        # . afterany: the collect runs after the tasks, also when some failed (partial results are kept)
        collect = self._sbatch(transport, job_dir, "collect.slurm", "afterany:{}".format(array))
        job["array_ids"] = [setup, array, collect]
        return collect

    def max_cpus(self, transport, profile, job):
        """ CPUs of the largest node of the job's partition (all EasyHybrid
            processes of a job run on one node), or None when unknown. """
        partition = job.get("partition") or (profile.get("slurm") or {}).get("partition")
        cmd = "sinfo -h {}-o '%c'".format("-p {} ".format(_q(partition)) if partition else "")
        rc, out, _ = transport.run(cmd)
        values = [int(v.strip().rstrip("+")) for v in out.split() if v.strip().rstrip("+").isdigit()]
        return (max(values), partition) if rc == 0 and values else (None, partition)

    def states(self, transport, ids):
        """ {id: SLURM state}: PENDING, RUNNING, COMPLETED, FAILED, CANCELLED, TIMEOUT, ... """
        if not ids:
            return {}
        joined = ",".join(str(i) for i in ids)
        out_states = {}
        _, out, _ = transport.run("squeue -h -j {} -o '%i %T' 2>/dev/null".format(joined), check=True)
        for line in out.splitlines():
            parts = line.split()
            if len(parts) == 2:
                out_states[parts[0]] = parts[1]
        missing = [i for i in ids if str(i) not in out_states]
        if missing:
            _, out, _ = transport.run("sacct -n -X -P -j {} -o JobID,State 2>/dev/null".format(",".join(missing)))
            for line in out.splitlines():
                parts = line.split("|")
                if len(parts) == 2:
                    out_states[parts[0]] = parts[1].split()[0]
        for i in ids:
            out_states.setdefault(str(i), "GONE")
        return out_states

    def cancel(self, transport, job_id, job=None):
        ids = list((job or {}).get("array_ids") or [job_id])
        transport.run("scancel {}".format(" ".join(_q(i) for i in ids)), check=False)

    def nodes(self, transport):
        """ One record per node and partition (sinfo -N): [{node, partition, state,
            cpus_idle, cpus_total, mem_free_mb, mem_total_mb, gres}]. A node that
            belongs to several partitions appears once for each. """
        rc, out, err = transport.run("sinfo -N -h -o '%N|%P|%T|%C|%m|%e|%G'")
        if rc != 0:
            raise RuntimeError("sinfo -N failed: {}".format((err or out).strip()))
        rows = []
        for line in out.splitlines():
            parts = line.strip().split("|")
            if len(parts) < 7:
                continue
            node, partition, state, cpus, mem_total, mem_free, gres = parts[:7]
            try:
                _alloc, idle, _other, total = (int(v) for v in cpus.split("/"))
            except ValueError:
                idle = total = None
            rows.append({"node": node, "partition": partition.rstrip("*"), "state": state,
                         "cpus_idle": idle, "cpus_total": total,
                         "mem_total_mb": int(mem_total) if mem_total.isdigit() else None,
                         "mem_free_mb": int(mem_free) if mem_free.isdigit() else None,
                         "gres": None if gres in ("(null)", "") else gres})
        return rows

    def pending_by_partition(self, transport):
        """ {partition: number of PENDING jobs that may run there} (squeue). """
        _, out, _ = transport.run("squeue -h -t PD -o '%P' 2>/dev/null")
        counts = {}
        for line in out.splitlines():
            for name in line.strip().split(","):
                if name:
                    counts[name] = counts.get(name, 0) + 1
        return counts

    def partitions(self, transport):
        """ The partitions of the cluster (sinfo): [{name, default, available,
            time_limit, nodes, cpus_idle, cpus_total, gres}], default first. """
        rc, out, err = transport.run("sinfo -h -o '%P|%a|%l|%D|%C|%G'")
        if rc != 0:
            raise RuntimeError("sinfo failed: {}".format((err or out).strip()))
        rows = []
        for line in out.splitlines():
            parts = line.strip().split("|")
            if len(parts) < 6:
                continue
            name, avail, limit, nodes, cpus, gres = parts[:6]
            try:
                _alloc, idle, _other, total = (int(v) for v in cpus.split("/"))
            except ValueError:
                idle = total = None
            rows.append({"name": name.rstrip("*"), "default": name.endswith("*"), "available": avail,
                         "time_limit": limit, "nodes": int(nodes) if nodes.isdigit() else None,
                         "cpus_idle": idle, "cpus_total": total,
                         "gres": None if gres in ("(null)", "") else gres})
        rows.sort(key=lambda r: (not r["default"], r["name"]))
        return rows


SCHEDULERS = {"direct": Direct(), "slurm": Slurm()}

QUEUED = {"PENDING", "CONFIGURING", "REQUEUED", "SUSPENDED", "RESV_DEL_HOLD", "REQUEUE_HOLD"}
ACTIVE = {"RUNNING", "COMPLETING", "STAGE_OUT"}


def get(name):
    if name not in SCHEDULERS:
        raise KeyError("Unknown scheduler '{}' ({}).".format(name, ", ".join(SCHEDULERS)))
    return SCHEDULERS[name]
