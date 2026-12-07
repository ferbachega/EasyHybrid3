# Remote machines

EasyHybrid can send a job to another computer over SSH and follow it there. The job runs
either as a background process or as a SLURM job, depending on the machine.

!!! note
    The remote machine menus are configured in the **Simulate** menu (*Remote Machines...*
    and *Run Simulations On*).

## What you need

- An SSH key that opens the account without a password prompt.
- An SSH alias in `~/.ssh/config` for the account (EasyHybrid does not store passwords).
- On the remote machine: Python 3 with pDynamo3 installed, and any QC program you plan to use.

## Add a machine

1. Open **Simulate > Remote Machines...** and choose **Add SSH Host...** to create the alias,
   or pick an existing one.
2. Give the machine a **Name**. This is the name you will see in **Run Simulations On**.
3. Fill in the fields:

| Field | Meaning |
|---|---|
| SSH host | The alias from `~/.ssh/config`, or `user@host`. |
| Remote folder | Where the code and the jobs are stored. Use a scratch file system if the cluster has one. |
| Python | The interpreter that imports pDynamo. |
| Setup lines | Shell lines run before Python, for example `module load` or activating a conda environment. |
| Scheduler | `direct` (background process) or `slurm`. |
| CPUs per job | Default number of CPUs for a job. |
| SLURM | Partition, account, time limit, memory, and any extra `#SBATCH` lines. |
| QC programs | Paths to ORCA, xTB and DFTB+ on the remote machine, if they are not set by the setup lines. |

4. Click **Detect Settings** to read the scheduler, partitions and programs from the machine.
5. Click **Test Connection**. It checks SSH, the scheduler, and runs a short energy
   calculation.

## Run a job remotely

1. In **Simulate > Run Simulations On**, choose the machine.
2. Start the calculation as usual. EasyHybrid copies the code and the system, submits the job
   and follows its state.
3. The process window shows the state of each job. Results come back to the local folder when
   the job finishes. Jobs keep running if EasyHybrid is closed, and are followed again when it
   is opened.

## Export and import a machine

A machine profile can be copied to another computer as a JSON file. The file holds the
settings above, but not the cluster's state and not any key or password.

```bash
python3 -m remote.profiles export mycluster mycluster.json --no-host
python3 -m remote.profiles import mycluster.json --as mycluster --host mycluster
```

`--no-host` leaves the SSH address out of the file. On import, give the SSH alias of the
account on the new computer with `--host`. Check the paths with **Test Connection**, because
they come from the other computer.

## Choosing a node (SLURM)

```bash
python3 -m remote.tune mycluster --cpus 8 --mem 16G --time 4:00:00
```

This reads the partitions and nodes and lists where a job of that size could start soonest.
It does not submit anything. Choose the partition and node in the SLURM section of the profile.

!!! warning "Tested setups"
    Remote jobs have been tested on one SLURM cluster. Check the settings on your own machine
    before running long jobs.
