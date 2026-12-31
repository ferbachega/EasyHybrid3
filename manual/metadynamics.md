# 33. Metadynamics

Metadynamics gives the free energy along one or more collective variables (CVs) from a single
molecular dynamics run. A bias made of Gaussian hills is added to the forces. Every few steps a new
hill is deposited at the current value of the CV, so the system is pushed away from the places it has
already visited. When the bias has filled the free-energy minima, the bias is the negative of the free
energy, and the run has explored the CV range.

EasyHybrid implements standard metadynamics (constant hill height) and well-tempered metadynamics,
where each new hill is scaled down as the bias grows. The CV is one of nine quantities listed in
[section 33.3](#333-collective-variables). The method is described by Laio and Parrinello (2002) and
by Barducci, Bussi and Parrinello (2008).

**Simulate → Metadynamics...** opens the window. The same method can be run
from the example scripts ([section 33.6](#336-examples)).

![The Metadynamics window with the results of a run](figures/simulations/metadynamics_window.png)

## 33.1 How a run works

The run is a Langevin molecular dynamics of the active system at the set temperature, as in
[chapter 17](molecular-dynamics.md). The bias is a restraint term of the system, so its forces act
in the normal dynamics. Every **pace** steps, a Gaussian hill is added to the bias at the current CV:

- its centre is the current value of the CV;
- its width is **sigma**;
- its height is **height** (standard metadynamics), or **height** scaled by
  exp(-V/(kT(γ-1))) with the bias V at the current CV (well-tempered, γ = bias factor).

The free energy is estimated from the bias: F(s) = -V(s) for standard metadynamics, and
F(s) = -(γ/(γ-1))V(s) for well-tempered metadynamics. The estimate is shifted so that its minimum is 0.

## 33.2 The window

| Field | Meaning |
|---|---|
| **Collective variable** | the CV (see [33.3](#333-collective-variables)) |
| **Atoms / groups (0-based)** | the atoms of the CV, in order, as indices or as EasyHybrid selection criteria (below). Atom CVs: `1, 4` for a distance, `0, 1, 2` for an angle (the middle atom is the vertex), `0, 1, 2, 3` for a dihedral. Group CVs: groups separated by `;`, e.g. `0-4; 10, 11` |
| **Hill width sigma** | width of a hill, in the units of the CV (Å, degrees, or dimensionless) |
| **Hill height** | height of a hill, kJ/mol. Zero gives plain MD with the same output |
| **Pace** | steps between two hills |
| **Steps**, **Time step**, **Temperature** | length and conditions of the MD |
| **Name** | folder of the run, in the working folder; a suffix is added if it exists |
| **Well-tempered, bias factor γ** | turns on well-tempered metadynamics; γ must be greater than 1 |
| **Coordination r0, n, m** | enabled for the coordination number only (see [33.3](#333-collective-variables)) |
| **Axis** | enabled for the distance along an axis only |

The atoms can also be chosen with the **selection criteria of EasyHybrid**, the same as the Terminal's
`select` ([chapter 4](selections.md)): `chain`, `resi`, `resn`, `name` and `symbol`, combined with AND,
with ranges and lists (`resi=10-20`, `name=CA,CB`), and `not_<key>` to exclude. Separate the atoms (or
groups) with `;`, one slot per atom in an atom variable:

```
resi=1 name=CA ; resi=4 name=CA        distance between two CA atoms
resi=0-2 ; resi=9-10                   centre-of-mass distance of two groups
```

Each slot of an atom variable must match exactly one atom: a slot that matches several atoms (for example
`name=CA` without `resi=`) is an error that says which slot. The window shows what the text selects under the
field: the indices of each slot, or the error in red. A criterion uses the atoms of the active system, so load
the system first.

The atoms can also come from the 3D view. **Use picked atoms** fills the field with the atoms picked
\#1 to #4 (in Picking mode, in that order), and **Use viewing selection** with the atoms selected in
Viewing mode ([chapter 4](selections.md)). The picked atoms are for atom variables; a group variable takes the viewing selection as one
group (gyration and RMSD), or criteria and indices for two groups.

The window has two tabs. **Setup** holds the variable, the parameters and **Start**. **Results** holds
the summary of the last run (the number of hills, the minimum of the free energy, the range of the
hill centres) and the two plots, after **Show results**.

**Start** runs the job, one per system, like any other simulation: it appears in the Process Manager
([chapter 15](process-manager.md)). When it finishes, **Show results** plots the free energy along
the CV and the value of the CV at each hill, against time. The window keeps the folder of the last
run it started.

## 33.3 Collective variables

| CV | Atoms | Unit | Typical sigma | What it describes |
|---|---|---|---|---|
| Distance | 2 atoms | Å | 0.05–0.1 | separation of two atoms: bond breaking, approach |
| Angle | 3 atoms (vertex in the middle) | degrees | 3–10 | bending |
| Dihedral | 4 atoms | degrees | 5–20 | torsion. Periodic: hills wrap around ±180° |
| Centre-of-mass distance | 2 groups | Å | 0.05–0.2 | separation of two molecules or domains, e.g. ligand and protein |
| Distance difference | 4 atoms: d(a,b) − d(c,d) | Å | 0.05–0.1 | a bond breaking while another forms (proton or group transfer) |
| Coordination number | 2 groups | dimensionless | 0.05–0.1 | number of contacts between two groups, through the switching function s(r) = (1 − (r/r0)ⁿ)/(1 − (r/r0)ᵐ). Close to 1 for contacts, 0 beyond r0 |
| Radius of gyration | 1 group | Å | 0.05–0.2 | compactness: folding and unfolding |
| Distance along an axis | 2 atoms, and x, y or z | Å | 0.05–0.1 | the component of a distance along a membrane normal or any axis. It can be negative |
| RMSD to the start | 1 group | Å | 0.02–0.1 | departure from the starting structure, after superposition |

Notes on the variables:

- **Coordination**: the parameters are the switching distance r0 (Å), and the exponents n and m (m must
  be greater than n; 6 and 12 are the usual values). The sum runs over all pairs between the two groups,
  so it costs about the product of the group sizes at every step.
- **Distance difference** is the way to express a bond breaking and forming at once. It is the only
  combination offered; a general expression of several CVs is not available.
- **RMSD** uses, as reference, the positions of the group at the start of the run.
- **Centre of mass** uses the masses of the atoms of the system. The radius of gyration too.

## 33.4 Output

The results go to `<working folder>/<Name>/`:

| File | Contents |
|---|---|
| `hills.dat` | one line per hill: MD step, the CV (in its unit), the bias at the CV (kJ/mol) and the height of the hill (kJ/mol) |
| `fes.dat` | the free energy along the CV: the CV, the free energy (kJ/mol), with minimum 0. For a dihedral, 360 points over the full period |
| the trajectory (`<Name>.ptGeo`) | the frames of the MD, every 100 steps |
| `output.log` | the log of the MD, as in any molecular dynamics run |

The free-energy profile is the file to look at. The hills file shows how the CV was explored: a good run
visits the whole range of the CV, and its hills move across the minima and the barriers.

## 33.5 Choosing the parameters

- **Sigma** should be about the size of the CV's fluctuations in an unbiased run. A value much smaller
  gives a noisy profile; a value much larger smooths out the minima.
- **Height** of 0.5–2 kJ/mol with a pace of 25–100 steps is a typical start. The bias grows at a rate of
  height divided by pace (per step): a larger height or a smaller pace fills the minima faster.
- **Well-tempered** (γ between about 5 and 10) is the safer choice for an unknown barrier: the bias
  saturates and the profile does not depend much on the height.
- **Convergence**: standard metadynamics keeps adding bias, so the profile stays noisy and the value of
  the bias keeps growing. The profile is converged when its shape stops changing over the second half of
  the run. With well-tempered metadynamics, the height of the hills falls towards zero.
- **Repeat the run** with another seed (the `seed` of the MD, in the API) before trusting a barrier.
  Differences between replicates are the honest error of the profile.

## 33.6 Examples

The folder `examples/metadynamics/` has one script per CV. Each one runs a short metadynamics job on
cyclohexane (the DYFF system of the feneb tutorial) and prints a summary of the hills and of the free
energy:

| Script | CV | Atoms |
|---|---|---|
| `01_distance.py` | distance | 1, 4 |
| `02_angle.py` | angle | 0, 1, 2 |
| `03_dihedral.py` | dihedral | 0, 1, 2, 3 |
| `04_com_distance.py` | centre-of-mass distance | groups {0, 1} and {3, 4} |
| `05_distance_difference.py` | distance difference | d(0,1) − d(3,7) |
| `06_coordination.py` | coordination number | groups {0, 1} and {3, 4}, r0 = 2.5 Å |
| `07_gyration.py` | radius of gyration | ring carbons 0–5 |
| `08_axis_distance.py` | distance along the z axis | 2, 7 |
| `09_rmsd.py` | RMSD to the start | ring carbons 0–5 |

Run one of them from its folder, with pDynamo3 importable as for the EasyHybrid application:

```bash
cd examples/metadynamics
python3 04_com_distance.py
```

Each script is short: it fills in the CV, its atoms and the hill width, and calls the shared helper
`metad_common.py`. The output goes to `examples/metadynamics/results/<cv>/`. The example for the
centre-of-mass distance gives the run in the figure above (100 hills; the profile has its minimum near
1.6 Å). The examples are short, to show the workflow: they are not converged production runs.

## 33.7 Analysing a run

Analysis > Metadynamics Analysis... opens the analysis window. Give the folder of a run (the folder
with `run.json`, `hills.dat` and `fes.dat`, next to the trajectory `<name>.ptGeo`) and press **Analyse**.
The window reads the hills, rebuilds the free energy, and, if the system of the run is loaded, reads the
trajectory frame by frame. It has five tabs:

- **Overview**: the free energy at the end of the run with its minima, the hill centres in time, a
  histogram of the hill centres, and an occupancy map (CV against time).
- **Convergence**: the free energy rebuilt at 10%, 20%, ... 100% of the run, the change of the profile
  between checkpoints (a dashed line marks 1 kJ/mol), the bias at each hill with a moving average,
  the hill height in time, and the growth of the bias.
- **Trajectory**: the CV, the bias at each frame, the RMSD to the first frame, the radius of gyration,
  a map of the displacement of each atom, and the CV against the RMSD. A slider moves a marker on every
  plot; **Show trajectory in 3D** imports the trajectory as an object, and the slider then moves the
  frame of the 3D view.
- **Replicas**: the free energy of several runs of the same system on one set of axes, with a table of
  their last bias and minima (add a run with **Add replica...**).
- **Summary**: the numbers of the run and a verdict on convergence (for example, "profile stable" when
  the change of the last 10% of the run is small, and whether the bias is still growing).

**Export figures** writes every plot as a PNG into `<run>/analysis/figures`.

![The free energy at 10% to 100% of a well-tempered run: the minimum is fixed early, while the walls keep rising](figures/simulations/metadynamics_analysis_convergence.png)

![The trajectory tab, at frame 100 of the run: the markers show the frame, and the 3D view shows the same frame](figures/simulations/metadynamics_analysis_trajectory.png)

The convergence verdict is a guide, not a proof. A stable profile with a bias that still grows
means the hills are still being added at the same places: the profile can be stable and still
not be the true free energy.

## 33.8 Limitations

- Only one CV is biased at a time. Multi-dimensional metadynamics is not available.
- The free energy is the bias only: it is not corrected for the change of the entropy along the CV, and
  it depends on the CV chosen. Check that the CV separates the states you care about.
- The run is a single MD. For a QC/MM system, every step needs a QC energy and gradient, so the run is
  much slower than a classical one.
