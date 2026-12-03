---
title: Free-energy paths with FENEB: three model systems
section: Tutorials
order: 13
kind: Tutorial
summary: The free-energy nudged elastic band on cyclohexane and alanine dipeptide, checked against a harmonic reference and against the published FENEB numbers.
examples: 13_feneb_validation
---
# Free-energy paths with FENEB: three model systems

> Written for the EasyHybrid 3.2 development version (2026-11-25). Every number and figure comes
> from the scripts in `examples/tutorials/13_feneb_validation/scripts/`, run with that version.

The [NEB tutorial](neb_cyclohexane_tutorial.html) finds the lowest **potential energy** path
between two structures. At finite temperature the relevant quantity is the **free energy** *A*:
the path a molecule actually follows, and the barrier that sets its rate, include entropy. The
**free-energy nudged elastic band** (FENEB; J. A. Semelak, A. Zeida, N. O. Foglia, D. A. Estrin,
*J. Chem. Theory Comput.* **2023**, 19, 6273) keeps the NEB idea (a chain of images between two
end states, relaxed perpendicular to the chain and kept evenly spaced) but replaces the energy
gradient of each image by a **mean force** estimated from a short restrained molecular dynamics
(MD) run.

This tutorial runs FENEB on three small systems where the answer is known, so that every part of
the method can be checked:

| # | System | Force field | Reaction coordinate space (RCS) | Checked against |
|---|---|---|---|---|
| 1 | cyclohexane, chair → twist-boat | DYFF | x, y, z of the 6 ring carbons (18 dimensions) | a harmonic free energy computed on the same surface |
| 2 | alanine dipeptide, C7eq → C7ax, in vacuo | AMBER (the authors' own files) | x, y, z of the 5 backbone atoms of φ and ψ (15 dimensions) | the published FENEB result (case 1 of the paper) |
| 3 | alanine dipeptide, C7eq → C7ax, in vacuo | OPLS-AA | the dihedrals φ and ψ (2 dimensions) | systems 2 and the paper |

It is longer than the other tutorials: besides how to run FENEB, it shows what to look at to decide
whether a FENEB result can be trusted.

---

## 0. How FENEB works

Each image *i* of the band is a **reference vector** z*ᵢ* in the RCS: target positions for a
harmonic restraint on the RCS coordinates ξ (atom positions, distances or dihedrals),

  E_restraint = k (ξ − zᵢ)²  (pDynamo convention; the paper writes ½ k_ref (ξ − z)², so **k_ref = 2k**).

With the restraint switched on, a restrained MD run of image *i* samples the mean ⟨ξ⟩ᵢ. Because the
restraint pulls ξ toward zᵢ and the rest of the system pulls it downhill, the displacement of the
mean measures the free-energy gradient (umbrella integration):

  −∇A(zᵢ) ≈ 2k (⟨ξ⟩ᵢ − zᵢ)   (the *mean force* on the image).

![One FENEB iteration](figures/feneb_validation_tutorial/05_method_scheme.png)
*Figure 1. One iteration. Each image is restrained around its reference zᵢ (square); its MD run
samples a mean ⟨q⟩ᵢ (circle) displaced downhill; that displacement is the mean force. The
component of the force perpendicular to the band moves the image toward the minimum free-energy
path; the component along the band is discarded, and the images are re-spaced evenly.*

An iteration therefore is: (1) restrained MD of every image (independent: they run in parallel);
(2) mean forces; (3) the perpendicular part of each force moves its image; (4) the images are
re-spaced along the band. The free-energy profile along the band is the integral of the mean force
from image to image (trapezoidal rule). Two optimizers are available:

| Optimizer | Step | Used here for |
|---|---|---|
| **FIRE** (default) | the reference zᵢ moves under the mean force with an adaptive, velocity-based step; the step size is chosen automatically from the restraint stiffness | systems 1 and 3 |
| **Steepest descent from the mean** (Semelak *et al.*) | each image jumps to its sampled mean ⟨ξ⟩ᵢ, then moves a small fixed distance (0.0001–0.005 Å, chosen from the size of the force) along the perpendicular force | system 2 (the paper's protocol) |

Three numbers summarize a run: the **largest perpendicular force** on any image (convergence), the
**one-iteration sampling noise** of the mean force (the floor that force cannot go below), and the
**free-energy profile** averaged over the last iterations.

### Files

All files are in `examples/tutorials/13_feneb_validation/` of the EasyHybrid folder
(`README.md` there lists them in detail):

| Folder | Content |
|---|---|
| `inputs/cyclohexane/` | `cyclohexane_DYFF.pkl` (the system), `chair` and `twistboat` (`.pkl` and `.xyz`), `initial_band.ptGeo` |
| `inputs/alanine_dipeptide_amber/` | `ALAD_AMBER_vacuum.pkl`, `C7eq_start` and `C7ax_start` (`.pkl`, `.xyz`) |
| `inputs/alanine_dipeptide_opls/` | `ALAD_OPLS_vacuum.pkl`, `C7eq` and `C7ax` (`.pkl`, `.xyz`) |
| `scripts/` | `run_cyclohexane.py`, `run_alad_amber.py`, `run_alad_opls.py` (the same settings as the window), `make_figures.py`, `collect_results.py`, `scan_phi_psi.py`, `make_inputs.py` |
| `results/` | the per-iteration data of the runs shown here, from which every figure is drawn |

Atom indices are **0-based** everywhere. The `.pkl` systems open with **File → Open** (file type
*pkl*); the extra coordinates are imported with **File → Import Data...**, *As a new object* of the
same system.

---

## 1. The FENEB window

**Simulate → FENEB** opens a window with five tabs (Figures 2–5). Every field is in one of three
levels:

| Level | Where | Meaning |
|---|---|---|
| **Basic** | always visible | set it for every run: structures, atoms, force constant, MD length, method, iterations, tolerance |
| **Advanced** | collapsed sections marked *Advanced* | the default works for most systems; change it when the situation asks for it (convergence statistics, integrator, trajectory output, the intermediate structure, the settings of the extremes optimization) |
| **Expert** | collapsed section marked *Expert* | set by the chosen method; change it only to reproduce a specific implementation |

The tooltip of every field states its level, its default and when (or whether) to change it. A
collapsed section shows *modified* in its title when one of its values differs from the default, so
nothing changed there goes unnoticed. Choosing the **Method** also sets the Expert settings that go
with it.

![Input setup](figures/feneb_validation_tutorial/01_input_setup.png)
*Figure 2. Input Setup: how the initial band is built (the two Advanced sections expanded).*

| Input type | The initial band |
|---|---|
| From Coordinates | one structure; the targets of a collective-variable RCS follow a typed range (*not* for a Cartesian RCS) |
| From Trajectory / From Multi-frame Object | one image per frame of a `.ptGeo` folder or of an object (a scan, an NEB, an earlier FENEB) |
| **Reactant / Product** | interpolated between two structures: pDynamo's *growing string* (all atoms, relaxed), or the paper's *linear interpolation of the RCS* (the other atoms copied from the reactant), optionally through an intermediate structure. The two ends can first be **optimized on the free-energy surface** (restrained MD + steepest descent until the mean force on them is small) |

![Reaction coordinates](figures/feneb_validation_tutorial/02_reaction_coordinates.png)
*Figure 3. Reaction Coordinates with a Cartesian RCS: the atoms (from the current selection), the
force constant k, and its value in the paper's convention.*

**Reaction coordinate space**: *collective variables* (one or two distances, multiple distances or
dihedrals, as in Umbrella Sampling) or *Cartesian coordinates of selected atoms* (the RCS of the
paper: 3 dimensions per atom). For a Cartesian RCS the window shows the thermal width √(kT/2k) of
the restraint: images closer than about that distance overlap. **Remove rigid-body drift**
superimposes every image on the first one after each update (isolated molecules only; see
section 3.4).

![Sampling](figures/feneb_validation_tutorial/03_sampling.png)
*Figure 4. Sampling: the restrained MD run of every image in every iteration (Langevin). The time
step, the collision frequency and the trajectory output are in Advanced sections; here the
integrator section shows* modified *because the collision frequency is set to the paper's 5 ps⁻¹.*

The equilibration steps of every iteration are discarded; the production steps give the mean
force. **Number of Processes**: images of one iteration run in parallel (one process per image is
best).

![Band optimization](figures/feneb_validation_tutorial/04_band_optimization.png)
*Figure 5. Band Optimization with the Semelak et al. method (system 2), both sections expanded.
The Expert values are the ones this method sets.*

| Field | Level | Meaning |
|---|---|---|
| Method | Basic | *Standard* (FIRE, automatic step) or the *Semelak et al. 2023 protocol* (steepest descent from the mean); also sets the Expert fields |
| Max. iterations / Force tolerance | Basic | stop when the force drops under the tolerance; a negative tolerance runs a fixed number of iterations |
| Convergence window | Advanced | the force is averaged over this many iterations before the test (sampling noise averages out, a real residual force does not) |
| Displacement tolerance | Advanced | optional: also stop when no image moved more than this over the window |
| Profile averaging | Advanced | the reported profile is the mean ± SD over this many last iterations |
| Random seed | Advanced | every image and iteration gets its own reproducible random stream from it |
| Force metric | Advanced | RMS over components, RMS over atoms, or the largest atomic force (the FENEB paper) |
| Band scheme, spring | Expert | *re-space images* after each step (default) or spring forces |
| Tangent | Expert | improved (Henkelman–Jónsson), bisector, or central secant (the paper's eq. 6) |
| Projection, Step rule | Expert | Semelak et al. only: the whole RCS (paper text) or per atom (the authors' program); the step thresholds of the paper text or of the authors' code |

**Output**: the job folder gets `output.log` (one line per iteration, then the profile table),
`band.ptGeo` (the band), `data_collection/window<N>.ptRes` and `data_collection_traj/` (each image's
last production run, readable by the Umbrella Sampling Browser), and `feneb.restart` (to continue
a run).

---

## 2. System 1: cyclohexane, chair → twist-boat

The ring flip of the [NEB tutorial](neb_cyclohexane_tutorial.html), now on the free-energy surface.
It is the cheapest test with an independent answer: for this small, stiff molecule a **harmonic
estimate of the same restrained free energy** can be computed from Hessians, so FENEB can be checked
number by number.

### 2.1 Setup

1. **File → Open** `inputs/cyclohexane/cyclohexane_DYFF.pkl` (cyclohexane, DYFF, already minimized).
2. **Simulate → FENEB**, **Input Setup**: *From Trajectory*, folder `inputs/cyclohexane/initial_band.ptGeo`
   (15 frames). This band was made by `make_inputs.py`: the six ring carbons interpolated linearly
   from the chair to the twist-boat, and every image minimized with its carbons held there, so the
   hydrogens follow smoothly.
3. **Reaction Coordinates**: *Cartesian coordinates of selected atoms*; select the six carbons and
   click **Use current selection** (or type `0 3 6 9 12 15`); **k = 1000** kJ mol⁻¹ Å⁻²; uncheck
   *Remove rigid-body drift* to reproduce the run shown here (with FIRE it makes no difference, see
   3.4).
4. **Sampling**: equilibration 1000, production 10000 steps, time step 0.001 ps, 300 K, collision
   frequency 25 ps⁻¹, **Number of Processes 15**.
5. **Band Optimization**: max. iterations 300, force tolerance **1.5**, optimizer *FIRE*, band scheme
   *re-space*, tangent *improved*, convergence window **10**, displacement tolerance 0.002, profile
   averaging 20, random seed 1, force metric *automatic* (RMS over components).
6. **Run** (about one minute). Script: `python3 scripts/run_cyclohexane.py --seed 1`.

Two choices matter here. **The twist-boat must keep the chair's atom labels**: the file
`05_neb_cyclohexane/cyclohexane_twistboat.xyz` swaps axial and equatorial hydrogens on some
carbons, and interpolating to it drags hydrogens through each other. `twistboat.pkl` was grown from
the chair instead. **k must be stiff enough** to hold every image where it is: with k = 200 the
image at the top of the barrier jumps between chair-like and twist-boat-like rings during its MD,
the mean force averages two basins, and the barrier comes out about 12 kJ/mol too low. With
k = 1000 the thermal width of each carbon is √(kT/2k) = 0.035 Å.

### 2.2 Results

![Cyclohexane convergence](figures/feneb_validation_tutorial/10_cyclohexane_convergence.png)
*Figure 6. Convergence. The largest force on an image falls from 26 to 2–4 kJ mol⁻¹ Å⁻¹ in 15
iterations and then fluctuates; the one-iteration sampling noise is about 1.1. The force averaged
over 10 iterations reaches the tolerance at iteration 17.*

![Cyclohexane profile](figures/feneb_validation_tutorial/11_cyclohexane_profile.png)
*Figure 7. Free energy along the converged band, the potential energy along an energy NEB of the
same surface, and the harmonic tethered free energy at the saddle point and at the twist-boat.*

![Ring torsions](figures/feneb_validation_tutorial/12_cyclohexane_torsions.png)
*Figure 8. The six ring torsions of each image: ±57° alternating in the chair, (30°, 30°, −63°)
twice in the twist-boat. At the top (image 8) three consecutive torsions are near zero
(−18°, −12°, −6° on one side): the half-chair.*

| kJ mol⁻¹, relative to the chair | Half-chair (barrier) | Twist-boat |
|---|---|---|
| **FENEB** (mean ± SD of the last 17 iterations) | **57.2 ± 1.2** | **29.8 ± 0.8** |
| Harmonic free energy, same restraint (E + ½kT ln det(H + 2k on the carbons)) | 57.4 | 30.0 |
| Potential energy (energy NEB, Baker saddle) | 59.4 | 30.7 |
| Harmonic free energy of the whole basin (all modes free) | 54.6 | 28.4 |

The reference numbers come from `examples/validation/feneb_cyclohexane/02_harmonic_reference.py`.
Three earlier runs with other seeds gave barriers of 56.3, 56.8 and 57.4 kJ/mol.

### 2.3 Discussion

**FENEB reproduces the harmonic estimate of the same quantity within 0.2 kJ/mol.** Both describe the
free energy of a *point* of the RCS: the six carbons are held, everything else (the twelve
hydrogens and the small vibrations of the carbons in their restraints) is averaged. The agreement
checks the whole chain of the method: the sign and the factor 2 of the mean force, the
perpendicular projection, the spacing, and the integration of the profile.

**The entropy is small but visible.** The free-energy barrier is 2 kJ/mol below the potential-energy
barrier: the half-chair is slightly floppier than the chair. A free energy of the *whole basin*
(the usual RRHO number, every mode free) is a different quantity and is 2–3 kJ/mol lower again;
compare it with experiment, not with a FENEB profile.

**DYFF, not FENEB, sets the absolute numbers**: the experimental barrier of the ring inversion is
about 45 kJ/mol (10.8 kcal/mol) and the twist-boat about 23 kJ/mol above the chair.

---

## 3. System 2: alanine dipeptide with the paper's protocol (AMBER)

Case 1 of Semelak *et al.*: the C7eq → C7ax change of alanine dipeptide in vacuo. The system and the
starting structures are the authors' own (`ALAD.prmtop` and the `.rst7` files of the tutorial in
[github.com/MALBECC/feneb](https://github.com/MALBECC/feneb)); the RCS is the Cartesian position of the
five atoms that define φ and ψ: C, N, CA, C, N (indices 4 6 8 14 16).

### 3.1 Setup

1. **File → Open** `inputs/alanine_dipeptide_amber/ALAD_AMBER_vacuum.pkl`.
2. **File → Import Data...** `C7eq_start.xyz` and `C7ax_start.xyz` (same folder), each *as a new object*.
   They are MD snapshots near the two minima, not minimized structures: the free-energy
   optimization of the extremes takes care of that.
3. **Simulate → FENEB**, **Input Setup** (Figure 2): *Reactant / Product*, reactant `C7eq_start`,
   product `C7ax_start`, **15** images, initial band *Linear in the RCS, other atoms from the
   reactant*; check **Optimize the reactant and product on the free-energy surface first**: k for
   the extremes **209.2**, max. iterations 50, production steps **200000**, tolerance **10.46**.
4. **Reaction Coordinates** (Figure 3): *Cartesian*, atoms `4 6 8 14 16`, **k = 1046**; **Remove
   rigid-body drift** checked.
5. **Sampling** (Figure 4): equilibration **5000**, production **5000**, time step 0.001 ps, 300 K,
   collision frequency **5** ps⁻¹, 15 processes.
6. **Band Optimization** (Figure 5): max. iterations **100**, force tolerance **−1** (run all 100),
   optimizer *Steepest descent from the mean*, tangent *Central secant*, profile averaging 20,
   random seed 1, force metric *Maximum atomic force*, projection **Per atom**, step rule
   **Authors' code**.
7. **Run**. Script: `python3 scripts/run_alad_amber.py --variant executable --seed 1`
   (15–30 minutes on 32 cores; most of it is the 200 ps runs of the extremes).

How the paper's settings translate:

| Paper (AMBER, kcal) | Here (pDynamo, kJ) | Note |
|---|---|---|
| bias ½ k_ref Δx², k_ref = 500 kcal mol⁻¹ Å⁻² (band), 100 (extremes) | E = k Δx², k = k_ref/2: **1046** and **209.2** kJ mol⁻¹ Å⁻² | |
| Langevin, γ = 5 ps⁻¹, 300 K, 1 fs, 10 ps per iteration, first 5 ps discarded | equilibration 5000 + production 5000 steps | |
| extremes: 200 ps, until \|∇A\| < 2.5 kcal mol⁻¹ Å⁻¹ | production 200000, tolerance 10.46 kJ mol⁻¹ Å⁻¹ | |
| 15 images, linear interpolation of the RCS atoms | *Linear in the RCS* | the other atoms come from the reactant |
| step 0.005 / 0.002 / 0.001 / 0.0001 Å by the size of the force | step rule *Authors' code* | the paper's text gives other thresholds (5 / 2.5 kcal mol⁻¹ Å⁻¹): *Paper text* |
| tangent (q_{i+1} − q_{i−1}) / \|…\| (eq. 6) | *Central secant* | |
| perpendicular force and springs | *Per atom* | the authors' program projects each atom on its own tangent; the paper's equations are written for the whole RCS: *Full RCS space* |

The last three rows come from reading and compiling the authors' Fortran
(`examples/validation/feneb_estrin2023/reference_code_comparison/`).

### 3.2 The extremes

| Extreme | Iterations (200 ps each) | Final \|∇A\|max (kcal mol⁻¹ Å⁻¹) | φ, ψ of the last frame |
|---|---|---|---|
| C7eq | 2 | 1.42 | −81°, 47° |
| C7ax | 3 | 1.09 | 60°, −35° |

Both pass the paper's criterion (2.5) in two or three iterations: the starting structures were
already close to the free-energy minima.

### 3.3 Results

Three variants were run with the same seed: the authors' program with and without alignment, and
the paper's equations (*Full RCS space*, *Paper text* step rule) with alignment.

![Convergence, alanine dipeptide AMBER](figures/feneb_validation_tutorial/21_alad_amber_convergence.png)
*Figure 9. The largest atomic perpendicular force on any image, per iteration (the metric of the
paper's Figure 4).*

![Profiles, alanine dipeptide AMBER](figures/feneb_validation_tutorial/22_alad_amber_profiles.png)
*Figure 10. Free-energy profiles, mean ± SD of the last 20 iterations.*

![Band length](figures/feneb_validation_tutorial/23_alad_amber_band_length.png)
*Figure 11. Length of the band in the RCS (sum of the distances between consecutive images).*

![Paths](figures/feneb_validation_tutorial/24_alad_amber_paths.png)
*Figure 12. The final bands projected on (φ, ψ), over the relaxed potential-energy map of the same
force field (a potential energy map, made by `scan_phi_psi.py`, not a free-energy surface).*

| Variant | Barrier, last iteration | Barrier, mean ± SD of last 20 | C7ax − C7eq | \|∇⊥A\|max, last 10 iterations | Band length |
|---|---|---|---|---|---|
| **Authors' program, aligned**, seed 1 | 8.83 | **8.12 ± 0.34** | 0.07 | **4.95 ± 0.90** | 0.90 Å |
| Authors' program, aligned, seed 2 | 8.15 | 7.97 ± 0.24 | −0.04 | 5.07 ± 1.33 | 0.92 Å |
| Authors' program, not aligned, seed 1 | 8.96 | 9.58 ± 1.10 | 4.14 | 14.3 ± 6.8 | 1.77 Å |
| Paper's equations, aligned, seed 1 | 8.55 | 7.83 ± 0.43 | 0.99 | 6.13 ± 1.50 | 1.41 Å |
| **Paper** (10 ps per iteration) | 8.0 | | | 5 ± 2 | |

Free energies in kcal mol⁻¹, forces in kcal mol⁻¹ Å⁻¹. The top of every aligned band is image 8;
its last MD frame lies between (φ, ψ) = (−5°, 8°) and (13°, −28°).

### 3.4 Discussion

**The paper is reproduced.** With the authors' program reproduced step by step and the band aligned,
the barrier is 8.1 and 8.0 kcal/mol for two independent seeds (paper: 8.0), and the force levels off
at 5 ± 1 kcal mol⁻¹ Å⁻¹, the plateau of the paper's Figure 4. As in the paper, the force never
reaches the usual NEB criterion (2.25): the profile is converged long before the force is.

**The barrier is robust; the force plateau is not.** The paper's equations written for the full RCS
give the same barrier (7.8) but a higher plateau (6.1): projecting each atom on its own tangent
removes more of the force than projecting the whole RCS on one tangent. Compare forces with the
paper only with *Per atom* and *Maximum atomic force*.

**Without alignment the band drifts.** A Cartesian RCS lives in the laboratory frame. In the paper's
optimizer every image jumps to its sampled mean each iteration, and that mean also contains a small
random rotation and translation of the molecule, which costs no free energy and that nothing pulls
back. With independent noise in each image (here every image has its own random stream) the images
drift apart: the band grows from 1.1 to 1.8 Å (Figure 11), the force stays at 10–20, and the
profile becomes biased: 9.6 kcal/mol barrier, the C7ax minimum 4 kcal/mol above C7eq instead of
≈ 0. **Remove rigid-body drift** removes it (band constant at 0.9 Å). In the authors' tutorial all
images share one fixed random seed, which keeps them drifting together; that is probably why the
paper did not need this step. FIRE (systems 1 and 3) moves the references by the mean force only
and does not drift.

**The full-RCS variant also lengthens** (0.9 → 1.4 Å, Figure 11), here not by rigid motion but
because the band meanders; its profile is still close to the others.

**Uncertainty.** The ± in the tables is the spread of the profile over the last 20 iterations. The
difference between independent runs is larger: the last-iteration barrier of seeds 1 and 2 differs
by 0.7 kcal/mol, the 20-iteration means by 0.15. Report the mean of several independent runs.
Runs are reproducible to the last digit with the same inputs and seed, but MD is chaotic: an input
that differs by 10⁻⁸ (for example the same topology read from the `.prmtop` instead of the `.pkl`)
gives an independent run.

---

## 4. System 3: alanine dipeptide with (φ, ψ) as the RCS (OPLS)

The same conformational change with a **collective-variable** RCS: the two dihedrals themselves,
2 dimensions instead of 15. This is the cheapest kind of FENEB and the natural choice when a few
coordinates describe the process.

### 4.1 Setup

1. **File → Open** `inputs/alanine_dipeptide_opls/ALAD_OPLS_vacuum.pkl`; import `C7eq.xyz` and
   `C7ax.xyz` as new objects (the two minima of a relaxed (φ, ψ) scan with OPLS).
2. **Input Setup**: *Reactant / Product*, **25** images, initial band *Growing string*.
3. **Reaction Coordinates**: *Collective variables*; RC1 *dihedral*, atoms 4 6 8 14, force constant
   **1.0** kJ mol⁻¹ deg⁻²; check **Reaction Coordinate 2**: *dihedral*, atoms 6 8 14 16, 1.0. The
   thermal width of each window is √(kT/2k) ≈ 1.1°.
4. **Sampling**: equilibration 2000, production 10000 steps, 0.001 ps, 300 K, 25 ps⁻¹.
5. **Band Optimization**: max. iterations 150, tolerance **0.05** kJ mol⁻¹ deg⁻¹, *FIRE*, *re-space*,
   *improved* tangent, convergence window 10, displacement tolerance 0.5°, profile averaging 20,
   seed 1.
6. **Run** (10–15 minutes). Script: `python3 scripts/run_alad_opls.py --seed 1`.

### 4.2 Results

![Convergence, OPLS](figures/feneb_validation_tutorial/30_alad_opls_convergence.png)
*Figure 13. Convergence: the force falls slowly from 0.3 to 0.05–0.1 kJ mol⁻¹ deg⁻¹; its
10-iteration average reaches the tolerance at iteration 101. The sampling noise is 0.05.*

![Paths, OPLS](figures/feneb_validation_tutorial/31_alad_opls_paths.png)
*Figure 14. The initial band (growing string, nearly straight) and the converged band, over the
relaxed potential-energy map of OPLS.*

![Profile, OPLS](figures/feneb_validation_tutorial/32_alad_opls_profile.png)
*Figure 15. The free-energy profile along the converged band (mean ± SD of the last 20 iterations).*

| kcal mol⁻¹ | Barrier | C7ax − C7eq | Top of the band (φ, ψ) |
|---|---|---|---|
| Initial band (iteration 0) | 8.3 | 3.3 | |
| **Converged band** (101 iterations) | **7.95 ± 0.28** | **2.92 ± 0.35** | (−1°, −47°) |

### 4.3 Discussion

**The band finds a different path from the initial guess.** The growing string goes nearly straight
across the map. The converged band first lowers ψ at φ ≈ −80° (C7eq → the αR region), then crosses
φ = 0 at ψ ≈ −45° to C7ax (Figure 14): the known route of this transition, and the same crossing
region as the AMBER bands (Figure 12). The barrier drops only from 8.3 to 8.0 kcal/mol: in two
dimensions a reasonable initial path is already close.

**A (φ, ψ) profile and a Cartesian profile are different quantities.** Here A(φ, ψ) is the free
energy as a function of the two angles, everything else averaged; with a Cartesian RCS it is a
function of the positions of five atoms. The barriers happen to be close (8.0 here, 8.0 for AMBER
in section 3), but the force fields differ too: OPLS puts C7ax 2.9 kcal/mol above C7eq, the AMBER
file about 0. The agreement of barriers is not a test of either; system 1 is the quantitative test,
system 2 the reproduction.

**Convergence is noise-limited.** With 10 ps per image the averaged force needs about 100
iterations to drop under 0.05, while the profile changes little after 40 (Figure 15 has an SD of
0.3 kcal/mol). Spending more MD per iteration lowers the noise; spending more iterations does not.

---

## Continuing a run

A run that stopped at its iteration limit does not need to start again. In the FENEB window choose
**Input Type → Continue a previous run** and pick the run folder (it holds `feneb.restart`). Images,
structures, velocities, optimizer state and every setting that defines the band come from that file, and the
corresponding fields are greyed out. You choose how many **more** iterations to do, the force tolerance, the
number of processes and the output name (proposed: `<previous>_cont`). The active system must be the one of
that run. The iteration history is copied to the new folder, so the analysis window shows the whole run, and
the continued run gives the same numbers as one long run with the same seed. The same system with a
different setting (k, sampling length, optimizer) needs a new run: use the final `band.ptGeo` with
**From Trajectory**.

## Running FENEB on a remote machine

FENEB is a remote job type like the others: choose the machine in *Simulate > Run Simulations On* and press
**Run** in the FENEB window. The input (system, structures, parameters and, for a continuation, `feneb.restart`
and `feneb_history.jsonl`) is sent, the run uses as many processes as **Processes** on that machine, and the
output folder comes back when it finishes; the Process Manager follows the job. The machine must have this
pDynamo3 version with `addOns/pyFENEB` (a profile with *sync pDynamo* sends it, or the copy must be current).

## Analysing your own runs

*Analysis → FENEB Analysis* reads the folder of a run (the window's runs write `feneb_history.jsonl` there, one
line per iteration, readable while the job is still running; the `history.json` files of this tutorial's
scripts also load, and so do runs written before that file existed, from `output.log` and `feneb.restart`).
WHAM is not the right tool here: the windows move every iteration, and the RCS has 15 to 18 dimensions.

The window opens with a menu bar (no toolbar: every action is in a menu, so nothing is repeated):

* **File:** open a run folder (Ctrl+O), add another run for comparison, and export the report, the profile (CSV)
  or the plots.
* **View:** *Follow a running job* (reloads it every 10 s) and the energy unit.
* **Analysis:** the last 20 iterations, the suggested start, select or clear images, and *Import structures*
  (Ctrl+I).

The **Profile** tab holds the averaging window: the first and last iterations, *Last 20* and *Suggest start*.
Every tab reads from it.

* **Summary:** plain-language checks (force against its tolerance and trend, band displacement, drift of the
  barrier between the two halves of the averaging window, overlap of neighbouring windows) and a text report.
* **Convergence:** perpendicular force, sampling noise, band displacement and length per iteration.
* **Profile:** the profile averaged over the chosen iterations, with a 95 % interval, and the barrier of every
  iteration with the averaged window marked.
* **Path:** the spacing of neighbouring windows in units of the thermal width of the restraint
  (σ = √(k_BT / 2k); below 2 the windows overlap comfortably), and the path in the RCS (a 2D RCS is drawn
  coloured by free energy).
* **Images:** a per-image table (s, A, SE, interval, step, overlap, force).
* **Compare:** the barriers of several runs (other seeds or protocols). The run-to-run SD is the honest error
  of the method.

**Selecting images.** Click points of the profile, of the path or of the spacing plot (or rows of the *Images*
tab); selected images are ringed in red, and clicking again deselects. To select several images of the
profile at once, hold **Shift** and drag a rectangle around them: every point inside is added to the selection;
with **Ctrl+Shift** the points inside are removed instead. A right click on a plot offers the
image under the pointer (select, show it in the *Images* tab), clearing the selection, importing the selected images (on the profile), and saving the plot as an
image.

**Importing structures.** *Import structures* creates a new EasyHybrid object from the selected images: from the
band (one structure per image, a path like an NEB), from the sampling trajectory of each image (every N-th frame
of its last restrained MD) or from the last sampled structure of each image. These need the folder of a run made
with the FENEB window (`band.ptGeo` and `data_collection_traj/window<N>.ptGeo`) and an EasyHybrid system with the
same atoms.

The errors of a single run account for correlation: profiles of successive iterations are not independent, so
the standard error uses the autocorrelation time of the barrier series and the intervals come from a
moving-block bootstrap. For the AMBER run shown in the figures below, the last 20 profiles give 8.12 ± 0.08 kcal/mol
(95 % [7.95, 8.26]); the second seed gives 7.97, and the spread between the two seeds (0.1 to 0.2 kcal/mol) is
larger than the single-run error, which is why replicas are worth running.

![Analysis window, summary](figures/feneb_validation_tutorial/06_analysis_summary.png)

![Analysis window, profile](figures/feneb_validation_tutorial/07_analysis_profile.png)

---

## 5. Summary

| System | RCS | Optimizer | FENEB | Reference | Agreement |
|---|---|---|---|---|---|
| Cyclohexane (DYFF) | 6 C atoms (18 D) | FIRE | 57.2 / 29.8 kJ/mol | harmonic, same restraint: 57.4 / 30.0 | 0.2 kJ/mol |
| Alanine dipeptide (AMBER) | 5 atoms (15 D) | paper, per atom, aligned | 8.1 / 8.0 kcal/mol (2 seeds) | paper: 8.0 | 0.1 kcal/mol |
| Alanine dipeptide (OPLS) | φ, ψ (2 D) | FIRE | 7.95 kcal/mol | (different force field and RCS) | |

### What to take from these runs

1. **Check the sampling noise first.** Every iteration of `output.log` reports the one-iteration
   noise of the mean force; the force cannot go below it. Set the force tolerance a little above it
   and use a **convergence window** (10): one noisy iteration then neither stops nor blocks the run.
2. **Choose k from the thermal width.** √(kT/2k) should be smaller than the distance between images
   and small enough that no image jumps between basins during its MD. If the MD of the top image
   visits both sides (look at its `data_collection_traj/window<N>.ptGeo`), increase k.
3. **Judge convergence by the profile.** Average the profile over the last iterations (profile
   averaging) and compare independent runs (random seed). The force of the paper's optimizer levels
   off well above 2.25 kcal mol⁻¹ Å⁻¹ even when the profile is converged.
4. **Align a Cartesian band of an isolated molecule** (*Remove rigid-body drift*) when using the
   paper's optimizer. With FIRE it is optional.
5. **To compare with the paper**, use its settings throughout (section 3.1). For new work FIRE with
   the default band scheme converges in fewer iterations (17 for cyclohexane).

---

## Notes

- The pDynamo restraint is E = k Δx² (no ½). A force constant from a paper or a program that writes
  ½ k Δx² (AMBER, the FENEB paper) is twice the value to type here.
- The mean force is computed from the image's own restraint target and every image's MD restarts
  from its last frame with new velocities only on the first iteration (afterwards they are kept).
- *Remove rigid-body drift* moves whole structures and is not available with a periodic box. Solvated
  systems (the paper's cases 2–4) are not covered by this tutorial.
- The AMBER files come from the authors' public repository, which has no license file; check before
  redistributing them.
- References: J. A. Semelak, A. Zeida, N. O. Foglia, D. A. Estrin, *J. Chem. Theory Comput.* **2023**,
  19, 6273 (FENEB); G. Henkelman, H. Jónsson, *J. Chem. Phys.* **2000**, 113, 9978 (improved
  tangent); E. Bitzek *et al.*, *Phys. Rev. Lett.* **2006**, 97, 170201 (FIRE); J. Kästner, W. Thiel,
  *J. Chem. Phys.* **2005**, 123, 144104 (umbrella integration).
