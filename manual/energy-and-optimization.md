# 16. Energy and geometry optimization

## 16.1 Single point energy

![Single Point Energy](figures/simulations/single_point.png)

**Simulate → Single Point Energy** (toolbar **Single Point Energy**) computes the energy of one
structure with the energy model of the active system (force field, QC model or both):

- **Coordinates** and **Frame**: the object and its frame (−1 = the last one);
- **Logfile** and **Working Folder**: where the log is written.

**Run** starts the job ([chapter 15](process-manager.md)). The log gives the total potential
energy and its terms: the bonded MM terms (bonds, angles, dihedrals, impropers), Lennard-Jones and
electrostatics, the QC energy and the QC/MM interaction, the restraints. Energies are in kJ/mol.
The Terminal command `energy` gives the same number for the active system at once.

Use it to check a new system before longer jobs: a very high energy points to overlapping atoms
or missing parameters; an SCF that does not converge, to a wrong charge or multiplicity of the QC
region.

## 16.2 Geometry optimization

![Geometry Optimization](figures/simulations/geometry_optimization.png)

**Simulate → Geometry Optimization** minimizes the energy, with fixed atoms and restraints
respected:

| Field | Meaning |
|---|---|
| **Coordinates** | the starting structure |
| **Method** | **Conjugate Gradient** (the robust default), **Steepest Descent** (very far from a minimum: clashes after solvation or building), **L-BFGS** (fast near a minimum), **Quasi-Newton** (small systems: keeps a Hessian), **FIRE** (robust for large systems and rough starting structures) |
| **Log Frequency** | one line of the log every N steps |
| **Maximum iterations** | the limit of steps |
| **RMS Grad. Tolerance** | the optimization stops when the RMS gradient is below it (kJ mol⁻¹ Å⁻¹). 0.1 is fine to relax a structure; use 0.01–0.001 before normal modes |
| **Save Trajectory**, **Format**, **Trajectory Frequency**, **Working Folder** | the frames of the optimization, every N steps |

When the job finishes, the optimized structure is added as a new object of the system. If the
limit of iterations is reached first, the job is reported as *Finished (not converged)*: run it
again from that structure, or with another method.

## 16.3 Practical notes

- **Solvated systems and new structures**: a few hundred steps of steepest descent or FIRE, then
  conjugate gradient. In big systems, fix the atoms far from the region of interest or restrain the
  solute while the solvent relaxes.
- **QC/MM systems**: the cost of each step is that of a QC energy and gradient. Optimize with a
  semiempirical method first, then refine with the final method.
- **Minima for normal modes** need a small RMS gradient (0.001–0.01); otherwise small imaginary
  frequencies appear ([chapter 18](normal-modes.md)).
- **Restraints** ([section 4.3](selections.md#43-the-selection-list-and-restraints)) are part of
  the energy: an optimization with restraints gives the minimum of the restrained surface.
- **Transition states** are not minima: use **Search Transition State (Baker)**
  ([chapter 20](reaction-paths.md)).
