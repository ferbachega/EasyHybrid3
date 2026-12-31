# 20. Reaction paths: NEB, CPR, transition states and IRC

| Tool | Needs | Gives |
|---|---|---|
| **Nudged Elastic Band (NEB)** | reactant and product structures | a chain of structures along the path, its highest point near the transition state |
| **Conjugate Peak Refinement...** (CPR) | reactant and product structures | a path whose highest point is refined to a saddle point |
| **Search Transition State (Baker)...** | a structure close to the transition state | a first-order saddle point (one imaginary frequency) |
| **IRC / Reaction Path...** | a converged transition state | the path downhill to reactants and products |

A usual sequence: a scan or an NEB/CPR path → the TS search from its highest point → **Normal
Modes** to check one imaginary frequency → the IRC to confirm which minima the TS connects.

Reactant and product structures must be objects of the same system (same atoms, in the same
order), for example two optimized frames of a scan.

## 20.1 Nudged Elastic Band

![Nudged Elastic Band](figures/simulations/neb.png)

**Simulate → Nudged Elastic Band** (toolbar) optimizes a chain of structures ("images") between
**Reactants** and **Products**, joined by springs so that they spread along the path:

| Field | Meaning |
|---|---|
| **Reactants**, **Products** | the end structures; **Fixed Terminal Images** keeps them as they are (optimize them first) |
| **Number of Structures** | images in the chain, ends included (11 by default) |
| **Spring Force Constant** | the springs between neighbouring images |
| **Maximum Iterations**, **RMS Grad. Tolerance**, **Log Frequency** | the optimization of the chain |
| **Advanced** | the spline redistribution of the images (on by default, with its tolerance and per-iteration check), the optimizer tolerance scaling, the freeze tolerance, and single-image optimizations |

The initial path is interpolated by pDynamo's growing-string method. The result is a trajectory of
the images: import it and look at its energy profile in the PES Analysis
([chapter 23](pes-analysis.md)). **Export Script** writes the job as a Python script.

## 20.2 Conjugate Peak Refinement

![Conjugate Peak Refinement](figures/simulations/cpr.png)

**Simulate → Conjugate Peak Refinement...** (Fischer and Karplus, 1992) needs only reactants and
products and no Hessian: an interpolated path is built first (**Initial path images**, with the
same path builder as NEB), then CPR finds its highest point, refines it towards a saddle point and
adds new points where the path has other maxima, until the highest point is a genuine saddle.

| Field | Meaning |
|---|---|
| **Max. CPR runs** | the limit of CPR cycles |
| **RMS Grad. Tolerance** | of the saddle point |
| **Steps per segment** | how finely each segment of the path is scanned for a maximum |
| **RMSD max. tolerance** | the largest step of a conjugate-direction line search |
| **Beta type** | the conjugate-gradient formula (PRP, FR, HS) |
| **Initial orthogonal runs**, **Break if tau reached**, **Increase tau on futile loop**, **Final unrefinable refinement** | pDynamo's CPR options for difficult paths |

The refined path is always saved (it is the result). The saddle point is the frame marked *saddle*
in the **Type** column of the *Path Summary* table of the job log, not the object added at the end
of the job: import the path, go to that frame, and check it with Normal Modes. The PES Analysis
reads the energy profile of the path from the log.

## 20.3 Search Transition State (Baker)

![Search Transition State (Baker)](figures/simulations/ts_baker.png)

**Simulate → Search Transition State (Baker)...** refines a structure that is already close to a
transition state into a **first-order saddle point** (exactly one negative Hessian eigenvalue),
with Baker's eigenvector-following method (*J. Comput. Chem.* **7**, 385–395, 1986). A numerical
Hessian is computed at the start; at every step the search goes uphill along one mode and downhill
along the others, and the Hessian is updated from the change of the gradient. It refines a TS; it
does not find a path. Good starting points: the maximum of a scan, the highest image of an NEB or
CPR path, or a hand-built guess with the forming and breaking bonds at intermediate lengths.

| Field | Default | Meaning |
|---|---|---|
| **Log frequency** | 1 | one line every N steps: energy, RMS gradient, number of negative eigenvalues |
| **Maximum iterations** | 250 | if reached, the job is *Finished (not converged)* |
| **RMS Grad. Tolerance** | 0.001 | kJ mol⁻¹ Å⁻¹; 0.1 is too loose for a saddle point |
| **Follow mode** | 0 | the Hessian mode climbed, from the lowest (0). Use 1, 2... when the reaction coordinate is a higher mode, for example from a minimum where the lowest modes are methyl rotations (look at Normal Modes first) |
| **Hessian updating** | BOFILL | BOFILL (designed for saddle points) or POWELL (a little slower). BFGS and Murtagh–Sargent are not offered: they do not keep the negative eigenvalue |
| **Recompute Hessian every** | 0 | recompute the exact Hessian every N steps (0 = only at the start). Fewer steps and more robust, but each Hessian costs 6 gradients per free atom |
| **Save Trajectory** | off | the steps of the search |

EasyHybrid runs its own copy of pDynamo's Baker optimizer, which fixes two problems of pDynamo3
(Follow mode > 0 stopped after 3 steps; the "analytic Hessian" steps computed nothing).

**Example** (pDynamo book, Example 11): cyclohexane chair with the OPLS `bookSmallExamples`
parameters (both ship with pDynamo3). With the defaults the search converges in 123 steps to the
half-chair, +95.3 kJ/mol above the chair, with one imaginary frequency of about −311 cm⁻¹ (123
steps with no Hessian recalculation, 86 with every 10, 27 with every step).

**Check the result**: run **Normal Modes** on it: exactly one imaginary frequency, whose animation
moves the atoms of the reaction.

**When it does not converge** (*Finished (not converged)*, with a warning): the structure is not a
transition state. Restart from the last structure with more iterations (the Hessian is recomputed),
start from a better guess, recompute the Hessian every few steps, or try POWELL.

**Notes**: fixed atoms are honoured (keep the free atoms few in QC/MM systems: the Hessian is
6 gradients per free atom); restraints are part of the energy, so remove scan restraints first.

## 20.4 IRC / Reaction Path

![IRC / Reaction Path](figures/simulations/irc.png)

**Simulate → IRC / Reaction Path...** follows the steepest-descent path from a converged first-order
saddle point down to reactants and products. The Hessian is computed once at the start; the path
leaves the saddle along its negative-eigenvalue mode in both directions.

| Field | Meaning |
|---|---|
| **Function step** | the size of the first displacement off the saddle point |
| **Path step** | the step along the gradient afterwards: smaller traces the path more finely |
| **Max. iterations (per branch)** | the steps of each branch |
| **Mass-weighted** | mass-weighted coordinates, the classic (Fukui) definition of the IRC; off: plain Cartesian steepest descent |
| **Log Frequency** | one line every N steps |

Both branches are written into one trajectory, in the order they are produced; the trajectory is
always saved. The tool checks that the starting Hessian has exactly one negative eigenvalue, so a
structure from a non-converged TS search is rejected.

The reaction path has no convergence test of its own: each branch stops after its iterations, and
its last structure is not an optimized minimum. Look at the whole path (import it and use the PES
Analysis), and optimize the end structures to get the minima it connects.

## References

- Baker, J. *J. Comput. Chem.* **1986**, *7*, 385–395.
- Fischer, S.; Karplus, M. *Chem. Phys. Lett.* **1992**, *194*, 252–261.
- NEB: Jónsson, H.; Mills, G.; Jacobsen, K. W. In *Classical and Quantum Dynamics in Condensed Phase
  Simulations*; World Scientific, **1998**, 385–404.
- Fukui, K. *Acc. Chem. Res.* **1981**, *14*, 363–368.
