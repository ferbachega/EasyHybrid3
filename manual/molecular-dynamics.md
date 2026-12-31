# 17. Molecular dynamics

![Molecular Dynamics](figures/simulations/molecular_dynamics.png)

**Simulate → Molecular Dynamics** runs a dynamics of the active system with its energy model (MM,
QC or QC/MM), fixed atoms and restraints:

| Field | Meaning |
|---|---|
| **Initial Coordinates** | the starting structure |
| **Integrator** | **Velocity Verlet Dynamics** (constant energy, or with velocity scaling), **Leap Frog Dynamics** (with a temperature coupling) or **Langevin Dynamics** (a stochastic thermostat at constant temperature, the usual choice for equilibration and production) |
| **Number of Steps** | the length of the run, in steps |
| **Time Step (ps)** | 0.001 ps (1 fs) is safe with hydrogens; QC/MM runs use 0.0005–0.001 ps |
| **Temperature** | **Start (K)** is the temperature of the run. With Velocity Verlet the velocities can follow a **linear** or **exponential** ramp from **Start** to **Stop (K)** (heating and cooling); **constant** keeps the start value. Leap Frog and Langevin run at the start temperature |
| **Temp. Scale Frequency** | how often the velocities are scaled (Verlet) |
| **Log Frequency** | one line of the log every N steps: energies and temperature |
| **Random Seed** | the seed of the initial velocities (and of the Langevin noise): the same seed repeats the run |
| **Save Trajectory**, **Format**, **Trajectory Frequency**, **Working Folder** | the frames, every N steps |

**Run** starts the job ([chapter 15](process-manager.md)). The final structure is added as a new
object; **Import...** in the *Finished!* message (or **File → Import Data**) brings the trajectory,
ready for the trajectory tools ([chapter 25](trajectory-analysis.md)) and the mini player under
the Objects tree.

## 17.1 A typical protocol

For a solvated system ([chapter 13](solvation-and-cells.md)):

1. **Minimize** ([chapter 16](energy-and-optimization.md)), first with the solute restrained or
   fixed, then everything.
2. **Heat**: Velocity Verlet with a **linear** ramp from 10–50 K to 300 K (velocities scaled every
   **Temp. Scale Frequency** steps), the solute restrained, a few tens of picoseconds; or short
   Langevin runs at increasing temperatures.
3. **Equilibrate**: Langevin at 300 K without restraints. pDynamo's dynamics in EasyHybrid run at
   constant volume: equilibrate the density at constant pressure in another program (DYFF and OPLS
   systems can be exported to NAMD, [section 5.5](systems-and-files.md#55-exporting)), or check the
   density with **Analysis → Box Density Analysis**.
4. **Production**: Langevin or Verlet, saving frames every 0.5–10 ps depending on the analysis.

For QC/MM, start from an MM-equilibrated system and keep the runs short (picoseconds): each step
costs a QC gradient.

## 17.2 Notes

- **Periodic systems** need a cut-off non-bonded model with the cell ([chapter 9](force-fields.md));
  the frames can be reimaged afterwards ([section 25.2](trajectory-analysis.md#252-reimaging-wrapping)).
- **Long runs of large systems** are faster in NAMD (exported DYFF and OPLS systems, or AMBER and
  CHARMM topologies); the trajectory can be imported back (DCD).
- The temperature of a Verlet run without scaling drifts with the energy: check the log.
- Umbrella sampling ([chapter 21](umbrella-sampling.md)) is a set of dynamics with restraints,
  set up in its own window.
