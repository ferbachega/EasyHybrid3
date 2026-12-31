# 18. Normal modes and IR spectra

**Simulate → Normal Modes** computes the Hessian of the active system by finite differences of the
gradient, its vibrational frequencies and modes, and optionally the infrared intensities. Only the
free atoms vibrate: with fixed atoms (a QC/MM system), the Hessian is that of the free atoms.

![Normal Modes](figures/simulations/normal_modes_job.png)

| Field | Meaning |
|---|---|
| **Coordinates** | the structure: a minimum (optimized to an RMS gradient of 0.001–0.01) or a transition state |
| **Cycles**, **Frames Per Cycle**, **Temperature** | the animation written for each mode: number of oscillations, frames of each, and the temperature that sets the (thermal) amplitude |
| **Compute IR intensities** | dipole derivatives for the IR spectrum, about six extra energy and dipole calculations per free atom |
| **Save Trajectory**, **Working Folder** | the modes are written to `<folder>/<name>/mode<k>.ptGeo`, one trajectory and one `frequency.log` per mode |

**Run** starts the job ([chapter 15](process-manager.md)); the frequencies, with the symmetry
label of each mode, are printed in its log. The cost is 6 gradient calculations per free atom: cheap
with MM and semiempirical methods, expensive with DFT on large QC regions (fix the atoms far from
the region of interest).

The analysis of the result is in [chapter 26](molecular-properties.md):

- **Analysis → Normal Modes**: imports the modes, lists their frequencies, symmetries and IR
  intensities, and animates each mode with an adjustable amplitude;
- **Plot IR Spectrum** (also **Analysis → IR Spectrum**): the IR spectrum, with band shape, width,
  frequency scale factor, axis orientation, transmittance and peak labels;
- **Thermochemistry (RRHO)**: zero-point energy, enthalpy, entropy and free energy.

A minimum has no imaginary frequency (besides the six translations and rotations, near zero); a
transition state has exactly one, along the reaction coordinate ([chapter 20](reaction-paths.md)).
