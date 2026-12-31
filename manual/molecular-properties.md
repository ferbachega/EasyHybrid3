# 26. Normal modes, IR spectra and molecular properties

These tools describe one structure: its vibrations (normal modes, IR spectrum, thermochemistry)
and its symmetry, stereochemistry and collision cross section. The examples use acetone, optimized
with AM1.

| Tool | Where |
|---|---|
| **Normal Modes** (calculation) | **Simulate → Normal Modes**, or the toolbar |
| **Normal Modes** (analysis) | **Analysis → Normal Modes** |
| **IR spectrum** | **Plot IR Spectrum** in the Normal Modes analysis (**Analysis → IR Spectrum** opens it) |
| **Thermochemistry (RRHO)** | **Thermochemistry (RRHO)...** in the Normal Modes analysis |
| **Molecular Properties** | **Analysis → Molecular Properties...**: point group, R/S and E/Z labels, collision cross section |

## 26.1 Calculating the normal modes

![Simulate → Normal Modes](figures/properties/nm_job.png)

Normal modes are meaningful only at a stationary point: optimize the structure first, with the
same model ([chapter 16](energy-and-optimization.md)), to a small RMS gradient (10⁻³ kJ mol⁻¹ Å⁻¹ or less). A
remaining gradient shows up as small imaginary frequencies.

1. **Coordinates**: the object with the optimized structure.
2. **Cycles**, **Frames Per Cycle** and **Temperature** set the animation written for each mode: the
   number of oscillations, the frames of each one, and the temperature that sets the (thermal)
   amplitude. The analysis window rescales the amplitude anyway (section 26.2).
3. **Compute IR intensities**: computes the dipole derivatives for the IR spectrum. It costs about
   six extra energy and dipole calculations per free atom. With xTB it uses the xTB dipole; for
   MM systems the atoms need charges.
4. **Save Trajectory**, a name and the **Working Folder**: the modes are written to
   `<folder>/<name>/mode<k>.ptGeo` (one trajectory and one `frequency.log` per mode). Without it,
   the frequencies only go to the log.
5. **Run**. The job runs in the background (Process Manager); the frequencies, with the symmetry
   label of each mode, are printed in its log. Then import the modes in **Analysis → Normal
   Modes**.

Only the free atoms vibrate: with fixed atoms (a QC/MM system), the calculation uses the Hessian of
the free atoms (a partial Hessian).

## 26.2 Viewing the modes

![Analysis → Normal Modes](figures/properties/nm_analysis.png)

1. Choose the **System**; **Coordinates** is *New Visual Object* (a new object receives the frames
   of the modes) or an object that already holds imported modes (the list is filled from it).
2. **Open** (Import Data) and choose the folder of the job; the `mode*.ptGeo` folders inside are
   read in order. You can also choose some of the mode folders.
3. The list gives each mode with its **Frequency** (cm⁻¹; negative values are imaginary), its
   **Symmetry** (the irreducible representation, from the point group) and its **IR Intensity**
   (km/mol, *?* when not computed).
4. Pick a mode (the radio button) and press **Play**; **FPS** sets the speed and **Stop** stops
   the animation. Another mode can be picked while it plays.
5. **Amplitude (A)** is the largest atomic displacement of the animation (0.5 Å by default). The
   thermal amplitudes of the job are too small to see for most modes (0.02–0.1 Å at 600 K) and
   huge for very soft modes, so each mode is rescaled to this value. A large amplitude on a
   torsion stretches the bonds, because the motion along a mode is a straight line.

The first six modes (five for a linear molecule) are the translations and rotations, near zero;
their small "intensities" are numerical noise and are left out of the spectrum. An imaginary
frequency other than these means that the structure is not a minimum: a transition state has
exactly one, along the reaction coordinate.

## 26.3 IR spectrum

**Plot IR Spectrum** opens the spectrum of the modes that have an intensity: each mode is a band
as high as its intensity, and the discrete modes are grey lines under the curve. The options are on
the left:

| Group | Option | Effect |
|---|---|---|
| Bands | **Scale factor** | multiplies every frequency (harmonic frequencies are too high: about 0.96 for B3LYP, 0.90 for HF) |
| | **Shape**, **Width (cm-1)** | Lorentzian or Gaussian bands and their full width at half maximum |
| Wavenumber axis | **From**, **To** | the range shown |
| | **Wavenumber decreasing** | high to low wavenumber, as in experimental spectra (on by default) |
| | **Fit to Modes** | range from the lowest to the highest mode |
| Intensity axis | **Show** | intensity (km/mol), absorbance normalized to the strongest band, or transmittance (%, peaks down; T = 10^-A with the strongest band at 10%) |
| | **Max (0 = auto)** | top of the intensity axis |
| Display | **Modes (grey lines)** | shows or hides the discrete modes |
| | **Label the strongest peaks**, **Peaks** | writes the wavenumber of the N strongest peaks |
| | **Color** | color of the spectrum |

Moving the mouse over a mode shows its number, frequency and intensity; a **click** on it selects
the mode in the Normal Modes window (Play then animates it), and picking a mode there marks it in the
spectrum. **Export Image...** saves the plot (PNG or SVG) and **Save Data...** the curve and the
modes as text.

![IR spectrum of acetone (AM1)](figures/properties/ir.png)

The frequencies are harmonic. Semiempirical and DFT frequencies are usually too high (here the C=O
stretch of acetone at 2062 cm⁻¹ with AM1, against 1731 cm⁻¹ in the gas-phase experiment); compare
spectra computed with the same method, or apply the scale factor of the method.

## 26.4 Thermochemistry

![Thermochemistry (RRHO)](figures/properties/thermo.png)

**Thermochemistry (RRHO)...** computes, from the imported frequencies, the ideal-gas, rigid-rotor,
harmonic-oscillator thermochemistry (as in Ochterski, *Thermochemistry in Gaussian*, 2000):

| Field | Meaning |
|---|---|
| **Temperature (K)**, **Pressure (atm)** | the conditions |
| **Symmetry number** | the rotational symmetry number σ; EasyHybrid suggests it from the point group of the system (C2 → 2, C2v → 2, C3v → 3, D6h → 12...). Check it: the entropy changes by R ln σ |
| **Spin multiplicity** | the electronic degeneracy, R ln(2S+1) in the entropy |
| **Quasi-RRHO for low modes** | Grimme's treatment (2012): below about 100 cm⁻¹ the vibrational entropy is replaced by a free-rotor entropy, which avoids the huge entropies of very soft modes |

**Calculate** gives the energy, entropy and heat capacity of each contribution (translational,
rotational, vibrational, electronic), the zero-point energy, the thermal energy, enthalpy and free
energy, and the heat capacity. These are thermal corrections: add the electronic energy of the
structure for absolute values. For a reaction or barrier, compute the corrections of each
stationary point with the same method and subtract.

Imaginary frequencies are left out and listed in a warning. With fixed atoms (partial Hessian)
only the vibrational part is computed: a fragment of a larger system has no translation or
rotation of its own.

## 26.5 Molecular Properties

**Analysis → Molecular Properties...** works on the structure shown in the 3D view (the current
frame). **Atoms** chooses the whole **Active system** or the **Selected molecule(s)** (a copy of the
selected atoms; select whole molecules).

### Symmetry

![Symmetry of acetone](figures/properties/symmetry.png)

**Find Point Group** gives the point group, its rotational symmetry number, the symmetry operations
and the sets of symmetry-equivalent atoms (pDynamo's point-group finder). The **Distance
tolerance** and **Angle tolerance** decide how far a structure may be from perfect symmetry: raise
them for structures from a dynamics or a loose optimization. Here the optimized acetone is C2:
its methyl groups turned slightly away from the C2v arrangement.

### Stereochemistry (CIP)

![R/S and E/Z labels of valacyclovir](figures/properties/cip.png)

**Find R/S and E/Z** assigns the Cahn–Ingold–Prelog labels: R or S to the tetrahedral centers and E
or Z to the double bonds between two carbons with three neighbours each (ring double bonds
included). Centers with two identical substituents get no label and are counted apart. **Show as
Labels** writes the labels on the atoms in the 3D view. The system needs all its hydrogens and its
bonds with their orders (read from the file, or set in the Builder).

### Ion mobility (CCS)

![Collision cross section of valacyclovir](figures/properties/ccs.png)

The collision cross section in helium, as measured by ion mobility mass spectrometry, by two
models: the projection approximation (PA) and exact hard spheres (EHS), with the corresponding
mobilities (Shvartsburg & Jarrold, 1996). **MC trajectories** is the number of Monte Carlo
trajectories; run again with another **Random seed** to see the statistical error. The mobility is
for charge +1: multiply it by |z| for other charges. pDynamo has hard-sphere radii only for H, C, N,
O, Na, Si, P and Fe.
