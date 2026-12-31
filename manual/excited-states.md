# 22. Excited states

**Simulate → Excited States (MNDO-CI / MOM)...** computes vertical excitation energies of a
molecule (or of the selected molecules) at the current structure, with two methods:

![Excited States](figures/simulations/excited_states.png)

**Atoms**: the **Whole active system** or the **Selected molecule(s)** (select by molecule; **Refresh**
reads the selection again), with its **Charge** and **Ground-state multiplicity**.

## 22.1 MNDO-CI

pDynamo's configuration interaction for the semiempirical methods (`QCModelMNDOCI`), on a reference
with fractional HOMO/LUMO occupancy:

| Field | Meaning |
|---|---|
| **Hamiltonian** | AM1, PM3, PM6, RM1 or MNDO |
| **CI** | **Singles (CIS)**, **Doubles**, **Singles + doubles (CISD)** or **Full CI** in the active space |
| **Active orbitals**, **Active electrons** | the active space, centred on the HOMO and LUMO |
| **States** | the number of states computed |

It gives energies only (no intensities). Full CI grows combinatorially with the active space: keep
it small (6 electrons in 6 orbitals is a good start).

## 22.2 MOM (maximum overlap method)

The maximum overlap method (Gilbert, Besley and Gill, 2008) runs one SCF per excited determinant: an
electron moved from HOMO−o to LUMO+v (α spin, unrestricted), kept from collapsing to the ground
state by the maximum overlap criterion. The transition dipole and the oscillator strength come from
pDynamo's `TransitionDipoleMoment`.

| Field | Meaning |
|---|---|
| **Method** | the semiempirical Hamiltonians, HF, B3LYP and PBE (6-31G* or def2-SVP), or GFN2-xTB (gas or ALPB water) |
| **Excitations (o,v)** | the orbital swaps, separated by `;`: `0,0` is HOMO → LUMO, `0,1` is HOMO → LUMO+1, `1,0` is HOMO−1 → LUMO |

Open-shell singlets are spin-mixed determinants: their energy lies between the singlet and the
triplet of the same excitation.

## 22.3 Results

**Run** computes the states (in the background); the table gives, for each state, the excitation
energy (**dE** in eV and kJ/mol), the wavelength (**lambda**, nm), the spin (S, MNDO-CI) or the
oscillator strength (f, MOM), and notes. **Export Table...** saves it as text.

Semiempirical CI energies are qualitative: compare states and trends within one method. For
absorption spectra, MOM with a DFT functional gives intensities for the chosen excitations.

## References

- Gilbert, A. T. B.; Besley, N. A.; Gill, P. M. W. *J. Phys. Chem. A* **2008**, *112*, 13164–13171.
