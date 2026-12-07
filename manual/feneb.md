# FENEB

FENEB (free-energy nudged elastic band) computes the free-energy profile along a reaction
path. It uses a nudged elastic band (NEB): a chain of images between the reactant and the
product, relaxed on the free-energy surface. FENEB is run from **Simulate > FENEB...** and its
results are read in **Analysis > FENEB Analysis**.

!!! note
    The FENEB settings follow the protocols of Semelak et al. (2023), which are offered in the
    window as options. Choose the protocol that matches your study and cite it.

## Start a FENEB run

Open **Simulate > FENEB...**. The window has these parts:

1. **Input Setup:** how the initial band is built. Choose the **Input Type**:

    | Input type | Use it when |
    |---|---|
    | Reactant / Product | You have two structures, the reactant and the product. |
    | From Coordinates | You have one structure and define a range for each reaction coordinate. |
    | From Trajectory | You have a previous run, scan or NEB, saved as a `.ptGeo` folder. Each frame becomes an image. |
    | From Multi-frame Object | You have a multi-frame object in EasyHybrid. It is converted to a trajectory first. |

2. **Reaction Coordinates:** the reaction coordinates of the path, one or two (a 2D band is
   also possible). Each one is a distance or a dihedral, or a set of collective variables.
   **Use current selection** fills in the atom indices from the selected atoms.
   - **Reaction coordinate space** defines how the coordinates are measured:
     collective variables, or the Cartesian coordinates of the selected atoms.
   - **Force constant k** (kJ mol⁻¹ Å⁻²) sets the restraint on each coordinate.
3. **Band Optimization:**
   - **Number of Images** of the band.
   - **Band scheme:** images re-spaced evenly after each step (uncoupled), or spring forces
     between neighbours (coupled NEB).
   - **Spring force constant**.
   - **Tangent:** how the path direction is estimated at each image.
   - **Projection:** the whole reaction coordinate space, or each atom separately.
   - **Remove rigid-body drift:** superimposes every image on the first one.
   - **Max. iterations** and **Force tolerance**.
4. **Integrator:** how the images move.
   - **Optimizer:** *Standard: FIRE with automatic step (recommended)*, or the steepest-descent
     protocol of Semelak et al.
   - **Step rule:** the step-size rule from the paper or from the authors' code.
5. **Sampling:** the Langevin dynamics run for each image in every outer iteration.
   - **Temperature (K)**, **Time step (ps)**, **Collision frequency**.
   - **Equilibration steps** and **Production steps**.
   - **Number of Processes**, to run images in parallel.
6. **Output:**
   - **Job name** and **Working folder**. The job folder is created inside the working folder.
   - **ptGeo frequency** and **ptRes frequency**: how often the geometries and the
     results are written.
   - **Write companion .ptGeo geometry trajectory**, and *Keep a numbered trajectory copy every
     iteration*.

Click **Run** to start. **Export Script** writes the run as a script, to run it outside the
program.

!!! tip "Setting the working folder"
    Each system has a working folder. You can change it in **System > Change Working Folder...**
    or in the FENEB window itself. The FENEB job is stored in that folder.

## Resume a run

A stopped run can continue where it stopped. In the setup window, use the **Previous run
folder** field and choose the job folder that holds `feneb.restart`. The band is read from the
last saved state, and the iterations continue from there.

## Follow the results

Open **Analysis > FENEB Analysis** and choose the job folder. The window shows:

- **The barrier along the run:** the energy barrier as a function of the iteration. Use
  **Suggest start** to find the first iteration after which the barrier stops changing beyond
  its statistical error.
- **The profile:** the free-energy profile along the path, with the energy unit selectable
  in the window.
- **The images:** every image of the band. Click an image to select it, then use
  **Show in the Images tab** or **Create an EasyHybrid object from the selected images** to
  view its geometry.
- **Average profiles:** the profile averaged over the last iterations (**Last 20** by default).

To follow a run that is still running, use **Follow a running job**.

To compare runs, use **Add run to compare...**. Runs with other seeds or protocols give the
run-to-run standard deviation, which is the error of the barrier.

**Export profile (CSV)...**, **Export report...**, **Export images...** and
**Save plot as image...** write the results to files.

## Check your results

- The barrier is reliable only when it has stopped changing with the iteration. Check the
  barrier plot before using the value.
- Compare at least two runs with different seeds or starting bands when you report a
  barrier.
- The examples in solvent are not yet fully validated. Check the convergence of your own
  system before you trust the values.
