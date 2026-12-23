# GridLab | AC power flow

GridLab is an interactive AC power-flow simulator written in C17 with raylib. Edit a balanced network, inspect bus voltages and branch flows, and compare Gauss-Seidel with Newton-Raphson from the same starting point. The examples are for education only.

![Three-bus simulation](preview.png)

## Run and rebuild

This repository contains source code. On Windows, install MSYS2 with the MINGW64 GCC, raylib and GLFW packages. Run **build.cmd** in the repository root, then launch **GridLab.exe**. The script copies **glfw3.dll** beside the executable. The app uses the installed Windows Segoe UI fonts and a raylib-compatible graphics driver. No network connection is needed.

For a fresh build, close the app and run **build.cmd** from a command prompt in this folder. This runs the numerical tests before compiling the GUI. The build targets the local MSYS2 MINGW64 GCC 14.2 and raylib 5.5 installation in C:/msys64/mingw64. The MSYS2 raylib archive requires the GLFW import library. License files for both libraries are included.

Open **GridLab.cbp** in Code::Blocks with the GNU GCC compiler toolchain set to C:/msys64/mingw64. Build the Release target. The GUI uses main.c and grid.c. Keep tests.c out of that target because it has its own main function.

## Reproduce a slow-convergence case

Copy **examples/feeder12.txt** to **network.txt** in the working folder, preserving any previous case first. Click **Load**. Eleven PQ buses each draw 1 MW and 0.4 MVAr along a radial chain. Every line has impedance 0.02 + j0.08 pu.

| Method | Updates | Maximum mismatch (pu) | Outcome |
|---|---:|---:|---|
| Newton-Raphson | 3 | 2.41e-11 | Converged |
| Gauss-Seidel | 200 | 2.36e-4 | Iteration limit |
| Gauss-Seidel with LIMIT raised to 2000 | 708 | 9.89e-9 | Converged |

The last row comes from a separate test build. To reproduce it, set LIMIT in grid.h to 2000 and rebuild. Both converged solutions give about 0.963794 pu at bus 12. This example illustrates why reaching an iteration cap cannot establish that no solution exists.

## A two-minute demonstration

1. **Start with 2 bus.** Select bus 2. The specified demand of 50 MW and 20 MVAr gives about 0.972582 pu at -2.1213 degrees. Explain why the slack supplies 50.613 MW. Click the line to show that its two terminal powers add to the active loss.
2. **Choose 3 bus.** Point out the 80 MW total demand, 81.045 MW slack injection and 1.045 MW line losses. Switch solvers. Both start flat and solve the same equations. On this case Newton takes 3 steps and Gauss-Seidel takes 35. Each Newton step does more work. Step count alone does not measure runtime.
3. **Change the network.** Select bus 2 and click minus twice on P to increase demand by 10 MW. Predict how voltage and losses change before reading them. Reset with 3 bus, then click the bottom line and remove it. Both loads are still connected. Add it back with + Line and choose buses 2 and 3. New lines default to 0.02 + j0.08 pu, so use the preset to restore the exact original impedance.
4. **Choose PV case.** Bus 3 injects 30 MW at 1.02 pu. Change its voltage target and observe how the required reactive injection changes. Explain why a real generator could hit a reactive limit.
5. **Show a failure.** Click + Bus and place a bus in empty space. The app suppresses results until you click an existing bus to connect it. Export the solved case for comparison.

## Controls and units

- Every electrical edit starts both solvers again. Click a solver to choose which values appear on the diagram and in the export. The chart shows both successful traces on a log scale clipped to 1e-9 through 10 pu.
- Select or drag bus circles. Dragging changes only layout. Click a line or use the inspector arrows to cycle within the selected equipment type. Parallel lines share the same drawing, so cycle through them. Esc cancels connection mode. A newly placed bus stays on the canvas until removed.
- Bus labels show magnitude in pu and angle in degrees. Orange marks a demonstration range outside 0.95 to 1.05 pu. Bus 1 is always slack. Negative net injections mean demand. PQ specifies P and Q. PV specifies P and voltage magnitude. Switching type retains the previous input values for reuse.
- Each line label gives the absolute active power at its first endpoint. Arrows use the sign there. Select a line for signed flows at both ends. Positive terminal flow enters the line. A line can absorb active power from both ends, so use the terminal table for that case.
- **Save** replaces network.txt in the working folder. **Load** replaces the current case. **Export CSV** replaces results.csv with solver, bus and branch tables. Presets and deletion discard unsaved changes. Rename files to keep multiple experiments.
- For exact inputs, save once and edit the text file. First row gives bus and line counts. Each bus row gives type (0 slack, 1 PQ, 2 PV), net MW, net MVAr, voltage setpoint and canvas x and y. Each line row gives one-based endpoints, R and X in pu. Use a decimal point. The system base is 100 MVA.

## Trace the code in this order

| File and function | Question to answer |
|---|---|
| grid.h and example | Which variables are given, and which must the solver find? |
| grid.c / assemble | Why does a line touch four entries of Ybus? |
| injection and solve | What is the difference between specified and calculated power? |
| sweep | Where does a newly computed voltage become available to the next bus? |
| newton and eliminate | How are power errors converted to angle and voltage corrections? |
| solve, final loop | Why does the sum of terminal powers equal the line absorption? |
| main.c / refresh, network, inspector | Which changes require another solve? |
| tests.c | Which mistakes would two solvers sharing the same Ybus both miss? |

### Network equations

We use one positive-sequence equivalent and a common per-unit base. Given a series impedance z, each terminal injects (Vi - Vj)/z into the line when viewed from i. Add 1/z to both diagonals and subtract it from both cross terms. Accumulation handles parallel lines. Zero row sums follow because we omit shunts. A connectivity check starts at the slack before iteration.

Compute S = V times conjugate(YV) element by element. Convert specified MW and MVAr to pu by dividing by 100. At each non-slack bus check active mismatch. At PQ buses also check reactive mismatch. Both methods stop when the largest absolute component is at most 1e-8 pu, or fail after 200 updates.

### Two ways to solve

Gauss-Seidel substitutes the old voltage into conjugate(S/V), subtracts the off-diagonal current terms and divides by the diagonal admittance. It updates buses in place. At a PV bus it estimates reactive injection from the network and restores the prescribed magnitude after updating the angle.

Newton solves J dx = specified minus calculated power. The variables are non-slack angles in radians followed by PQ magnitudes. For n buses and m PQ buses the dimension is n - 1 + m. The code uses partial pivoting and back substitution.

To read the compact Jacobian, write T_ij = Vi conjugate(Yij Vj), and let D equal Si when i = j and zero otherwise. Differentiating the first voltage factor gives the D term. Differentiating the conjugated voltage reverses the sign for angle derivatives. Thus dSi/dtheta_j = j(D - T_ij) and dSi/d|Vj| = (D + T_ij)/|Vj|, where j outside the parentheses is the imaginary unit. Split each derivative into real and imaginary parts for the P and Q rows.

### Verification and boundaries

The two-bus high-voltage root is 0.5 + sqrt(0.222704) - j0.036 pu. The tests also cover zero load, parallel lines, PV setpoints, disconnected networks, invalid reactance and an iteration failure. They compare bus voltages between solvers and check total injection against the independent sum of z times squared current magnitude. Solver agreement alone can miss a shared modelling bug. These tests do not establish agreement with MATPOWER or a field system.

The prototype uses dense arrays for 12 buses and 36 branches, one fixed slack, nonnegative resistance and positive reactance. It omits transformer taps, charging, shunts, thermal limits, generator capability limits and unbalanced phases. Nonconvergence does not prove voltage collapse. A converged operating point does not establish dynamic stability.

## What to improve first

1. Compare the same three-bus data against an independent solver. Align bases, signs and branch models. Record the maximum voltage, angle and loss errors.
2. Add generator Q limits. Clamp an exceeded limit and re-solve the affected PV bus as PQ. Write cases for both bounds.
3. Model line charging and tap ratios in both Ybus and terminal currents. Revisit the row-sum test before adding standard IEEE cases.
4. Add collision-aware labels, separate parallel lines, undo and named case files. Profile larger systems before replacing dense elimination with sparse factorization.

##

## Development

This student project used AI assistance for code generation, documentation and testing. The solver is implemented directly in C. The included license notices apply to raylib and GLFW.
#   T e e r a m e t  
 