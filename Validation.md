# Jet impact surrogate | Validation and use

Open **JetLab.html** locally in a WebGL-capable browser. Select a geometry and enter a flow in US gpm. A saved-flow button loads that checkpoint. Use the full-tank view to see distant droplets and returning water. Export the water surface as a triangular OBJ in mm or export gauge pressure at every face centroid and axial force as CSV. All ten cases in cases.csv support interpolation.

## What the outputs mean

The three targets are separate categories. All have the same approximately 1,250.27 mm² projected area. The 45° target is an inclined plane, the 90° target a flat plate, and the 135° target a cone. Their shapes are idealized. Coordinates come directly from the saved Fluent meshes.

For a requested flow Q between adjacent samples L and H, set u = (Q − L)/(H − L). For force and each gauge pressure, predict Q² times [(1 − u) Y(L)/L² + u Y(H)/H²]. This interpolates coefficients proportional to momentum-normalized load at a fixed nozzle area and density. Flow in SI units equals US gpm × 0.003785411784/60. The constant conversion cancels from ratios. Force uses the monitored vertical component on zone 3. Pressure uses the stored face values in Pa. The pressure integral alone excludes shear. Pressure and force are interpolated separately because they represent different time statistics.

Water volume fraction is the bounded linear blend of corresponding cell fields. Mesh signatures match within each fitted geometry. For every node, take the mean over incident wedge cells, split each wedge into three tetrahedra with shared diagonals, and intersect the linear field at 0.5. The HTML evaluates the same interpolation on precomputed nodal values, as averaging and linear blending commute. It retains all tetrahedra capable of crossing 0.5 over the flow range. Only the default view clips the model around the target. The OBJ contains the full surface. This is a reconstructed interface from transient data. Thin films below the cell scale or below the threshold can disappear, and disconnected fragments can be interpolation artifacts. No mass conservation constraint or time evolution is imposed.

## Leave-one-flow-out tests

Each interior flow was withheld in turn. The other flows of the same geometry provided the two bracketing values. The errors below compare to saved simulations, without independent experimental validation.

| Target | US gpm | CFD N | Predicted N | Absolute force error | Pressure RMSE (Pa) | Wet-cell overlap | Surface area error |
|---|---:|---:|---:|---:|---:|---:|---:|
| 45° | 6 | 0.8243 | 0.8053 | 2.31% | 85.6 | 96.4% | 0.57% |
| 90° | 4 | 0.7404 | 0.7309 | 1.29% | 19.6 | 91.3% | 10.51% |
| 90° | 6.41952 | 2.0502 | 2.0157 | 1.68% | 155.3 | 93.8% | 19.47% |
| 135° | 6 | 2.8278 | 2.7742 | 1.89% | 129.4 | 93.3% | 24.55% |

Mean absolute percentage force error was 1.79% across four tests. Every held-out force was underpredicted. Pressure RMSE weights each face by its actual area. The relative pressure L2 errors span 1.26% to 4.26%. Wet-cell overlap counts the intersection divided by the union of cells with water fraction at least 0.5. Surface error is the absolute relative difference in total triangle area over the domain. Neither measure establishes local sheet position or thickness. The large cone surface error limits the use of this output to qualitative inspection. Full-model predictions at input points reproduce those points by construction.

## Qualification and limitations

- Each record in cases.csv includes source paths, a mesh digest, exact flow, force window, field time, stored pressure range and instantaneous pressure-plus-shear force. The source paths are relative to the original project workspace. The portable NPZ files contain mesh and field data sufficient to reproduce predictions without Fluent.
- Original 4 gpm means use 100 ms. The 6 and 8 gpm sweep uses 50 ms windows, a 2% drift and adjacent-window threshold and 0.002 residual screening. The 135° 8 gpm result was accepted at 327 steps after the user requested an early save. Its field is from the next partial step.
- All 90° cases are provisional. Effective flows were checked from inlet speed and 75.92965 mm² inlet area. The force means use 20 samples at 1 ms ending at the matching field time. Each end reading matched the reconstructed surface load within 0.0001 N. The legacy 6.41952 gpm checkpoint is at 0.301 s. Its monitor subsequently diverged at 0.387 s. Later data were excluded, and the saved field remains a provisional teaching example. The other legacy monitor spans more than one inlet condition. Only matching short windows were used. No legacy convergence certification is implied.
- Numerical screening alone cannot establish the physical accuracy of a simulation. Mesh and time-step independence, backflow effects and full momentum closure remain unverified.

## Classroom and manuscript use

Ask students to predict how much the axial force will change when the flow doubles for each target. Compare the predictions with measurements and the force curves. Use the pressure maps and rotating water surfaces to discuss departures from ideal momentum theory. An additional target was excluded after reviewing discrepancies with theory. Disclose that post hoc choice and avoid drawing conclusions for excluded geometries. Report the held-out errors in Methods or Results and label any interpolated figure explicitly. Force_curves shows the fitted intervals and Pressure_5gpm shows a common-scale prediction at an unsampled flow.

## Reproduction

With Python 3.12 or later, install NumPy, Matplotlib and Plotly. Run model.py to reproduce validation.json, figures.py to create the PDF and PNG figures, and build.py to regenerate JetLab.html from viewer.html. Optional Node 20+ test.cjs exercises the browser calculation with plotting stubbed. The HTML itself needs no installations. Raw extraction via extract.py and audit_fields.py additionally needs h5py and the original Fluent case, data, monitor and status files in the project layout. Run extract.py only in that layout. The archive includes derived inputs and provenance rather than the complete Fluent jobs.
