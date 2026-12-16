# Moving-camera DIC | Code by PDF page

[Presentation](Moving_Camera_DIC_Final.pdf) · [File and function index](README.md)

## Page 1. Foam board strain and deflection with a moving camera

The cover shows the test rig. The AprilTags stay on the rig while the speckles move with the foam. The [photograph list](data/manifest.csv) identifies the image series. The cover has no numerical calculation.

## Page 2. Does moving the phone change the measured strain?

The 250 × 250 × 19.6 mm board rests on rollers 240 mm apart. Changing the camera position with the board unloaded reveals how much strain the imaging process can introduce.

- [`estimate_geometry.py L22`](Python/geometry/estimate_geometry.py#L22) `describe_groups()` checks the [28 unloaded photographs](data/photo_zero/) in seven groups of four. G1 is the front reference.
- [`dic.py L290`](Python/analysis/dic.py#L290) `pairs()` pairs the [bottle photographs](data/photo_water/) with W1, the unloaded front. W2, W3 and W4 show the loaded board from the front, left and right.
- [`solid.py L144`](Python/analysis/solid.py#L144) `solve()` places the model supports 240 mm apart. The board dimensions and support spacing come from the rig.

## Page 3. Camera calibration at the experimental resolution

The checkerboard gives known distances in millimetres. Calibration finds the lens parameters that project those points onto the measured corners.

1. [`detect_corners.py L66`](Python/geometry/detect_corners.py#L66) `observations()` refines 9 × 6 corners in each of 24 photographs at full resolution. The checkerboard pitch is 30 mm.
2. [`calibrate.py L52`](Python/geometry/calibrate.py#L52) `fit()` fits the camera and board poses. The selected model uses three radial terms. It assumes zero skew and zero tangential distortion.
3. [`calibrate.py L65`](Python/geometry/calibrate.py#L65) `validate()` leaves out one of five photo groups at a time. In each test photo it estimates pose from 27 alternating corners, predicts the other 27 and swaps the sets.

The [1,296 fitted corners](Python/analysis/inputs/corners.csv) give a root mean square (RMS) error of 3.272 px. Predicting excluded corners gives [3.808 px RMS](Python/analysis/inputs/calibration.json).

## Page 4. Four upright AprilTags locate the phone for DIC

A tag on the moving specimen would mix specimen motion with camera motion. The four upright tags remain fixed to the rig.

- [`rectify.py L80`](Python/geometry/rectify.py#L80) `detect()` detects IDs 0, 2, 4 and 6. [`rectify.py L45`](Python/geometry/rectify.py#L45) `edge_corners()` refines their 16 corners by intersecting the fitted tag edges.
- [`rectify.py L104`](Python/geometry/rectify.py#L104) `fit_bundle()` fixes tag 2 at the origin and estimates the other tag positions together with the camera poses. The measured black edge is 28.7 mm.
- [`export_measured_scale.py L11`](Python/geometry/cad/export_measured_scale.py#L11) `export()` rescales the archived CAD solution. Only the [CAD illustration](Python/geometry/reference/camera_poses_cad_28p70mm.csv) also uses baseplate tags 3 and 7 when visible. Loose tags 1 and 5 were excluded.

## Page 5. Can three tags predict where the fourth will appear?

Both errors are distances in the photograph. The second test predicts a tag excluded from the pose estimate.

1. [`rectify.py L104`](Python/geometry/rectify.py#L104) `fit_bundle()` fits all 16 corners. Reprojecting those same corners gives [1.58 px RMS](Python/analysis/inputs/Z_camera_poses.csv).
2. [`estimate_geometry.py L110`](Python/geometry/estimate_geometry.py#L110) `tag_holdout()` omits the test group when fitting the tag map. For each test photograph it estimates the pose from 12 corners and predicts the missing four.
3. [`verify.py L57`](Python/geometry/verify.py#L57) `main()` pools [28 photographs × 4 omitted tags](Python/geometry/reference/Z_heldout_tag_rms.csv). The prediction error is 3.30 px RMS.

## Page 6. MATLAB corrects each view using its camera pose

Both strips use the [same right-view exposure](data/photo_zero/IMG_20261209_182531.jpg). Only the camera pose used for sampling changes.

1. [`run_rectification.m L11`](MATLAB/run_rectification.m#L11) calls the unloaded rectifier twice. [`run_zero_rectification.m L35`](MATLAB/run_zero_rectification.m#L35) selects pose 1 for the upper strip and the current pose for the lower strip. Line 39 reads photograph `k` in both runs.
2. [`verify.py L59`](Python/geometry/verify.py#L59) `main()` computes the 116.7 mm separation between the mean G1 and G3 camera centres.
3. [`compare.py L18`](Python/matlab_check/compare.py#L18) `track()` passes both sets of corrected images to the same Python tracker. [`compare.py L49`](Python/matlab_check/compare.py#L49) `unloaded()` counts accepted patches in G2–G7. G1 is a repeat at the reference position.

The [counts](MATLAB/results/zero_control.csv) are 26 of 1,530 with the first pose and 1,530 of 1,530 with updated poses. Successful matching alone cannot establish strain accuracy.

## Page 7. The speckles stay nearly aligned across seven views

Each corrected pixel has a fixed position on the foam grid. The camera pose determines where to read its brightness in each photograph.

1. **Find the face.** [`estimate_geometry.py L27`](Python/geometry/estimate_geometry.py#L27) `triangulate_pair()` matches speckles between the front and side views and triangulates them. [`estimate_geometry.py L50`](Python/geometry/estimate_geometry.py#L50) `estimate_plane()` fits `Z = aX + bY + c` to [859 matches](Python/analysis/inputs/Z_plane.json). G5–G7 provide a separate depth check.
2. **Choose the output positions.** [`run_zero_rectification.m L24`](MATLAB/run_zero_rectification.m#L24) uses `meshgrid` to set 601 rows and 2,361 columns at 0.11958 mm spacing. The plane supplies one depth for each X–Y pair.
3. **Find the source pixels.** [`project_water_points.m L3`](MATLAB/project_water_points.m#L3) rotates and translates each point, divides by depth, applies lens distortion and returns the original column `u` and row `v`.
4. **Fill the grid.** [`run_zero_rectification.m L41`](MATLAB/run_zero_rectification.m#L41) uses `reshape` to restore the row and column order. MATLAB’s `interp2` estimates brightness from the four neighbouring pixels. Each value goes back into its original grid cell.

For example, in the G3 photograph on page 6, output row 201, column 321 samples column 1480.112 and row 2943.902. Interpolation gives 124.54, stored as grayscale value 125. The PDF compares [G7](data/photo_zero/IMG_20261209_183000.jpg) on the left with [G3](data/photo_zero/IMG_20261209_182531.jpg) on the right. Features away from the foam plane can still shift.

## Page 8. DIC tracks 255 patches along three rows

DIC measures how far a patch moves. Axial strain measures how the horizontal displacement changes between neighbouring patches.

1. [`dic.py L83`](Python/analysis/dic.py#L83) `grid_points()` places 85 columns of three patches inside the [speckled outline](Python/analysis/inputs/W_roi.csv).
2. [`dic.py L102`](Python/analysis/dic.py#L102) `peak()` searches ±76 pixels for each 53 × 53 patch and refines the correlation peak. [`dic.py L136`](Python/analysis/dic.py#L136) `correlate()` checks that tracking backwards returns within 0.75 pixels.
3. [`dic.py L206`](Python/analysis/dic.py#L206) `measure()` converts shifts to millimetres. [`dic.py L162`](Python/analysis/dic.py#L162) `axial_strain()` fits horizontal displacement against position along the same row. The slope times 100 gives percent strain.

All [255 positions](Python/analysis/fields/W_original.csv) yield displacement. Only 243 have enough neighbours on both sides for strain. A uniform translation gives zero slope.

## Page 9. Midspan travel includes motion at both ends

The board ends also move. To isolate bending, measure the middle relative to a line that moves with both ends.

- [`dic.py L178`](Python/analysis/dic.py#L178) `bend_metrics()` takes the median vertical movement at each column and joins the medians of the 5–15% and 85–95% bands.
- [`projection.py L70`](Python/analysis/projection.py#L70) `profile()` subtracts this line along the profile. [`slide_checks.py L40`](Python/analysis/slide_checks.py#L40) `midspan()` reports the median of the corrected values in the central 45–55% band.

In [W2](Python/analysis/fields/W_original.csv) the centre travels 5.089 mm. The left and right bands move 1.949 and 1.786 mm. Relative bend is 3.222 mm.

## Page 10. The three views show a similar bending pattern

The colour strips show total downward travel. The table shows how far the centre bends relative to the ends.

- [`dic.py L290`](Python/analysis/dic.py#L290) `pairs()` averages the four rectified images in each group and compares W2–W4 with the same W1 reference.
- [`dic.py L206`](Python/analysis/dic.py#L206) `measure()` returns the vertical displacement at each patch. [`slide_checks.py L40`](Python/analysis/slide_checks.py#L40) `midspan()` applies the end correction from page 9 to each view.

The [baseline readings](Python/analysis/results/fem_by_view.csv) are 3.222, 3.279 and 3.424 mm. The three views span 97 seconds. Both viewpoint and elapsed time change.

## Page 11. Three checks on the 8K baseline

Each comparison changes one part of the measurement or checks a distinct physical quantity.

- **Image correction.** [`run_water_matlab_rectification.m L55`](MATLAB/run_water_matlab_rectification.m#L55) samples the bottle series in MATLAB. [`compare.py L68`](Python/matlab_check/compare.py#L68) `loaded()` compares relative bends against OpenCV with the tracker held fixed. The [maximum difference](MATLAB/results/water_comparison.csv) is about 0.0000712 mm.
- **Tracking.** [`compare_trackers.py L38`](Python/validation/compare_trackers.py#L38) `dice_field()` aligns saved DICe results with the custom tracker. [`compare_trackers.py L56`](Python/validation/compare_trackers.py#L56) `metrics()` applies the same end correction. The [largest difference](Python/validation/records/tracker_reference.csv) is about 0.0102 mm.
- **Physical gap.** [`clearance.py L88`](Python/validation/clearance.py#L88) `midpoint_gaps()` measures clearance beneath the centre. The optical loss is 5.083 mm and the [caliper loss](Python/validation/records/caliper.json) is 4.98 mm. Page 19 explains the difference from relative bend.

## Page 12. Did the top of the board shorten or stretch?

Under load the right view suggests slight stretching where the other views show compression. The stationary board provides a check on that sign change.

- [`audit.py L67`](Python/analysis/audit.py#L67) `collect()` takes the median upper-row strain between 45% and 55% of the span. The [baseline values](Python/analysis/results/fem_by_view.csv) are −0.456% front, −0.347% left and +0.059% right.
- [`dic.py L290`](Python/analysis/dic.py#L290) `pairs()` compares the first two frontal images with the last two for G1. G3 compares the front and right group means.
- [`compare.py L49`](Python/matlab_check/compare.py#L49) `unloaded()` computes [whole-field strain RMS](MATLAB/results/zero_control.csv) over 243 valid positions on the MATLAB images. It rises from 0.0120% to 0.8005%.

The unloaded RMS covers the entire face. Subtracting it from a local signed median would mix two different measurements.

## Page 13. Two radial corrections reduced apparent strain

An error that changes with distance from the lens centre can change the spacing between two speckles. The unloaded board lets us test whether correcting this effect reduces apparent strain.

1. [`slide_checks.py L56`](Python/analysis/slide_checks.py#L56) `radial_bins()` resolves the checkerboard prediction error along the outward radius. The mean is +3.62 px at radii of 600–900 px and −1.69 px at 1,800–2,100 px.
2. **Method A.** [`rational.py L110`](Python/analysis/rational.py#L110) `fit()` fits a ratio of two radial polynomials to the 24 checkerboards and updates the poses of the 44 experimental photographs. Test corner RMS falls from 3.808 to 3.024 px.
3. **Method B.** [`replay.py L112`](Python/analysis/replay.py#L112) `calibrate()` uses residual displacements in G2–G5 relative to G1 to fit a smooth radial correction. [`replay.py L165`](Python/analysis/replay.py#L165) `apply()` applies the [fixed curve](Python/analysis/inputs/rational_spline.json) to G6, G7 and the bottle series.
4. [`evidence_plots.py L15`](Python/analysis/evidence_plots.py#L15) `diagnostics()` plots the residuals and the test results. The [pooled RMS for G6 and G7](Python/analysis/results/cross_view.csv) is 0.652% at baseline, 0.309% with A and 0.132% with B.

## Page 14. Strain disagreement between views fell by 75.6%

Compare the same positions across photographs. The fourth column shows the strain that the mechanical model predicts each camera would measure.

1. [`slide_checks.py L27`](Python/analysis/slide_checks.py#L27) `comparison()` forms front − left, front − right and left − right at 243 valid positions. It pools all 729 differences before taking the root mean square.
2. [`audit.py L44`](Python/analysis/audit.py#L44) `pred()` projects the model for each camera. [`audit.py L67`](Python/analysis/audit.py#L67) `collect()` pairs predictions with measurements by position and layer.
3. [`evidence_plots.py L50`](Python/analysis/evidence_plots.py#L50) `maps()` draws all [strain fields](Python/analysis/results/profiles.csv) on one scale. Grey marks a missing estimate.

In the right view, [`slide_checks.py L94`](Python/analysis/slide_checks.py#L94) `model_table()` takes the upper-row median at 45–55% of the span. It changes from +0.059% to −0.558% with A and −0.613% with B.

The [RMS disagreement](Python/analysis/results/cross_view.csv) falls from 0.432694 through 0.265464 to 0.105771 percentage points. [`slide_checks.py L123`](Python/analysis/slide_checks.py#L123) `model_table()` calculates the reduction as `100 × (1 − 0.105771 / 0.432694) = 75.6%`. This measures agreement across views. A shared bias could remain.

## Page 15. All three views came within 0.10 mm of the model

The finite element model (FEM) predicts the incremental movement caused by the bottle. Both the model and the experiment use the same end correction.

1. [`solid.py L144`](Python/analysis/solid.py#L144) `solve()` solves the board under gravity alone and then with a 9.52 N circular load. [`solid.py L105`](Python/analysis/solid.py#L105) `contact()` allows the foam to lift off a roller. Subtracting the two states isolates the bottle load.
2. [`projection.py L97`](Python/analysis/projection.py#L97) `fit()` samples the simulated face at the DIC positions. [`projection.py L85`](Python/analysis/projection.py#L85) `parallax()` accounts for apparent movement caused by depth changes. [`projection.py L81`](Python/analysis/projection.py#L81) `bend()` calculates relative bend.
3. [`render_fem.py L30`](Python/analysis/render_fem.py#L30) `render()` draws the [nominal solution](Python/analysis/inputs/main_base.npz) at eight times the deformation. The colours retain the computed displacement in mm.

At the assumed modulus of 7 MPa the prediction is about 3.30 mm. [Method B](Python/analysis/results/fem_by_view.csv) gives 3.204, 3.256 and 3.286 mm. Mesh refinement changes the front estimate by 0.05633 mm. The slide’s 0.057 mm comes from subtracting the rounded values.

## Page 16. Moving-camera DIC captured the bend in all three views

The summary separates apparent strain on a stationary board, differences across loaded views and differences from the model.

- [`audit.py L176`](Python/analysis/audit.py#L176) `metrics()` calculates [G6/G7 RMS and loaded pairwise RMS](Python/analysis/results/cross_view.csv).
- [`audit.py L67`](Python/analysis/audit.py#L67) `collect()` compares each view with its own FEM projection. [Strain RMS against FEM](Python/analysis/results/fem_pooled.csv) falls from 0.356 to 0.170 percentage points.
- [`slide_checks.py L183`](Python/analysis/slide_checks.py#L183) `mechanical_checks()` subtracts the smallest relative bend from the largest. The spread falls from 0.202 to 0.082 mm.

The three views agree more closely after correction. Absolute strain still requires an independent measurement.

## Page 17. Why choose a rational lens model?

The smallest checkerboard error can select a lens model that performs less well on the foam.

- [`candidate_fit.py L35`](Python/analysis/candidate_fit.py#L35) `polyfit()` fits five polynomial terms. [`candidate_spline.py L79`](Python/analysis/candidate_spline.py#L79) `main()` selects a spline from checkerboard observations alone. Method B on page 13 instead derives its additional correction from unloaded speckle motion.
- [`candidate_fields.py L36`](Python/analysis/candidate_fields.py#L36) `run()` estimates poses and measures the same patches for both alternatives.
- [`slide_checks.py L94`](Python/analysis/slide_checks.py#L94) `model_table()` compares the [camera fits](Python/analysis/inputs/candidate_models.json) with strain in the two reserved views. The checkerboard spline gives 2.935 px and 0.477% strain RMS. The rational model gives 3.024 px and 0.309%.

## Page 18. How did we locate the phone and the foam?

Camera position and foam depth are separate estimates in the coordinate system of tag 2.

- [`verify.py L25`](Python/geometry/verify.py#L25) `camera_groups()` computes each camera centre as `C = −Rᵀt`, then averages four exposures per group for the [pose table](Python/analysis/inputs/W_camera_poses.csv).
- [`rectify.py L208`](Python/geometry/rectify.py#L208) `estimate_plane()` matches the loaded front image to the left and right images, triangulates the matches and fits one [bottle-series plane](Python/analysis/inputs/W_plane.json).
- [`planes.py L27`](Python/geometry/planes.py#L27) `main()` repeats the fit with the archived poses. The 725 front–left and 332 front–right matches give 0.310 mm RMS along Z. Refitting the poses changed the accepted matches and gave 0.340 mm.

W1 has only a frontal view. These photographs cannot independently recover the change in depth between unloaded and loaded states.

## Page 19. Why does the caliper read nearly 5 mm?

A caliper measures the gap from the baseplate to the board. The reading includes movement at the supports.

1. [`clearance.py L28`](Python/validation/clearance.py#L28) `lower_edge()` locates the lower edge. [`clearance.py L61`](Python/validation/clearance.py#L61) `front_contours()` reconstructs and averages the contours of four W1 and four W2 photographs.
2. [`clearance.py L88`](Python/validation/clearance.py#L88) `midpoint_gaps()` measures midpoint distance along the [baseplate normal](Python/validation/records/base_plane.json). [`clearance.py L98`](Python/validation/clearance.py#L98) `main()` compares the change with the manual reading.

The [optical change](Python/validation/records/gap_reference.json) is 5.083 mm, 0.103 mm above the [manual change](Python/validation/records/caliper.json). The 3.222 mm on page 9 excludes end motion.

## Page 20. Does the spline tail affect the strain result?

Some right-view patches extend beyond the radii covered by the unloaded training images. The test removes every strain estimate that depends on one of those patches.

- [`slide_checks.py L127`](Python/analysis/slide_checks.py#L127) `patch_radii()` checks all four corners of each patch in each exposure, including the [measured loaded shifts](Python/analysis/fields/W_plus.csv). The largest normalised radius is 0.4911 on the nominal training grid and 0.5041 in W4.
- [`slide_checks.py L149`](Python/analysis/slide_checks.py#L149) `tail_check()` excludes the full affected neighbourhood. [`slide_checks.py L27`](Python/analysis/slide_checks.py#L27) `comparison()` uses identical retained positions for all three models.

At a radius cutoff of 0.49, six patches affect nine strain estimates. The remaining 234 positions still show a 76.9% reduction in disagreement.

## Page 21. How sensitive is the model to foam stiffness?

The predicted bend depends on the assumed stiffness of the foam.

- [`solid.py L49`](Python/analysis/solid.py#L49) `elastic()` constructs the stiffness matrix for the chosen Young’s modulus and Poisson’s ratio.
- [`slide_checks.py L175`](Python/analysis/slide_checks.py#L175) `projected_bend()` approximates the sensitivity by scaling the [7 MPa displacement solution](Python/analysis/inputs/main_base.npz) by `7/E`, projecting it again and subtracting end motion.
- [`slide_checks.py L183`](Python/analysis/slide_checks.py#L183) `mechanical_checks()` gives about 3.85 mm at 6 MPa and 2.89 mm at 8 MPa. The specimen’s modulus was never measured independently.

## Page 22. Which correction would we use again?

The preferred correction depends on which quantity is being measured.

- [`dic.py L178`](Python/analysis/dic.py#L178) `bend_metrics()` calculates relative bend for the stationary board. [`slide_checks.py L183`](Python/analysis/slide_checks.py#L183) `mechanical_checks()` finds less apparent bend in G6 and G7 with A.
- [`audit.py L176`](Python/analysis/audit.py#L176) `metrics()` shows lower [loaded strain disagreement](Python/analysis/results/cross_view.csv) with B. [`audit.py L67`](Python/analysis/audit.py#L67) `collect()` compares the [complete bending profiles](Python/analysis/results/fem_pooled.csv) against FEM.

An illustrative 0.5 mm increase in depth at 330 mm would produce about −0.15% apparent strain. The experiment did not measure that depth change. The 97-second sequence also combines camera movement with possible foam creep.

## Page 23. Why did we recalibrate at 8K?

Both calibrations were tested on the same 8K photographs to check whether the earlier 4K calibration transferred to the experiment.

1. [`compare_modes.py L21`](Python/geometry/compare_modes.py#L21) `scaled_K()` rescales the [4K camera parameters](Python/geometry/inputs/4k/calibration.json) to 8K while preserving pixel centres.
2. [`compare_modes.py L29`](Python/geometry/compare_modes.py#L29) `compare()` predicts the excluded checkerboard corners. RMS error is 69.31 px after transfer and 3.81 px with the native calibration.
3. [`rectify.py L162`](Python/geometry/rectify.py#L162) `compare_intrinsics()` repeats the [fourth-tag test](Python/geometry/reference/W_intrinsics_comparison.csv) on the bottle photographs. The errors are 20.72 and 2.69 px.

Corner coverage also increased from 41.81% to 88.53%, so the experiment cannot isolate resolution alone. The comparison on page 14 starts with the native 8K calibration.
