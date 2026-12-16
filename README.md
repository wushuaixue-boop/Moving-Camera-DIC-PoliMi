# Moving-camera DIC on a foam board

[README_slides.md](README_slides.md) links each page of the [presentation](Moving_Camera_DIC_Final.pdf) to the calculation and its data.

**Z** identifies the seven unloaded views (G1–G7). **W** identifies the bottle series (W1–W4). Each position has four exposures. MATLAB and OpenCV rectify the photographs separately. The same Python tracker measures both outputs.

## MATLAB

### [`MATLAB/run_rectification.m`](MATLAB/run_rectification.m)

Rebuilds both unloaded controls and the bottle series from 44 original photographs using one camera calibration.

`run_rectification(outDir)` · [L1](MATLAB/run_rectification.m#L1)  
Creates the output folder, exports camera parameters, calls both rectifiers and returns the output path.

### [`MATLAB/export_calibration_mat.m`](MATLAB/export_calibration_mat.m)

Converts the shared checkerboard calibration from OpenCV conventions into camera parameters for MATLAB image rectification.

`export_calibration_mat(jsonFile, matFile)` · [L1](MATLAB/export_calibration_mat.m#L1)  
Reads the JSON calibration, shifts the principal point by one pixel, separates distortion coefficients and optionally saves checkerboard poses.

### [`MATLAB/run_zero_rectification.m`](MATLAB/run_zero_rectification.m)

Tests how updating the camera pose affects image alignment across seven views of the stationary board.

`run_zero_rectification(outDir, freeze, in)` · [L1](MATLAB/run_zero_rectification.m#L1)  
Projects the foam grid using each exposure’s pose or the first frontal pose and saves corrected images with a manifest.

### [`MATLAB/project_water_points.m`](MATLAB/project_water_points.m)

Provides a common camera projection for the unloaded control and bottle experiment while preserving lens distortion.

`project_water_points(p, R, t, in)` · [L1](MATLAB/project_water_points.m#L1)  
Transforms world points into camera coordinates, applies radial and tangential distortion and returns one-based pixel locations.

### [`MATLAB/run_water_matlab_rectification.m`](MATLAB/run_water_matlab_rectification.m)

Recreates the 16 bottle experiment images on a common physical grid for comparison with OpenCV.

`run_water_matlab_rectification(outDir, in)` · [L1](MATLAB/run_water_matlab_rectification.m#L1)  
Checks 256 projected tag corners, samples each original photograph by bilinear interpolation and returns projection errors per frame.

## Python · Camera calibration and geometry

### [`Python/geometry/detect_corners.py`](Python/geometry/detect_corners.py)

Detects and verifies 54 internal checkerboard intersections per JPEG and exports their native pixel coordinates.

| Function | Line | Operation |
| --- | --- | --- |
| `candidate_lattices(small)` | [L15](Python/geometry/detect_corners.py#L15) | Searches a reduced image for candidate checkerboard grids, including subgrids within larger detections. |
| `orient(lattice)` | [L36](Python/geometry/detect_corners.py#L36) | Reverses rows or columns as needed so grid coordinates increase rightward and downward. |
| `has_expected_saddles(small, grid)` | [L44](Python/geometry/detect_corners.py#L44) | Checks the alternating brightness pattern around every proposed intersection and rejects grids containing invalid corners. |
| `observations(path)` | [L66](Python/geometry/detect_corners.py#L66) | Verifies a reduced grid, refines its corners at full resolution and returns a six-row array of pixel coordinates. |
| `main()` | [L99](Python/geometry/detect_corners.py#L99) | Processes sorted JPEG files and writes the filename, grid indices and refined pixel coordinates for each corner. |

### [`Python/geometry/calibrate.py`](Python/geometry/calibrate.py)

Fits camera parameters to native 8K checkerboard observations and tests corner predictions on reserved photographs.

| Function | Line | Operation |
| --- | --- | --- |
| `read_observations(path, photos, pitch)` | [L22](Python/geometry/calibrate.py#L22) | Matches corner records to JPEGs, checks camera settings and converts grid indices to physical board coordinates. |
| `fit(objects, images, size, flags)` | [L52](Python/geometry/calibrate.py#L52) | Fits camera intrinsics, distortion coefficients and individual image poses from paired board coordinates and image pixels. |
| `errors(obj, uv, rvec, t, K, dist)` | [L57](Python/geometry/calibrate.py#L57) | Projects board points through the camera model and subtracts measured pixels to obtain signed residual vectors. |
| `rms(residual)` | [L61](Python/geometry/calibrate.py#L61) | Returns the square root of the mean squared length of the two-dimensional pixel residuals. |
| `validate(objects, images, grids, size, flags, folds)` | [L65](Python/geometry/calibrate.py#L65) | Refits intrinsics on training photos and alternates corner subsets to estimate each reserved pose and score the remaining corners. |
| `write_csv(path, header, rows)` | [L87](Python/geometry/calibrate.py#L87) | Writes a header and numerical rows to a CSV file with a UTF-8 byte order mark. |
| `main()` | [L94](Python/geometry/calibrate.py#L94) | Compares six distortion models, selects one within 0.01 pixels of the lowest validation error and exports calibration results. |

### [`Python/geometry/tag_scale.py`](Python/geometry/tag_scale.py)

Defines the measured and nominal AprilTag edges, their scale ratio and the resulting rectified grid pitch in millimetres.

### [`Python/geometry/rectify.py`](Python/geometry/rectify.py)

Fits camera poses and the foam plane for the bottle experiment and produces 16 rectified images.

| Function | Line | Operation |
| --- | --- | --- |
| `table(path, columns, rows)` | [L22](Python/geometry/rectify.py#L22) | Writes named columns and their data rows to a UTF-8 CSV file. |
| `save_json(path, data)` | [L29](Python/geometry/rectify.py#L29) | Saves structured results as indented JSON and rejects nonfinite numeric values. |
| `matrix(p)` | [L33](Python/geometry/rectify.py#L33) | Converts the rotation vector in the first three pose entries into a rotation matrix. |
| `project(xyz, pose, K, dist)` | [L37](Python/geometry/rectify.py#L37) | Maps three-dimensional points to image pixels using the camera pose, intrinsic matrix and lens distortion. |
| `gray(path)` | [L41](Python/geometry/rectify.py#L41) | Decodes a JPEG as grayscale while preserving its original pixel orientation. |
| `edge_corners(im, coarse)` | [L45](Python/geometry/rectify.py#L45) | Fits lines to intensity transitions at each outer tag edge and intersects adjacent lines to refine corner positions. |
| `detect(files)` | [L80](Python/geometry/rectify.py#L80) | Detects four upright AprilTags, refines their corners at native resolution and returns coordinates in MATLAB corner order. |
| `fit_bundle(obs, K, dist)` | [L104](Python/geometry/rectify.py#L104) | Jointly fits rigid tag geometry and camera poses to observed corners, then converts fitted lengths to measured millimetres. |
| `fit_bundle.unpack(x)` | [L126](Python/geometry/rectify.py#L126) | Decodes the optimisation vector into four rigid squares and one pose per exposure. |
| `fit_bundle.residual(x)` | [L130](Python/geometry/rectify.py#L130) | Stacks predicted minus observed corner coordinates across photographs into one vector for the least-squares solver. |
| `validation_rows(obs, files, K, dist)` | [L143](Python/geometry/rectify.py#L143) | Excludes a group from map fitting and records fourth-tag prediction errors for each three-tag pose estimate. |
| `compare_intrinsics(obs, files, current, other_json)` | [L162](Python/geometry/rectify.py#L162) | Repeats camera fitting and tag validation with scaled 4K intrinsics and compares grouped errors against native 8K results. |
| `remap(im, xyz, p, K, dist, shape)` | [L189](Python/geometry/rectify.py#L189) | Projects the surface grid in strips and bilinearly samples the source image at the resulting pixel locations. |
| `plane_grid(ax, ay, pixel=GRID_PITCH_MM, intercept=0.0)` | [L199](Python/geometry/rectify.py#L199) | Computes regular horizontal and vertical coordinates and evaluates the specified plane to return three-dimensional sampling points. |
| `estimate_plane(files, poses, K, dist, out)` | [L208](Python/geometry/rectify.py#L208) | Triangulates filtered speckle matches across three loaded views and returns robust plane coefficients and depth statistics. |
| `main()` | [L264](Python/geometry/rectify.py#L264) | Processes sixteen bottle-series photos, checks tag predictions, estimates the surface and exports rectified images with their grid and manifest. |

### [`Python/geometry/estimate_geometry.py`](Python/geometry/estimate_geometry.py)

Estimates camera poses, fixed tag geometry and the foam surface from seven unloaded viewpoints.

| Function | Line | Operation |
| --- | --- | --- |
| `describe_groups(files)` | [L22](Python/geometry/estimate_geometry.py#L22) | Checks that 28 ordered photos form seven groups of four with the expected starting timestamps. |
| `triangulate_pair(keys, descriptors, side, region, fit0, fit1, K, dist)` | [L27](Python/geometry/estimate_geometry.py#L27) | Matches speckle descriptors between views, filters inconsistent pairs and triangulates unique features into three-dimensional points. |
| `estimate_plane(files, poses, K, dist, output)` | [L50](Python/geometry/estimate_geometry.py#L50) | Fits the unloaded plane from G1 to G3 and checks depth residuals against G5 to G7. |
| `estimate_plane.bitmap(i)` | [L52](Python/geometry/estimate_geometry.py#L52) | Projects one grayscale frame onto the provisional zero-depth grid for speckle matching. |
| `export_geometry(files, xyz, poses, obs, K, dist, output)` | [L90](Python/geometry/estimate_geometry.py#L90) | Computes camera centres, viewing angles and corner residuals, then writes pose, corner and tag tables. |
| `tag_holdout(files, obs, K, dist, output)` | [L110](Python/geometry/estimate_geometry.py#L110) | Rebuilds the tag map without each test group and predicts each missing fourth tag from the remaining three. |
| `main()` | [L126](Python/geometry/estimate_geometry.py#L126) | Reads unloaded photos and calibration parameters, fits the shared geometry, exports poses and runs plane and tag checks. |

### [`Python/geometry/planes.py`](Python/geometry/planes.py)

Repeats foam surface reconstruction from original photographs while keeping the archived camera poses fixed.

| Function | Line | Operation |
| --- | --- | --- |
| `read_poses(series, photo_folder)` | [L14](Python/geometry/planes.py#L14) | Pairs photo filenames with stored translations and converts archived rotation matrices to Rodrigues vectors. |
| `main()` | [L27](Python/geometry/planes.py#L27) | Loads the original camera calibration and runs both surface fits, saving matched points and depth statistics. |

### [`Python/geometry/cad/export_measured_scale.py`](Python/geometry/cad/export_measured_scale.py)

Converts the archived CAD camera poses and six fixed tag locations to the measured 28.7 mm scale.

`export()` · [L11](Python/geometry/cad/export_measured_scale.py#L11)  
Scales camera centres, translations and tag corners, recomputes distances to midspan and writes two CSV tables.

### [`Python/geometry/compare_modes.py`](Python/geometry/compare_modes.py)

Compares native 8K calibration against scaled 4K parameters using the same measured 8K checkerboard corners.

| Function | Line | Operation |
| --- | --- | --- |
| `load_run(folder)` | [L11](Python/geometry/compare_modes.py#L11) | Reads calibration parameters and groups board coordinates and measured pixel locations by photograph. |
| `scaled_K(data, scale)` | [L21](Python/geometry/compare_modes.py#L21) | Rescales focal lengths and shifts the principal point to preserve the pixel centre convention. |
| `compare(test, source)` | [L29](Python/geometry/compare_modes.py#L29) | Reports prediction RMS for both camera models across all test corners and separately outside the earlier calibration hull. |

### [`Python/geometry/verify.py`](Python/geometry/verify.py)

Summarises calibration, pose and surface results from archived tables or a fresh geometry run.

| Function | Line | Operation |
| --- | --- | --- |
| `read_rows(file, count)` | [L12](Python/geometry/verify.py#L12) | Loads named CSV rows and raises an error if the record count differs from the expected count. |
| `rms(rows, column)` | [L20](Python/geometry/verify.py#L20) | Combines equal-sized groups by taking the square root of the mean of their squared RMS values. |
| `camera_groups(rows)` | [L25](Python/geometry/verify.py#L25) | Reconstructs camera centres and yaw, checks stored centres and averages four consecutive exposures per viewpoint. |
| `main()` | [L40](Python/geometry/verify.py#L40) | Selects saved or recomputed results and prints calibration accuracy, tag tests, camera movement, plane statistics and coverage. |

## Python · Displacement, strain and lens correction

### [`Python/analysis/photos.py`](Python/analysis/photos.py)

Checks that the two experimental image series contain the same 44 files used for DIC.

`resolve()` · [L10](Python/analysis/photos.py#L10)  
Finds the photo folders, verifies file sizes and Git hashes, and fetches missing images only with `--fetch`.

### [`Python/analysis/dic.py`](Python/analysis/dic.py)

Measures the motion of speckle patches and calculates local axial strain and relative midspan deflection.

| Function | Line | Operation |
| --- | --- | --- |
| `read(p)` | [L19](Python/analysis/dic.py#L19) | Loads a JSON record and accepts a leading UTF-8 byte order mark. |
| `readcsv(p)` | [L23](Python/analysis/dic.py#L23) | Reads a result table while preserving the original floating-point values. |
| `project(xyz, pose, K, dist)` | [L39](Python/analysis/dic.py#L39) | Projects points in millimetres into the raw photograph using the supplied pose and lens model. |
| `gray(path)` | [L45](Python/analysis/dic.py#L45) | Decodes the original grayscale image in sensor orientation so pixel coordinates match the calibration. |
| `remap(im, xyz, p, K, dist, shape)` | [L51](Python/analysis/dic.py#L51) | Projects the face grid in batches and interpolates brightness from the original image with OpenCV. |
| `plane_grid(ax, ay, pixel=GRID_PITCH_MM, intercept=0.0)` | [L70](Python/analysis/dic.py#L70) | Builds the calibrated X–Y grid and evaluates the fitted plane to obtain the depth of each sample. |
| `grid_points(roi)` | [L83](Python/analysis/dic.py#L83) | Places three patch centres between the upper and lower boundaries at each of 85 columns. |
| `peak(a, b, x, y, dx, dy, search)` | [L102](Python/analysis/dic.py#L102) | Finds the strongest normalised correlation peak and refines its position using the surrounding nine values. |
| `correlate(a, b, points)` | [L136](Python/analysis/dic.py#L136) | Tracks each patch in both directions and rejects weak, ambiguous or inconsistent matches. |
| `mean_image(images)` | [L150](Python/analysis/dic.py#L150) | Averages aligned exposures and rounds the resulting pixel intensities to eight bits. |
| `rms(values)` | [L154](Python/analysis/dic.py#L154) | Returns the root mean square of the supplied values or NaN for an empty sample. |
| `percentile_abs(values, percent=95)` | [L158](Python/analysis/dic.py#L158) | Takes the requested percentile of absolute values, using the 95th percentile by default. |
| `axial_strain(u, points, good)` | [L162](Python/analysis/dic.py#L162) | Fits horizontal displacement against position along one row and returns 100 times the slope as strain in percent. |
| `bend_metrics(v, frac)` | [L178](Python/analysis/dic.py#L178) | Subtracts the line joining the two end bands and returns the median central deflection in millimetres. |
| `measure(a, b, points, frac)` | [L206](Python/analysis/dic.py#L206) | Converts accepted shifts to millimetres and returns the displacement field, strain, match quality and summary statistics. |
| `geom(series)` | [L246](Python/analysis/dic.py#L246) | Loads the camera poses, face outline and plane for one series and computes patch locations. |
| `Rt(r)` | [L259](Python/analysis/dic.py#L259) | Reads one pose record into a rotation matrix and a translation vector in millimetres. |
| `xyz(points, abc)` | [L268](Python/analysis/dic.py#L268) | Converts grid locations to millimetres and evaluates their depth on the fitted plane. |
| `poses(series)` | [L273](Python/analysis/dic.py#L273) | Converts each rotation matrix to a Rodrigues vector and appends the three translation components. |
| `raw(series, i)` | [L280](Python/analysis/dic.py#L280) | Opens a photograph by series and exposure index and checks its 8192 × 6144 resolution. |
| `pairs(series, images, which=None)` | [L290](Python/analysis/dic.py#L290) | Compares each group mean with the frontal reference and splits the first group in half to test repeatability. |

### [`Python/analysis/rational.py`](Python/analysis/rational.py)

Fits Method A to the checkerboards and updates the poses of all 44 experimental photographs.

| Function | Line | Operation |
| --- | --- | --- |
| `blocks()` | [L13](Python/analysis/rational.py#L13) | Groups checkerboard corners by photograph and splits each board into alternating sets for testing. |
| `basefit(train, rational=False)` | [L25](Python/analysis/rational.py#L25) | Fits intrinsics and board poses with either a three-term polynomial or a six-coefficient rational lens model. |
| `polyval(s, co)` | [L46](Python/analysis/rational.py#L46) | Evaluates a radial polynomial in squared radius using nested multiplication. |
| `project(a, M, d, key)` | [L53](Python/analysis/rational.py#L53) | Applies the selected radial scale, focal lengths and principal point to normalised image coordinates. |
| `points(X, rt, M, d, key)` | [L60](Python/analysis/rational.py#L60) | Transforms object coordinates into camera coordinates, divides by depth and projects them to pixels. |
| `pose(X, obs, t0, M, d, key)` | [L65](Python/analysis/rational.py#L65) | Refines rotation and translation to minimise pixel errors while keeping lens parameters fixed. |
| `validate(test, M, d, key)` | [L73](Python/analysis/rational.py#L73) | Estimates a test pose on alternating corners, scores the other corners and repeats with the sets reversed. |
| `safety(M, d, key)` | [L85](Python/analysis/rational.py#L85) | Checks the denominator, monotonicity and radial coverage of the mapping over a sampled range. |
| `fit()` | [L110](Python/analysis/rational.py#L110) | Tests five photo groups, refits the full calibration and uses 16 tag corners per photograph to refine poses. |

### [`Python/analysis/replay.py`](Python/analysis/replay.py)

Regenerates baseline, Method A and Method B displacement and strain fields from the original photographs.

| Function | Line | Operation |
| --- | --- | --- |
| `radial(pose, abc, xy, N=12, limit=0.6)` | [L38](Python/analysis/replay.py#L38) | Converts a change in each radial spline coefficient into a predicted displacement on the foam. |
| `ga(points)` | [L58](Python/analysis/replay.py#L58) | Builds the local slope weights for strain estimation from the patch centres along each row. |
| `regress(U, A, G, fold, reg, exxWeight, wy, degree)` | [L71](Python/analysis/replay.py#L71) | Estimates spline coefficients from weighted unloaded displacements after removing row trends and penalising excessive curvature. |
| `setup(s)` | [L95](Python/analysis/replay.py#L95) | Checks the photograph order and replaces baseline poses with the corresponding Method A poses. |
| `calibrate()` | [L112](Python/analysis/replay.py#L112) | Uses residual motion in G2–G5 relative to G1 to estimate 15 interior spline values with fixed zero endpoints. |
| `calibrate.field(g, xy)` | [L124](Python/analysis/replay.py#L124) | Averages each patch’s sensitivity to the spline across the four camera poses of one view. |
| `factor(s)` | [L159](Python/analysis/replay.py#L159) | Evaluates the ratio of two cubic polynomials in squared radius for Method A. |
| `apply(s, m=None)` | [L165](Python/analysis/replay.py#L165) | Rectifies one series under two models, measures the same patches and checks the resulting fields against stored tables. |
| `apply.frame(i)` | [L179](Python/analysis/replay.py#L179) | Samples the raw photograph in horizontal strips with the selected lens and optional radial correction. |
| `main()` | [L236](Python/analysis/replay.py#L236) | Processes both series, fits the unloaded correction once and repeats the measurements with that correction held fixed. |

### [`Python/analysis/candidate_spline.py`](Python/analysis/candidate_spline.py)

Tests alternative spline sizes and smoothing strengths using checkerboard corners alone for page 17.

| Function | Line | Operation |
| --- | --- | --- |
| `jread(f)` | [L17](Python/analysis/candidate_spline.py#L17) | Reads the baseline calibration parameters from a JSON file. |
| `basis(uv, K, n)` | [L21](Python/analysis/candidate_spline.py#L21) | Converts a radial correction in image pixels into horizontal and vertical offsets for each corner. |
| `project(obj, rt, K, D)` | [L30](Python/analysis/candidate_spline.py#L30) | Projects one checkerboard and returns derivatives with respect to the six pose parameters. |
| `initial(obj, observed, K, D)` | [L35](Python/analysis/candidate_spline.py#L35) | Estimates a starting board pose from the known corner positions and observed pixels. |
| `sample(blocks, K, D, n)` | [L43](Python/analysis/candidate_spline.py#L43) | Removes the part of the corner error that a change in camera pose could explain. |
| `solve(sets, penalty)` | [L54](Python/analysis/candidate_spline.py#L54) | Fits radial coefficients by least squares with penalties on curvature and coefficient magnitude. |
| `test(hold, K, D, coef)` | [L62](Python/analysis/candidate_spline.py#L62) | Estimates each test pose on half the corners and sums squared errors on the other half, then swaps halves. |
| `main()` | [L79](Python/analysis/candidate_spline.py#L79) | Compares spline settings across five splits and refits the setting with the lowest observed RMS. |

### [`Python/analysis/candidate_fit.py`](Python/analysis/candidate_fit.py)

Fits the alternative polynomial and evaluates both checkerboard-only alternatives used in the lens comparison.

| Function | Line | Operation |
| --- | --- | --- |
| `correct(uv)` | [L19](Python/analysis/candidate_fit.py#L19) | Shifts projected pixels radially according to the saved checkerboard spline. |
| `undo(uv)` | [L28](Python/analysis/candidate_fit.py#L28) | Iteratively removes the spline shift from measured pixels before pose estimation. |
| `polyfit(train, order=5)` | [L35](Python/analysis/candidate_fit.py#L35) | Jointly refines five radial terms, camera intrinsics and board poses starting with the three-term solution. |
| `polyfit.residual(p, jac=False)` | [L42](Python/analysis/candidate_fit.py#L42) | Returns the corner projection errors or their derivatives for the nonlinear fit. |
| `project(a, M, d, key)` | [L91](Python/analysis/candidate_fit.py#L91) | Converts normalised rays to pixels with the requested lens model and optional checkerboard spline. |
| `points(X, rt, M, d, key)` | [L98](Python/analysis/candidate_fit.py#L98) | Rotates and translates 3D points, divides by depth and applies the selected projection. |
| `pose(X, obs, t0, M, d, key)` | [L103](Python/analysis/candidate_fit.py#L103) | Fits one pose with the lens fixed and removes spline offsets first when applicable. |
| `validate(test, M, d, key)` | [L124](Python/analysis/candidate_fit.py#L124) | Tests the predicted positions of corners excluded from each board pose estimate. |
| `safety(M, d, key)` | [L136](Python/analysis/candidate_fit.py#L136) | Checks that radius increases monotonically and covers the corners of the image. |
| `main()` | [L161](Python/analysis/candidate_fit.py#L161) | Scores both alternative models and saves their coefficients for the image comparisons. |

### [`Python/analysis/candidate_fields.py`](Python/analysis/candidate_fields.py)

Measures the same foam patches under the two alternative calibrations on page 17.

| Function | Line | Operation |
| --- | --- | --- |
| `warp(uv)` | [L26](Python/analysis/candidate_fields.py#L26) | Converts normalised rays to baseline pixel positions before applying the checkerboard spline. |
| `run(series)` | [L36](Python/analysis/candidate_fields.py#L36) | Refits camera poses for one series and compares both models using the same DIC locations. |
| `run.frame(i)` | [L44](Python/analysis/candidate_fields.py#L44) | Matches 16 tag corners to their 3D locations, refines each pose and rectifies the photograph under both models. |
| `run.frame.err(pred)` | [L55](Python/analysis/candidate_fields.py#L55) | Calculates the RMS distance in pixels between observed and predicted tag corners for one exposure. |

## Python · Finite element model and comparison

### [`Python/analysis/solid.py`](Python/analysis/solid.py)

Solves the three-dimensional elastic board under gravity and bottle loading and verifies incremental nodal displacements against the archived solution.

| Function | Line | Operation |
| --- | --- | --- |
| `axes(t)` | [L28](Python/analysis/solid.py#L28) | Builds sparse matrices for products of linear shape functions and their derivatives along one mesh axis. |
| `axes.mat(val)` | [L33](Python/analysis/solid.py#L33) | Assembles supplied element integrals at adjacent node indices into a sparse matrix for one axis. |
| `elastic(grid, E, nu)` | [L49](Python/analysis/solid.py#L49) | Combines mesh coordinates and elastic constants into the global stiffness matrix and integration weights for gravity. |
| `elastic.grad(i, j)` | [L52](Python/analysis/solid.py#L52) | Forms a stiffness block for two derivative directions using Kronecker products of the three axis matrices. |
| `dissection(v)` | [L76](Python/analysis/solid.py#L76) | Recursively splits node indices along the longest mesh dimension to order unknowns for sparse factorisation. |
| `disk(x, d, x0, d0, r, inner)` | [L86](Python/analysis/solid.py#L86) | Distributes the prescribed force over a circular or annular footprint using area samples and bilinear nodal weights. |
| `contact(S, F)` | [L105](Python/analysis/solid.py#L105) | Uses the condensed stiffness and load to find roller displacements and reactions while allowing the board to lift off. |
| `solve(name, nx, nd, nh, E=7.0, nu=0.12, support=175.0, offset=2.5, loads=cases)` | [L144](Python/analysis/solid.py#L144) | Builds the mesh and contact system, solves each load case and saves incremental displacements, reactions and model parameters. |
| `solve.state(F)` | [L194](Python/analysis/solid.py#L194) | Solves for displacements under one force vector and checks equilibrium and contact before returning reactions and residual error. |

### [`Python/analysis/projection.py`](Python/analysis/projection.py)

Maps finite element displacements onto the measured grid and estimates apparent strain and deflection for each camera position.

| Function | Line | Operation |
| --- | --- | --- |
| `read(f)` | [L14](Python/analysis/projection.py#L14) | Reads the named JSON file from the input directory and returns its decoded contents. |
| `mat(v)` | [L29](Python/analysis/projection.py#L29) | Reshapes consecutive measurements into rows containing the upper, middle and lower samples at each position. |
| `geometry(x, y)` | [L44](Python/analysis/projection.py#L44) | Converts rectified pixel coordinates to distances along the model span and through the foam thickness. |
| `gauge(u)` | [L54](Python/analysis/projection.py#L54) | Fits local slopes of horizontal displacement along each layer and returns percentage strain where enough neighbours exist. |
| `central(u)` | [L66](Python/analysis/projection.py#L66) | Returns the median axial strain in the central band of each layer from horizontal displacements. |
| `profile(v)` | [L70](Python/analysis/projection.py#L70) | Combines vertical displacements across layers and subtracts the line joining the two representative end positions. |
| `bend(v)` | [L81](Python/analysis/projection.py#L81) | Returns the median relative deflection across the central tenth of the supplied vertical displacement field. |
| `parallax(x, y, delta, group)` | [L85](Python/analysis/projection.py#L85) | Projects depth changes onto the fitted face and averages apparent horizontal and vertical shifts across four camera centres. |
| `fit(path, fac=1.0, refit=True)` | [L97](Python/analysis/projection.py#L97) | Interpolates a saved displacement solution, optionally fits a depth plane and returns a displacement function, parameters, plane coefficients and depths. |
| `fit.calc(px, py)` | [L103](Python/analysis/projection.py#L103) | Samples model displacements at requested pixels, applies the scale factor and rotates motion into the measured face orientation. |
| `fit.shift(xx, yy)` | [L113](Python/analysis/projection.py#L113) | Returns horizontal and vertical displacement at specified pixels together with depth relative to the fitted plane. |

### [`Python/analysis/audit.py`](Python/analysis/audit.py)

Checks the nominal finite element solution and rebuilds five tables comparing measured motion, strain and model predictions.

| Function | Line | Operation |
| --- | --- | --- |
| `pred(factor, C)` | [L44](Python/analysis/audit.py#L44) | Projects scaled model displacements through the supplied camera centres and returns strain and bend profiles for three views. |
| `rms(x)` | [L58](Python/analysis/audit.py#L58) | Computes the root mean square of an array while ignoring missing values. |
| `corr(a, b)` | [L62](Python/analysis/audit.py#L62) | Calculates Pearson correlation using only positions where both input arrays contain finite values. |
| `collect()` | [L67](Python/analysis/audit.py#L67) | Matches measured and simulated gauges, verifies strain from horizontal motion and returns individual, pooled and pointwise comparisons. |
| `collect.thickness(t)` | [L124](Python/analysis/audit.py#L124) | Returns the median lower minus upper strain across the central tenth of a supplied field. |
| `metrics()` | [L176](Python/analysis/audit.py#L176) | Compares unloaded strain and loaded displacements and strains across views, then calculates the improvement from adding speckle correction. |
| `check_tables(tables, replay=False)` | [L240](Python/analysis/audit.py#L240) | Writes the recalculated tables and compares them with archived results using separate tolerances for image replay. |

### [`Python/analysis/render_fem.py`](Python/analysis/render_fem.py)

Draws the nominal deformed mesh from saved nodal displacements using actual vertical motion for the colour scale.

| Function | Line | Operation |
| --- | --- | --- |
| `find_default()` | [L26](Python/analysis/render_fem.py#L26) | Returns the default path to the archived nominal finite element solution. |
| `render(path, output)` | [L30](Python/analysis/render_fem.py#L30) | Checks mesh dimensions and force balance, magnifies the deformation eightfold and saves a figure showing the applied load. |
| `render.face(uv, scalar, sign)` | [L89](Python/analysis/render_fem.py#L89) | Interpolates nodal colours across triangles on one projected surface and overlays the original element edges. |

### [`Python/analysis/slide_checks.py`](Python/analysis/slide_checks.py)

Recalculates reported values from experiment tables and optionally checks ten regenerated fields against the archived measurements.

| Function | Line | Operation |
| --- | --- | --- |
| `field(series, method)` | [L20](Python/analysis/slide_checks.py#L20) | Loads one series and calibration method, sorts by group and node and verifies all 255 matches per group. |
| `comparison(method, keep=None)` | [L27](Python/analysis/slide_checks.py#L27) | Returns the retained gauge count, unloaded strain RMS and pooled disagreement between loaded views after optional spatial filtering. |
| `midspan()` | [L40](Python/analysis/slide_checks.py#L40) | Computes end motion, total central travel and relative bend from the original vertical displacement field for each loaded view. |
| `radial_bins()` | [L56](Python/analysis/slide_checks.py#L56) | Projects checkerboard errors onto radial directions, saves individual residuals and reports baseline means in two distance bands. |
| `model_table()` | [L94](Python/analysis/slide_checks.py#L94) | Compares five calibration methods using corner errors, unloaded strain, loaded view differences and upper strain in the right view. |
| `patch_radii(series)` | [L127](Python/analysis/slide_checks.py#L127) | Finds the largest normalised radius across each patch’s four corners and four exposures, incorporating measured shifts under load. |
| `tail_check()` | [L149](Python/analysis/slide_checks.py#L149) | Excludes gauges touching patches beyond each radius limit and compares strain disagreement across methods at the remaining positions. |
| `projected_bend(name, E=7.0)` | [L175](Python/analysis/slide_checks.py#L175) | Scales a saved solution inversely with assumed stiffness and returns relative midspan deflection after frontal projection. |
| `mechanical_checks()` | [L183](Python/analysis/slide_checks.py#L183) | Compares measured bends with two mesh predictions and evaluates stiffness sensitivity, unloaded drift and an illustrative depth error. |

### [`Python/analysis/evidence_plots.py`](Python/analysis/evidence_plots.py)

Recreates the calibration diagnostics and strain maps for slides 13 and 14 from measurement and prediction tables.

| Function | Line | Operation |
| --- | --- | --- |
| `diagnostics()` | [L15](Python/analysis/evidence_plots.py#L15) | Plots radial corner residuals, the fitted correction curve and unloaded strain RMS for the two reserved views. |
| `maps()` | [L50](Python/analysis/evidence_plots.py#L50) | Draws the three measured strain fields and corresponding model predictions for each viewpoint on a shared colour scale. |

### [`Python/analysis/plot.py`](Python/analysis/plot.py)

Plots loaded strain by layer and calibration, overlaying three camera views and the frontal model prediction with disagreement scores.

## Python · MATLAB image comparison

### [`Python/matlab_check/compare.py`](Python/matlab_check/compare.py)

Uses the shared Python tracker to measure apparent strain and compare bending after MATLAB and OpenCV rectification.

| Function | Line | Operation |
| --- | --- | --- |
| `track(folder, series, frozen=False)` | [L18](Python/matlab_check/compare.py#L18) | Checks the MATLAB grid and pose assignments, groups corrected images in fours and returns tracked patch displacements and strains. |
| `unloaded(work)` | [L49](Python/matlab_check/compare.py#L49) | Counts accepted patches and calculates RMS strain across valid locations in each unloaded group for both pose settings. |
| `loaded(work, reference)` | [L68](Python/matlab_check/compare.py#L68) | Matches 255 material points per loaded view and returns the signed difference in midspan deflection between rectification methods. |
| `main()` | [L89](Python/matlab_check/compare.py#L89) | Reads the run folder and OpenCV reference paths, then writes unloaded and loaded comparisons to separate CSV files. |

## Python · Tracker and clearance checks

### [`Python/validation/compare_trackers.py`](Python/validation/compare_trackers.py)

Compares archived custom DIC and Sandia DICe displacement fields using identical material points and strain windows.

| Function | Line | Operation |
| --- | --- | --- |
| `custom_field(case)` | [L23](Python/validation/compare_trackers.py#L23) | Reads the custom displacement field for a selected case, checks layer order and returns positions, span fractions and displacements. |
| `dice_field(case, xy)` | [L38](Python/validation/compare_trackers.py#L38) | Checks archived DICe matches, aligns them with the reference patch coordinates and converts pixel displacements to millimetres. |
| `metrics(xy, frac, uv)` | [L56](Python/validation/compare_trackers.py#L56) | Subtracts end motion from the bending profile and calculates midspan deflection, upper central strain and full-field RMS strain. |
| `check_rectifiers(loaded_bends)` | [L77](Python/validation/compare_trackers.py#L77) | Checks the three loaded deflections against archived rectification results and reports the largest absolute MATLAB and OpenCV difference. |
| `main()` | [L91](Python/validation/compare_trackers.py#L91) | Verifies tracker results for five cases, reports differences and optionally exports the three loaded bending profiles. |

### [`Python/validation/clearance.py`](Python/validation/clearance.py)

Checks the change in clearance beneath the board against caliper measurements using eight frontal photographs.

| Function | Line | Operation |
| --- | --- | --- |
| `lower_edge(gray)` | [L28](Python/validation/clearance.py#L28) | Traces a continuous lower edge through grayscale transitions and refines each vertical position to subpixel precision. |
| `front_contours(grid)` | [L61](Python/validation/clearance.py#L61) | Rectifies frontal photos, converts detected edges to three-dimensional coordinates and averages four contours for each load state. |
| `midpoint_gaps(contours, plane, tag_mm)` | [L88](Python/validation/clearance.py#L88) | Rescales the base plane offset and returns both midpoint clearances along the plane normal. |
| `main()` | [L98](Python/validation/clearance.py#L98) | Compares optical and caliper clearance losses, reports their difference and checks the measurements against archived values. |

## Photographs

[data/manifest.csv](data/manifest.csv) identifies each photograph, its group, the pages that use it, its source table and file hashes. Each checkerboard image supplies 54 corners. In the two foam series, photographs are listed in exposure order.

Times link to the original `IMG_20261209_HHMMSS.jpg` files. A suffix `_1` marks a second photograph in the same second. CAL uses [photo_calibration](data/photo_calibration/), G uses [photo_zero](data/photo_zero/) and W uses [photo_water](data/photo_water/).

| Group | Use | Capture time (HHMMSS) |
| --- | --- | --- |
| CAL 1 | Checkerboards held out together in split 1 | [171030](data/photo_calibration/IMG_20261209_171030.jpg) · [171032](data/photo_calibration/IMG_20261209_171032.jpg) · [171035](data/photo_calibration/IMG_20261209_171035.jpg) · [171045](data/photo_calibration/IMG_20261209_171045.jpg) · [171048](data/photo_calibration/IMG_20261209_171048.jpg) |
| CAL 2 | Checkerboards held out together in split 2 | [171055](data/photo_calibration/IMG_20261209_171055.jpg) · [171102](data/photo_calibration/IMG_20261209_171102.jpg) · [171107](data/photo_calibration/IMG_20261209_171107.jpg) · [171110](data/photo_calibration/IMG_20261209_171110.jpg) · [171118](data/photo_calibration/IMG_20261209_171118.jpg) |
| CAL 3 | Checkerboards held out together in split 3 | [171121](data/photo_calibration/IMG_20261209_171121.jpg) · [171126](data/photo_calibration/IMG_20261209_171126.jpg) · [171132](data/photo_calibration/IMG_20261209_171132.jpg) · [171137](data/photo_calibration/IMG_20261209_171137.jpg) · [171142](data/photo_calibration/IMG_20261209_171142.jpg) |
| CAL 4 | Checkerboards held out together in split 4 | [171147](data/photo_calibration/IMG_20261209_171147.jpg) · [171151](data/photo_calibration/IMG_20261209_171151.jpg) · [171154](data/photo_calibration/IMG_20261209_171154.jpg) · [171156](data/photo_calibration/IMG_20261209_171156.jpg) · [171159](data/photo_calibration/IMG_20261209_171159.jpg) |
| CAL 5 | Checkerboards held out together in split 5 | [171204](data/photo_calibration/IMG_20261209_171204.jpg) · [171209](data/photo_calibration/IMG_20261209_171209.jpg) · [171212](data/photo_calibration/IMG_20261209_171212.jpg) · [171334](data/photo_calibration/IMG_20261209_171334.jpg) |
| G1 | Unloaded front, reference and repeat test | [182422](data/photo_zero/IMG_20261209_182422.jpg) · [182423](data/photo_zero/IMG_20261209_182423.jpg) · [182424](data/photo_zero/IMG_20261209_182424.jpg) · [182425](data/photo_zero/IMG_20261209_182425.jpg) |
| G2 | Left, plane fit and spline fit | [182503](data/photo_zero/IMG_20261209_182503.jpg) · [182504](data/photo_zero/IMG_20261209_182504.jpg) · [182504_1](data/photo_zero/IMG_20261209_182504_1.jpg) · [182505](data/photo_zero/IMG_20261209_182505.jpg) |
| G3 | Right, plane fit and spline fit | [182531](data/photo_zero/IMG_20261209_182531.jpg) · [182531_1](data/photo_zero/IMG_20261209_182531_1.jpg) · [182532](data/photo_zero/IMG_20261209_182532.jpg) · [182533](data/photo_zero/IMG_20261209_182533.jpg) |
| G4 | Low front, spline fit | [182743](data/photo_zero/IMG_20261209_182743.jpg) · [182746](data/photo_zero/IMG_20261209_182746.jpg) · [182748](data/photo_zero/IMG_20261209_182748.jpg) · [182750](data/photo_zero/IMG_20261209_182750.jpg) |
| G5 | High front, spline fit and plane check | [182843](data/photo_zero/IMG_20261209_182843.jpg) · [182844](data/photo_zero/IMG_20261209_182844.jpg) · [182851](data/photo_zero/IMG_20261209_182851.jpg) · [182851_1](data/photo_zero/IMG_20261209_182851_1.jpg) |
| G6 | High right, spline test and plane check | [182925](data/photo_zero/IMG_20261209_182925.jpg) · [182926](data/photo_zero/IMG_20261209_182926.jpg) · [182927](data/photo_zero/IMG_20261209_182927.jpg) · [182928](data/photo_zero/IMG_20261209_182928.jpg) |
| G7 | High left, spline test and plane check | [183000](data/photo_zero/IMG_20261209_183000.jpg) · [183005](data/photo_zero/IMG_20261209_183005.jpg) · [183008](data/photo_zero/IMG_20261209_183008.jpg) · [183012](data/photo_zero/IMG_20261209_183012.jpg) |
| W1 | Unloaded front, reference for W2–W4 | [172414](data/photo_water/IMG_20261209_172414.jpg) · [172428](data/photo_water/IMG_20261209_172428.jpg) · [172429](data/photo_water/IMG_20261209_172429.jpg) · [172429_1](data/photo_water/IMG_20261209_172429_1.jpg) |
| W2 | Loaded front | [172501](data/photo_water/IMG_20261209_172501.jpg) · [172506](data/photo_water/IMG_20261209_172506.jpg) · [172507](data/photo_water/IMG_20261209_172507.jpg) · [172513](data/photo_water/IMG_20261209_172513.jpg) |
| W3 | Loaded left | [172540](data/photo_water/IMG_20261209_172540.jpg) · [172553](data/photo_water/IMG_20261209_172553.jpg) · [172554](data/photo_water/IMG_20261209_172554.jpg) · [172555](data/photo_water/IMG_20261209_172555.jpg) |
| W4 | Loaded right | [172636](data/photo_water/IMG_20261209_172636.jpg) · [172637](data/photo_water/IMG_20261209_172637.jpg) · [172637_1](data/photo_water/IMG_20261209_172637_1.jpg) · [172638](data/photo_water/IMG_20261209_172638.jpg) |

## Measurements, model inputs and results

### `MATLAB/results`

| File | Contents and use |
| --- | --- |
| [`zero_control.csv`](MATLAB/results/zero_control.csv) | Accepted patches, valid strain estimates and unloaded strain RMS for fixed and updated poses in G1–G7. |
| [`water_comparison.csv`](MATLAB/results/water_comparison.csv) | Relative deflection in each loaded view after MATLAB and OpenCV rectification, including the signed difference. |
| [`projection_check.csv`](MATLAB/results/projection_check.csv) | Agreement between MATLAB and OpenCV tag projections for each bottle photograph, alongside the error against detected corners. |
| [`pixel_check.csv`](MATLAB/results/pixel_check.csv) | Pixel differences between 72 regenerated grayscale images and the corresponding archived images, identified by Git hash. |

### `Python/geometry/inputs`

| File | Contents and use |
| --- | --- |
| [`initial_tag_map.csv`](Python/geometry/inputs/initial_tag_map.csv) | Starting coordinates for pose estimation before the rigid tag map is refined. |

### `Python/geometry/inputs/4k`

| File | Contents and use |
| --- | --- |
| [`calibration.json`](Python/geometry/inputs/4k/calibration.json) | Preliminary 4K camera parameters and corner coverage for the transfer test on page 23. |
| [`corners.csv`](Python/geometry/inputs/4k/corners.csv) | Measured 4K checkerboard corners used to determine the region covered by the earlier calibration. |

### `Python/geometry/cad`

| File | Contents and use |
| --- | --- |
| [`camera_poses_cad_30p00mm.csv`](Python/geometry/cad/camera_poses_cad_30p00mm.csv) | Seven representative camera positions and orientations in the original CAD frame with a nominal 30 mm tag. |
| [`zero_6tag_poses_cad.json`](Python/geometry/cad/zero_6tag_poses_cad.json) | Archived CAD solution for the upright and baseplate tags. The exporter rescales this existing solution. |

### `Python/geometry/reference`

| File | Contents and use |
| --- | --- |
| [`camera_poses_cad_28p70mm.csv`](Python/geometry/reference/camera_poses_cad_28p70mm.csv) | Scaled camera centres and the tag IDs used for the seven positions in the CAD illustration. |
| [`tag_map_cad_28p70mm.csv`](Python/geometry/reference/tag_map_cad_28p70mm.csv) | Centre and four corners of each fixed tag in the CAD frame at the measured scale. |
| [`Z_heldout_tag_rms.csv`](Python/geometry/reference/Z_heldout_tag_rms.csv) | Pixel prediction errors for 28 unloaded photographs with each of four tags omitted in turn. |
| [`W_intrinsics_comparison.csv`](Python/geometry/reference/W_intrinsics_comparison.csv) | Bottle-series tag errors with native 8K and transferred 4K intrinsics, by view and across views. |

### `Python/analysis`

| File | Contents and use |
| --- | --- |
| [`requirements.txt`](Python/analysis/requirements.txt) | Python package versions used for the measurements and numerical checks. |

### `Python/analysis/inputs`

| File | Contents and use |
| --- | --- |
| [`photos.json`](Python/analysis/inputs/photos.json) | Expected size and Git hash of each of the 44 foam photographs used by the Python tracker. |
| [`calibration.json`](Python/analysis/inputs/calibration.json) | Baseline 8K camera matrix, distortion, per-board poses and five checkerboard test splits. |
| [`corners.csv`](Python/analysis/inputs/corners.csv) | 1,296 measured checkerboard corners with board coordinates, image coordinates and signed projection residuals. |
| [`rational_spline.json`](Python/analysis/inputs/rational_spline.json) | Method A camera model and Method B spline coefficients, training groups and test groups. |
| [`candidate_models.json`](Python/analysis/inputs/candidate_models.json) | Checkerboard parameters and test scores for the polynomial, rational and checkerboard spline models. |
| [`W_grid.json`](Python/analysis/inputs/W_grid.json) | Output width, height, coordinate origin and 0.11958 mm sampling pitch for the bottle series. |
| [`main_base.npz`](Python/analysis/inputs/main_base.npz) | Nominal 15,000-element solution, nodal displacements, support reactions and simulation parameters. |
| [`fine_base.npz`](Python/analysis/inputs/fine_base.npz) | Refined 40,000-element solution used to quantify the change in predicted midspan deflection. |
| [`Z_camera_poses.csv`](Python/analysis/inputs/Z_camera_poses.csv) | Baseline rotations, translations, camera centres and corner errors for the unloaded series. |
| [`Z_rational_poses.csv`](Python/analysis/inputs/Z_rational_poses.csv) | Refitted camera poses and tag errors under Method A, also used by Method B for the unloaded series. |
| [`Z_tag_corners.csv`](Python/analysis/inputs/Z_tag_corners.csv) | Measured pixels and signed reprojection errors for the four upright tags for the unloaded series. |
| [`Z_tag_map_mm.csv`](Python/analysis/inputs/Z_tag_map_mm.csv) | Coordinates of the 16 tag corners in millimetres relative to tag 2 for the unloaded series. |
| [`Z_plane.json`](Python/analysis/inputs/Z_plane.json) | Face plane coefficients, image pairs and depth residuals for the unloaded series. |
| [`Z_roi.csv`](Python/analysis/inputs/Z_roi.csv) | Upper and lower boundaries of the speckled face in rectified pixels for the unloaded series. |
| [`W_camera_poses.csv`](Python/analysis/inputs/W_camera_poses.csv) | Baseline rotations, translations, camera centres and corner errors for the bottle series. |
| [`W_rational_poses.csv`](Python/analysis/inputs/W_rational_poses.csv) | Refitted camera poses and tag errors under Method A, also used by Method B for the bottle series. |
| [`W_tag_corners.csv`](Python/analysis/inputs/W_tag_corners.csv) | Measured pixels and signed reprojection errors for the four upright tags for the bottle series. |
| [`W_tag_map_mm.csv`](Python/analysis/inputs/W_tag_map_mm.csv) | Coordinates of the 16 tag corners in millimetres relative to tag 2 for the bottle series. |
| [`W_plane.json`](Python/analysis/inputs/W_plane.json) | Face plane coefficients, image pairs and depth residuals for the bottle series. |
| [`W_roi.csv`](Python/analysis/inputs/W_roi.csv) | Upper and lower boundaries of the speckled face in rectified pixels for the bottle series. |

### `Python/analysis/fields`

Each row identifies one patch by group, node and layer. It records displacement in mm, axial strain in percent and matching quality. A blank strain means too few valid neighbours for a local slope.

| Unloaded | Bottle series | Lens model |
| --- | --- | --- |
| [`Z_original.csv`](Python/analysis/fields/Z_original.csv) | [`W_original.csv`](Python/analysis/fields/W_original.csv) | Baseline 8K camera with three radial coefficients |
| [`Z_checker.csv`](Python/analysis/fields/Z_checker.csv) | [`W_checker.csv`](Python/analysis/fields/W_checker.csv) | A. Rational lens fitted to checkerboards |
| [`Z_plus.csv`](Python/analysis/fields/Z_plus.csv) | [`W_plus.csv`](Python/analysis/fields/W_plus.csv) | B. Method A with the additional unloaded-speckle correction |
| [`Z_poly.csv`](Python/analysis/fields/Z_poly.csv) | [`W_poly.csv`](Python/analysis/fields/W_poly.csv) | Alternative five-term polynomial fitted to checkerboards |
| [`Z_spline.csv`](Python/analysis/fields/Z_spline.csv) | [`W_spline.csv`](Python/analysis/fields/W_spline.csv) | Alternative spline fitted to checkerboard corners alone |

### `Python/analysis/results`

| File | Contents and use |
| --- | --- |
| [`cross_view.csv`](Python/analysis/results/cross_view.csv) | Unloaded G6/G7 strain RMS and pairwise differences between loaded fields and bend profiles for the three main methods. |
| [`paired_change.csv`](Python/analysis/results/paired_change.csv) | Change from A to B for each error measure, including the relative reduction. |
| [`fem_by_view.csv`](Python/analysis/results/fem_by_view.csv) | Measured and predicted midspan deflection, strain and profile errors for each method and view. |
| [`fem_pooled.csv`](Python/analysis/results/fem_pooled.csv) | Agreement between DIC and projected finite element predictions across all three loaded views. |
| [`profiles.csv`](Python/analysis/results/profiles.csv) | Paired strain and relative deflection values at each position, layer, method and view for the field plots. |

### `Python/validation/records`

| File | Contents and use |
| --- | --- |
| [`base_plane.json`](Python/validation/records/base_plane.json) | Reference plane of the baseplate inferred from tags 3 and 7, stored at the nominal tag scale. |
| [`caliper.json`](Python/validation/records/caliper.json) | Manual unloaded and loaded gap readings used on pages 11 and 19. |
| [`gap_reference.json`](Python/validation/records/gap_reference.json) | Archived optical clearances and their change, used to check the traced lower edge. |
| [`rectifier_reference.csv`](Python/validation/records/rectifier_reference.csv) | Archived MATLAB and OpenCV centre travel and relative bend for the three loaded views. |
| [`tracker_reference.csv`](Python/validation/records/tracker_reference.csv) | Matched displacement, bend and strain differences for five comparisons of the custom tracker with DICe. |
| [`zero_g1_custom.csv`](Python/validation/records/zero_g1_custom.csv) | Custom patch displacements between the first and last pairs of G1 frontal photographs. |
| [`zero_g1_DICe.txt`](Python/validation/records/zero_g1_DICe.txt) | Saved DICe solution for the same frontal repeat. |
| [`zero_g3_custom.csv`](Python/validation/records/zero_g3_custom.csv) | Custom patch displacements from the unloaded front to the unloaded right view. |
| [`zero_g3_DICe.txt`](Python/validation/records/zero_g3_DICe.txt) | Saved DICe solution for the same unloaded change in viewpoint. |
| [`water_front_DICe.txt`](Python/validation/records/water_front_DICe.txt) | Saved DICe displacements from W1 to the loaded frontal view W2. |
| [`water_left_DICe.txt`](Python/validation/records/water_left_DICe.txt) | Saved DICe displacements from W1 to the loaded left view W3. |
| [`water_right_DICe.txt`](Python/validation/records/water_right_DICe.txt) | Saved DICe displacements from W1 to the loaded right view W4. |

[Experiment and MATLAB files](https://github.com/Mengduo-Z/vision-3d-camera-calibration/tree/847ecd80cf21a98f2e7f59adf0527b0d315c6650) · [DIC and finite element analysis](https://github.com/wushuaixue-boop/vision-3d-camera-calibration/tree/1357f592fbeb2ee17fb4067958be4285c366ade6/dic_study_20261214/research). DICe comparisons use archived solver output.
