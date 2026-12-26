# metro-cpp

**Geometric calibration of a non-orthogonal laser tracker in C++17.** Estimate five instrument errors from noisy azimuth, elevation and range readings, then check the 3D position error on a separate grid of targets.

The example uses synthetic observations. It runs offline once the dependencies are installed. All distances in the model are in millimetres and all angles are in radians.

## Quick start

On Ubuntu 24.04, install the compiler, [Eigen](https://eigen.tuxfamily.org/) and [Ceres Solver](https://ceres-solver.org/), then build the calibration example and its tests.

~~~sh
sudo apt update
sudo apt install git build-essential cmake ninja-build libeigen3-dev libceres-dev
git clone https://github.com/le613/metro-cpp.git
cd metro-cpp
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_ENV_TEST=OFF
cmake --build build --parallel 2
./build/02_non_ortho_calib/non_ortho_calib
(cd build && ctest --output-on-failure)
~~~

The default full build also includes the [environment check](01_env_test/main.cpp). To run it, install `libopencv-dev`, configure with `-DBUILD_ENV_TEST=ON`, rebuild and run `./build/01_env_test/env_test`. The calibration target has no OpenCV dependency.

## What changes after calibration?

The example fits **36 targets** and evaluates a separate set of **36 held-out targets**. It uses the same noisy readings for the before and after comparison within each set. Position RMSE is the root mean of squared 3D Euclidean distances to the exact reference points.

| Synthetic targets | RMSE before | RMSE after | Max before | Max after |
| :--- | ---: | ---: | ---: | ---: |
| Calibration | 780.72 µm | 36.91 µm | 1,436.44 µm | 81.93 µm |
| Held out | 645.40 µm | 41.74 µm | 1,081.73 µm | 76.18 µm |

Reference run on Ubuntu 24.04 with GCC 13.3, Eigen 3.4.0 and Ceres 2.2.0. The seeds are fixed, but different standard libraries can generate different normal samples.

**Scope.** Both sets use the same mathematical model and instrument parameters. The held-out experiment checks interpolation at different target positions with fresh noise. It cannot establish real instrument accuracy, robustness to model mismatch or dynamic tracking performance.

## Reproduce the experiment

[The simulator](02_non_ortho_calib/simulation.h) takes the Cartesian product of the angles and ranges in each row. It first computes exact reference coordinates, then adds independent Gaussian noise to the readings with standard deviations of 1.5 arcsec on each angle and 8 µm on range.

| Set | Azimuth (degrees) | Elevation (degrees) | Range (m) | Seed |
| :--- | :--- | :--- | :--- | ---: |
| Calibration | 0, 60, 120, 180, 240, 300 | −25, 10, 45 | 2, 6 | 42 |
| Held out | 30, 90, 150, 210, 270, 330 | −15, 0, 30 | 3, 5 | 43 |

### Geometry

For azimuth $a$, elevation $h$ and measured range $r$, the [forward model](02_non_ortho_calib/calibration.cpp) maps the beam into the instrument frame. The rotations are right-handed and act on column vectors. Positive elevation points the beam upward.

$$
\mathbf{p} = R_z(a) R_x(\alpha)
\left[
e\,\mathbf{e}_x +
R_y\bigl(-(h+\delta_h)\bigr)\, R_z(\beta)\,(r+\delta_r)\,\mathbf{e}_x
\right]
$$

Here $\mathbf{e}_x$ is the unit vector along the local x-axis. The simulation uses the following illustrative corrections.

| Parameter | Meaning | Simulated value |
| :--- | :--- | ---: |
| $\alpha$ | Horizontal axis tilt | +35 arcsec |
| $\beta$ | Beam collimation angle | −22 arcsec |
| $e$ | Axis offset along local x | +180 µm |
| $\delta_h$ | Elevation zero correction | +18 arcsec |
| $\delta_r$ | Range zero correction | −120 µm |

### Estimation

Starting from zero corrections, Ceres minimizes the unweighted sum of squared Cartesian residuals over the calibration targets. The solver uses automatic differentiation, Levenberg–Marquardt steps and dense QR. It never receives the simulated parameter values or the held-out targets.

The program also reports the condition number of the scaled Jacobian at the initial guess. It estimates derivatives by central differences, scales angular columns by $10^{-4}$ rad and length columns by 0.1 mm, then takes the ratio of the largest to smallest singular value. This diagnostic depends on the chosen scales and describes local sensitivity.

## Checks

| CTest | What it checks |
| :--- | :--- |
| [`geometry`](02_non_ortho_calib/model_test.cpp) | Axis directions, correction signs and agreement with a separate rotation-matrix implementation |
| [`noiseless`](02_non_ortho_calib/calibration_test.cpp) | Disjoint grids, recovery of all five parameters and position error without noise |
| [`held_out`](02_non_ortho_calib/calibration_test.cpp) | For each of 20 seed pairs, held-out RMSE falls below one quarter of its starting value and the maximum error does not increase |
| [`invalid_input`](02_non_ortho_calib/calibration_test.cpp) | Rejection of empty, rank-deficient and non-finite calibration sets |

The thresholds are regression checks for this synthetic example. To explore another geometry, edit the grids or noise settings in [simulation.h](02_non_ortho_calib/simulation.h), rebuild and compare the two error reports.

## License

[MIT](LICENSE) © 2026 le613. Eigen, Ceres Solver and OpenCV are external dependencies with their own licenses.
