# Offline nonlinear feedrate optimization for CNC toolpaths

This repository accompanies *Offline Nonlinear Feedrate Optimization with Analytic Derivatives and Machine-Dynamic Constraints*. It provides the MATLAB implementation and three experiments for studying how the choice of objective and the machine-axis constraints affect feedrate, machining time, and predicted contour accuracy.

The examples start from planar position setpoints recorded from the FAGOR Virtual CNC. The code fits a spline to the setpoints and represents squared feedrate, $q(s)=\dot{s}^{2}$, as a cubic B-spline in toolpath arclength $s$. It optimizes the spline coefficients subject to the programmed feedrate and the axial velocity, acceleration, and jerk limits. An optional constraint bounds the predicted quasi-static tracking error on each axis. For long paths, the solver optimizes initial segments and then joins their profiles by solving shorter connection problems.

## Reproduce the figures from stored results

Open MATLAB with the repository root as the current folder. Run any of the following commands independently. The `"plot"` action loads the stored numerical results, opens the figures, and exports them as PDF and EPS alongside the corresponding MAT file. It uses base MATLAB graphics and skips fitting and optimization.

```matlab
paperExperiment("shuriken","plot")           % Figures 2–3
paperExperiment("bpillar-jerk","plot")       % Figures 5–6
paperExperiment("bpillar-tracking","plot")   % Figures 7–10
```

| Experiment | Comparison | Figures |
|---|---|---|
| `shuriken` | Maximize the integral of squared feedrate or minimize machining time on the same fitted Shuriken path, with identical kinematic limits. | **2** Toolpaths colored by feedrate. **3** Feedrate versus commanded arclength. |
| `bpillar-jerk` | Compare the optimized B-pillar profile with the stored FAGOR interpolation at a programmed feedrate of 120 m/min. Both profiles are evaluated on a 4 ms time grid. | **5** Toolpaths colored by feedrate. **6** Axial velocity, acceleration, and jerk versus time. |
| `bpillar-tracking` | Compare the F120 B-pillar solutions with an unlimited and a 0.200 mm per-axis tracking-error bound. Evaluate the predicted contour error for both solutions. | **7** Axial time histories. **8** Spatial distribution of tracking error. **9–10** Tracking magnitude and contour error for the 0.200 mm case, shown on the path and versus commanded arclength. |

The Shuriken plots reproduce the numerical profiles. The manuscript’s A–D corner labels were added separately. Details of the figure inputs and sampling conventions are in the [experiment guide](PAPER_EXPERIMENTS.md).

## Rerun the optimizations

For numerical reruns, use MATLAB R2024a on 64-bit Windows with **Optimization Toolbox** (`fmincon`) and **Curve Fitting Toolbox** (spline fitting, evaluation, and differentiation). The repository includes the NURBS routines, quadrature routines, and Windows geometry binary `OpenNURBSWrapper.mexw64`. The experiment entry point sets up the MATLAB path for the duration of a run. The recorded FAGOR setpoints are supplied in [NCCodes/](NCCodes/).
During brief testing on MATLAB R2025b optimization stalled for the tested settings on B-pillar jerk and B-pillar jerk+tracking tasks. Raising the F_min value from 10 mm/min to 20 mm/min fixed the issue and almost the same results were obtained (final machining time within 8ms of reported values). The exact cause of this inconsistent behavior is unknown at the time of writing. 

The following commands fit the input paths, solve the optimizations, save the numerical data, and regenerate the figures. They write to `MyResults/`, leaving the stored reference data in `PaperResults/` available for comparison.

```matlab
out = fullfile(pwd,"MyResults");
paperExperiment("shuriken","all",out)
paperExperiment("bpillar-jerk","all",out)
paperExperiment("bpillar-tracking","all",out)
```

To generate data now and plot it later, use the same output directory in both calls:

```matlab
out = fullfile(pwd,"MyResults");
file = paperExperiment("bpillar-tracking","generate",out);
% Later, from the repository root
paperExperiment("bpillar-tracking","plot",fullfile(pwd,"MyResults"))
```

Each experiment writes `<output directory>/<experiment>/results.mat`. Omitting the action selects `"all"`. Omitting the output directory selects `PaperResults/`, so a successful generation there replaces that experiment’s reference MAT file.

## Inspect the numerical profiles

Each MAT file contains a structure named `result`. The paired runs are stored as `linear` and `minimumTime` for Shuriken, `fagor` and `optimized` for the B-pillar jerk comparison, and `unlimited` and `limited` for the B-pillar tracking comparison. For example, to compare the Shuriken objectives directly:

```matlab
S = load(fullfile("PaperResults","shuriken","results.mat"),"result");
r = S.result;
objective = ["Maximize integral of q"; "Minimize machining time"];
integralQ_mm3_s2 = [r.linear.integralQ_mm3_s2; r.minimumTime.integralQ_mm3_s2];
machiningTime_s = [r.linear.duration_s; r.minimumTime.duration_s];
table(objective,integralQ_mm3_s2,machiningTime_s)
```

Each optimized run stores time, commanded arclength, XY position, feedrate, and axial velocity, acceleration, and jerk. The arrays have one row per 4 ms setpoint. Field names give the units. The paper reports machining time as the number of setpoints multiplied by the interpolation period (`duration_s`). The continuous traversal time obtained by integrating reciprocal feedrate along the path is also available (`integratedTime_s`).

For the tracking experiment, `trackingXY_mm` contains the signed X and Y tracking errors and `trackingNorm_mm` their Euclidean magnitude. At each 4 ms setpoint, the code adds the signed error to the commanded position and computes the distance from that predicted position to the fitted toolpath. The reference path is sampled independently on a dense spatial polyline. The result is stored in `contourError_mm`. Both errors can therefore be compared at the same commanded arclength.

The repository includes the folder `PaperFigures`. This folder includer pre-generated .pdf version of the respective figures. In the case of the `shuriken` toolpath, the version of the figures with letters marking the shallow corners is provided.

## Code entry points

| Location | Purpose |
|---|---|
| [paperExperiment.m](paperExperiment.m) | Run, save, or plot a paper experiment. |
| [Experiment settings](+feedoptpaper/generate.m) | Input files, fit tolerance, kinematic limits, objectives, and tracking-model coefficients used for the comparisons. |
| [Shuriken objective script](MainScripts/High_DataFig_Shuriken_ObjectiveFunctionEffect.m) | Follow the objective-function experiment step by step in MATLAB. |
| [B-pillar jerk script](MainScripts/High_DataFig_BPillarJerkOnly.m) | Inspect the kinematic optimization, initial segments, and connection profiles. |
| [B-pillar tracking script](MainScripts/High_DataFig_BPillarTrackingConstraintWithJerk.m) | Inspect the tracking constraint, machine-specific coefficients, and time-domain evaluation. |
| [SegmentedProfiling/](SegmentedProfiling/), [NLOptimization/](NLOptimization/), [TimeDomain/](TimeDomain/) | Segment construction and joining, nonlinear objectives and constraints, and reconstruction of motion in time. |

To adapt an example, start with the corresponding main script. The bundled MAT inputs use the first two columns of `M` for X and Y position in millimetres. For another machine, set the programmed feedrate and axial limits and, when using the tracking constraint, supply the velocity, acceleration, and jerk coefficients for that machine and controller configuration.

## Citation

If you use the method or these experiments, please cite the accompanying paper and identify the repository release or commit used for your results.

Petr Petráček, Xavier Beudaert, Jan Uhlíř, and Matěj Sulitka. *Offline Nonlinear Feedrate Optimization with Analytic Derivatives and Machine-Dynamic Constraints*.

## License and third-party components

The bundled packages retain their respective licenses and author notices. The NURBS toolbox, openNURBS wrapper and MATLAB interface, arclength approximation, and quadrature routines are under [Toolboxes/](Toolboxes/). Individual source files can carry their own notices, including the knot-removal routine from GNU Octave NURBS.

## Software credit

The original MATLAB implementation and the native openNURBSWrapper were written by Petr Petráček.

## Funding

This research received funding from the European Union’s Horizon Europe programme under the LaserWay project (grant agreement No. 101138739).


<!-- Release editor:  Add the publication details and DOI to the citation when available. -->
