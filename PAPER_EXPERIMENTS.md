# Reproducing the feedrate experiments

Open MATLAB in the repository root, alongside `paperExperiment.m` and `NCCodes/`. Each command fits the recorded CNC setpoints, runs the selected optimizations, saves the numerical results, then reopens the saved file to produce the figures.

```matlab
paperExperiment("shuriken")
paperExperiment("bpillar-jerk")
paperExperiment("bpillar-tracking")
```

| Experiment | Runs | Figures |
|---|---|---|
| `shuriken` | Maximize the integral of squared feedrate and minimize machining time under identical kinematic limits on the F50 toolpath | 2–3. Toolpath colored by feedrate and feedrate versus commanded arclength |
| `bpillar-jerk` | Run the time-minimizing F120 optimization with axial velocity, acceleration and jerk limits and compare it with the recorded FAGOR interpolation | 5–6. Toolpaths colored by feedrate and axial velocity, acceleration and jerk versus time |
| `bpillar-tracking` | Run the F120 optimization twice, with an unlimited and a 0.200 mm per-axis tracking-error bound. Evaluate the quasi-static tracking and geometric contour errors for both solutions | 7–10. Axial time histories, spatial distribution of tracking error, and tracking versus contour error in space and along commanded arclength |

The generation stage targets MATLAB R2024a on Windows x64 with the repository's optimization, spline-fitting and geometry dependencies, including `OpenNURBSWrapper.mexw64`. It reads the recorded setpoints from `NCCodes/Shuriken_Conterror_100_F50.mat` and `NCCodes/_BPillar_Contour_ContError_100_F120_J2Km.mat`. The F120 file supplies the recorded FAGOR comparison. Plotting a saved result uses base MATLAB graphics. The journal renderers request the Latin Modern Roman font.

## Save once and replot

```matlab
file = paperExperiment("bpillar-tracking","generate");
S = load(file,"result");
limited = S.result.limited;
sqrt(mean(limited.contourError_mm.^2)) * 1000    % RMS contour error in micrometres

[~,figures] = paperExperiment("bpillar-tracking","plot");
```

Each experiment writes one `results.mat` and its PDF and EPS figures to `PaperResults/<experiment>/`. Generating again replaces that experiment's result file after all its runs succeed. Pass a third argument to keep multiple runs, for example `paperExperiment("shuriken","all",fullfile(pwd,"revision2"))`. Use the same directory when plotting. The Shuriken exports reproduce the numerical plots. The manuscript's manually added A–D corner labels are absent from the supplied plotting scripts.

## Interpreting the results

The MAT file contains a structure named `result`. The top-level fields record the input filename, MATLAB release, fitted path, achieved fit residual, 0.005 mm fit tolerance, path length, interpolation period and kinematic limits. Run fields are `linear` and `minimumTime` for Shuriken, `fagor` and `optimized` for the jerk comparison, and `unlimited` and `limited` for the tracking comparison.

- **Shuriken objectives.** Both optimizations use the same fitted path and constraints. Each run reports the physical integrals of squared feedrate over arclength (`integralQ_mm3_s2`) and reciprocal feedrate over arclength (`integratedTime_s`). The latter is the continuous traversal time. The manuscript's setpoint-count convention gives `duration_s = numel(time_s)*dt_s`. The first sample is plotted at zero and the last at `duration_s - dt_s`.
- **B-pillar jerk comparison.** The optimization uses analytic derivatives. Optimized kinematics are evaluated from the path and squared-feedrate splines. For FAGOR the time panels use finite differences of the trimmed recorded positions. The path colors use distance traveled in the preceding interpolation period, as in the journal figure.
- **B-pillar tracking and contour errors.** The constraint acts on each axis separately. For each 4 ms command, the signed quasi-static estimate is `trackingXY_mm = velocity.*av + acceleration.*aa + jerk.*aj`. The predicted tool position is `xy_mm + trackingXY_mm`. Its shortest Euclidean distance to the fitted reference path gives `contourError_mm`. The reference is represented by a polyline through 400,001 uniformly spaced spline parameters plus all distinct knots. The closest points are saved in `projectedXY_mm`. Both error curves use the same sample's commanded `arclength_mm`.
- **Sampling.** The interpolation period is 0.004 s (250 Hz). Every command is retained. The earlier figure workflow retained every 300th command from a 0.00001 s replay, giving 0.003 s between retained queries. Direct 4 ms interpolation changes the evaluation times and can change narrow features. The geometric reference is sampled independently of this choice.

XY and axial arrays have one row per setpoint, with X in column 1 and Y in column 2. Field suffixes give the units. Each optimized run also contains the piecewise squared-feedrate splines and their active arclength intervals, the segmentation intervals, collocation counts, solver iterations, objective evaluations and stage timings.
