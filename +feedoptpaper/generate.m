function data = generate(root,experiment)
%GENERATE Fit the input geometry once for all cases in a comparison.
if experiment == "shuriken"
    inputName = 'Shuriken_Conterror_100_F50.mat';
    feed = 50e3/60; acceleration = 58840; jerk = 1e5;
else
    inputName = '_BPillar_Contour_ContError_100_F120_J2Km.mat';
    feed = 120e3/60; acceleration = 60000; jerk = 2e6;
end
source = load(fullfile(root,'NCCodes',inputName),'M');
dt = 0.004;
tolFit = 0.005;
xy = source.M(:,1:2);
[fit,~,history] = SpapsFitPointwiseTolAdaptive([xy,zeros(size(xy,1),1)],tolFit);
curve = nrbmak(fit.coefs,fit.knots);
wrapper = GetONWrapperPath();
geometry = InitializeONWFromNRBMAK(curve,wrapper);
arc = FeedrateCorrectionCheb(curve,wrapper);
internal = InterpolatorInternalSettingsDense();
internal.FeedrateCurveDegree = 3;
internal.PPUL = 4;
internal.EvalPointsPerControlPoint = 4;
internal.MaxControlPoints = Inf;
internal.CurvatureTolerance = 1e-12;
unitAxes = ones(1,3);
k = KinematicSettings(feed,feed*unitAxes,acceleration*unitAxes,jerk*unitAxes);
k.VXConveyor = 0;
k.FMin = 10/60;
data = struct('schemaVersion',1,'experiment',experiment,'inputFile',inputName, ...
    'matlabRelease',version('-release'),'dt_s',dt,'fittedPath',fit, ...
    'fitTolerance_mm',tolFit,'maxFitResidual_mm',history.maxDist(end), ...
    'pathLength_mm',arc.TotalLength,'feedLimit_mm_s',feed, ...
    'axisAccelerationLimit_mm_s2',acceleration,'axisJerkLimit_mm_s3',jerk);

if experiment == "bpillar-tracking"
    av = [0 0]; aa = [4.1863e-6 5.1471e-6]; aj = [7.1987e-8 1.1373e-7];
    data.gains = struct('velocity_s',av,'acceleration_s2',aa,'jerk_s3',aj);
    % Reference density is independent of the time grid of the queries.
    u = unique([linspace(fit.knots(1),fit.knots(end),400001),fit.knots(:).']);
    reference = fnval(fit,u).';
    data.referenceXY_mm = reference(:,1:2);
    data.unlimited = trackingRun(Inf);
    data.limited = trackingRun(0.200);
    fprintf('Tracking limit       Setpoints    Time [s]    RMS tracking [mm]    RMS contour [mm]\n')
    for field = ["unlimited","limited"]
        run = data.(field);
        fprintf('%12g %14d %11.3f %20.6f %19.6f\n',run.trackingLimit_mm, ...
            numel(run.time_s),run.duration_s,run.rmsTracking_mm,run.rmsContour_mm);
    end
else
    dynamic = DynamicSettings(0,[0 0],[0 0],[0 0]);
    distance = ComputeMaximalDecelerationDistance(k.VMax,k.AMax,k.JMax);
    if experiment == "shuriken"
        data.linear = solveCase(geometry,arc,internal,k,dynamic,distance,'q_max',false,dt);
        data.minimumTime = solveCase(geometry,arc,internal,k,dynamic,distance,'t_min',false,dt);
        data.timeReduction_pct = 100*(1-data.minimumTime.duration_s/data.linear.duration_s);
        fprintf('Objective     Integral q ds [mm^3/s^2]    Integral ds/F [s]    Setpoint time [s]\n')
        for field = ["linear","minimumTime"]
            run = data.(field);
            fprintf('%-10s %26.5f %20.6f %20.3f\n',run.objective, ...
                run.integralQ_mm3_s2,run.integratedTime_s,run.duration_s);
        end
        fprintf('Machining-time reduction from direct minimization: %.2f%%\n',data.timeReduction_pct);
    else
        data.optimized = solveCase(geometry,arc,internal,k,dynamic,distance,'t_min',false,dt);
        [pos,~,~,~] = FagorDataPreprocess(source.M,dt);
        % The journal time-series panels differentiate the trimmed positions.
        [vel,acc,jrk] = GetCentralDifferences(pos.',dt);
        % The published color map uses backward position increments.
        data.fagor = struct('xy_mm',pos,'time_s',(0:size(pos,1)-1)'*dt, ...
            'feed_mm_s',[0;vecnorm(diff(pos,1,1),2,2)/dt], ...
            'velocity_mm_s',vel.','acceleration_mm_s2',acc.','jerk_mm_s3',jrk.', ...
            'duration_s',size(pos,1)*dt);
        data.timeReduction_pct = 100*(1-data.optimized.duration_s/data.fagor.duration_s);
        fprintf('FAGOR %.3f s, optimized %.3f s, reduction %.2f%%\n', ...
            data.fagor.duration_s,data.optimized.duration_s,data.timeReduction_pct);
    end
end

    function run = trackingRun(limit)
        dynamicTracking = DynamicSettings(limit,av,aa,aj);
        rampDistance = TrackingComputeMaximalAccDecDistance(k.VMax,k.AMax,k.JMax,av,aa,aj,limit);
        run = solveCase(geometry,arc,internal,k,dynamicTracking,rampDistance,'t_min',true,dt);
        run.trackingLimit_mm = limit;
        run.trackingXY_mm = run.velocity_mm_s.*av + run.acceleration_mm_s2.*aa + run.jerk_mm_s3.*aj;
        run.trackingNorm_mm = vecnorm(run.trackingXY_mm,2,2);
        run.predictedXY_mm = run.xy_mm + run.trackingXY_mm;
        [run.projectedXY_mm,run.contourError_mm] = ClosestPointPolylineToPolyline( ...
            reference(:,1:2),run.predictedXY_mm);
        assert(isequal(size(run.contourError_mm),size(run.time_s)) && ...
            all(isfinite(run.contourError_mm)) && all(run.contourError_mm>=0), ...
            'Expected one finite contour distance per interpolator setpoint.');
        run.rmsTracking_mm = sqrt(mean(run.trackingNorm_mm.^2));
        run.rmsContour_mm = sqrt(mean(run.contourError_mm.^2));
    end
end
