%% This script attempts to load NC code, fit the FAGOR setpoints using 
% a spline then find the time-optimal feedrate profile under the velocity,
% acceleration, jerk and axial tracking error constraint defined 
% as |a*v+b*a+c*j|<epsilon_tracking 
clear

%% Specify the feedrate profile to optimize against
name =  '_BPillar_Contour_ContError_100_F120_J2Km'; 
scriptDir = fileparts(mfilename('fullpath'));
load(fullfile(scriptDir, '..', 'NCCodes', [name '.mat']));

global nl_iters nl_obj_evals num_nl_eval_constraints num_lin_eval_constraints
nl_iters = 0;
nl_obj_evals = 0;
num_nl_eval_constraints = 0;
num_lin_eval_constraints = 0;

%% Fit the interpolated path as a spline 

M_pos = M(:,1:2);
Samples = [M_pos, zeros(size(M_pos,1),1)]; % Fitting expects 3D points, set Z-axis coordinate to zero

% Remove the initial samples corresponding to zero feedrate 
Ts_original = 4*1e-3;
[M_pos, ~, ~, ~] = FagorDataPreprocess(M,Ts_original);


tol_fit = 5*1e-3; % Tolerance used for fitting a spline to the FAGOR setpoint path
% Fit a spline to the CNC interpolator's setpoints
spmak_toolpath = SpapsFitPointwiseTolAdaptive(Samples, tol_fit);
coefs = spmak_toolpath.coefs;
knots = spmak_toolpath.knots;

% Plot the FAGOR setpoints against the fitted spline toolpath
x_plot = linspace(0,1,1000000);
y_plot = fnval(spmak_toolpath, x_plot);

figure;
hold on
axis equal
grid on
title('FAGOR interpolated vs. spline fit')
plot(Samples(:,1),Samples(:,2));
plot(y_plot(1,:),y_plot(2,:));
legend({'Sampled', 'SplineFit'})

%% Convert the spaps result to NRBMAK and convert to an OpenNurbs representation
nrbmakCurve = nrbmak(coefs,knots);
dir = GetONWrapperPath();
nurbsCurve = InitializeONWFromNRBMAK(nrbmakCurve, dir);

%% Settings

% Internal interpolation settings
internalSettings = InterpolatorInternalSettingsDense();
internalSettings.FeedrateCurveDegree = 3; % Do not change - larger degree leads to oscillations of feedrate profile
internalSettings.PPUL = 4; % Number of collocation points (knot points) per unit length [mm] (Points Per Unit Length). Values > 4 may further reduce constraint violation of time profile at the cost of increased computation time
internalSettings.EvalPointsPerControlPoint = 4; % One evaluation point per spline basis support leads to underdetermined system
internalSettings.MaxControlPoints = Inf;
internalSettings.CurvatureTolerance = 10^(-12);

% Parametrization between spline's natural parameter and its arclength
tStart = tic;
feedCorrectionValues = FeedrateCorrectionCheb(nrbmakCurve,dir);
tEnd = toc(tStart);
fprintf("Feedrate correction took: %3.3f seconds.\n", tEnd);

%% Kinematic settings
% Original
% --- (Fcmd = 120m/min, Acc = 60m/s^2, Jerk = 2000 m/s^3)
FCmd       = 120*1000/60;                        % Commanded feedrate [mm/s]
MaxAxVelo  = FCmd.*[1, 1, 1];                    % Axial velocity limits [x y z] [mm/s]
MaxAxAccel = 60.0.*[10^3, 10^3, 10^3];           % Axial acceleration limits [x y z] [mm/s^2]
MaxAxJerk  = 2000.*[1*10^3, 1*10^3, 1*10^3];     % Axial jerk limits [x y z] [mm/s^3]
VXConveyor = 0*1000/60;                          % Velocity of the conveyor in the X-axis (zero corresponds to stationary conveyor)                

kinematicSettings = KinematicSettings(FCmd, MaxAxVelo, MaxAxAccel, MaxAxJerk);
kinematicSettings.VXConveyor = VXConveyor;
kinematicSettings.FMin = (10)*(1/60);            % Feedrate value used for the initial segment NL optimization inital constant-feedrate profile [mm/s] 

%% Dynamic settings
% Define the limit for the quasi-static axial tracking error and the coefficients
% The model takes the form |a*v+b*a+c*j|<epsilon_tracking

% Axial tracking error model with FFW ON 
epsilon_tracking = Inf; %0.200; % Units: [mm]
alpha_v = [0,  0]; % Velocity coefficient, Units: [s]
alpha_a = [4.1863e-6,    5.1471e-6]; % Acceleration coefficient, Units: [s^2]
alpha_j = [7.1987e-8,    1.1373e-7]; % Jerk coefficient, Units: [s^3]

dynamicSettings = DynamicSettings(epsilon_tracking, alpha_v, alpha_a, alpha_j);

%% Define the segmentation by length

LTotal = feedCorrectionValues.TotalLength;
LAccDec = TrackingComputeMaximalAccDecDistance(MaxAxVelo,MaxAxAccel,MaxAxJerk, alpha_v, alpha_a, alpha_j, epsilon_tracking); 

evalPntsPerUnitLength = (internalSettings.PPUL*internalSettings.EvalPointsPerControlPoint);
nominalEvalPnts = 1e4;
LSeg = max(LAccDec, nominalEvalPnts/evalPntsPerUnitLength);

[SegmentBoundaries,NSegments] = GetSegmentBoundaries(LTotal,LSeg,0,0);

InitialSegments = {};

%% Initialize toolpath segments prerequisites
tStart = tic;
for i_seg = 1 : NSegments
    fprintf("Segment %d  START *****************************\n", i_seg);
    LStart  = SegmentBoundaries(i_seg,1);
    LEnd    = SegmentBoundaries(i_seg,2);

    if(i_seg< NSegments)
        LStartNext = SegmentBoundaries(i_seg+1,1);
    else
        % Last segment ends at the very end
        LStartNext = SegmentBoundaries(i_seg,2);
    end

    %% Define the boundary conditions
    if(i_seg > 1 && i_seg < NSegments)
        % Both segments are strictly in the interior of the toolpath curve
        % We must fix position, first, AND second derivative
        % to ensure C2 continuity between adjacent segments 
        % at endpoints of the inner segments 
        % Otherwise, it might not be possible to create initial profiles
        % for the connecting segments without introducing knots of
        % multiplicity larger than 1 in the connecting segment knot
        % vectors. This, in turn, could lead to discontinuities in
        % acceleration and jerk of the feedrate profiles.
        CtrlStart   = [1;1;1].*kinematicSettings.FMin^2;
        CtrlEnd     = [1;1;1].*kinematicSettings.FMin^2;
    else
        if(NSegments == 1)
            % Toolpath represented by a single segment
            % Constraining the second derivative at endpoints
            % leads to overly conservative feedrate profile in the
            % neighborhood of these points
            CtrlStart   = [1;1].*kinematicSettings.FMin^2;
            CtrlEnd     = [1;1].*kinematicSettings.FMin^2;
        else
            if(i_seg == 1)
                % Starting point of the toolpath
                CtrlStart   = [1;1].*kinematicSettings.FMin^2;
                CtrlEnd     = [1;1;1].*kinematicSettings.FMin^2;
            end

            if(i_seg == NSegments)
                % End point of the toolpath
                CtrlStart   = [1;1;1].*kinematicSettings.FMin^2;
                CtrlEnd     = [1;1].*kinematicSettings.FMin^2;
            end
        end
    end

    % Create the segment
    InitialSegments{i_seg} = ProfileSegmentNL(nurbsCurve, ...
                                            feedCorrectionValues, ...
                                            internalSettings, ...
                                            kinematicSettings, ...
                                            dynamicSettings, ...
                                            LStart, ...
                                            LEnd,...
                                            CtrlStart, ...
                                            CtrlEnd);
    
    InitialSegments{i_seg}.ComputeKnotAndEvalPoints();
    InitialSegments{i_seg}.ComputePrerequisites();
end
tEnd = toc(tStart);
fprintf("Total setup time of initial segments: %4.3f minutes.\n", tEnd/60);

%% Compute the NL feedrate profiles on initial segments
tStart = tic;
for i_seg = 1 : NSegments
    
    % Solve the NL version of the tracking error optimization with 
    % a near zero starting point 
    InitialSegments{i_seg}.SolveNLPWithJerkAndSquaredConstraintJerkError('zero');  
end
tInitial = toc(tStart);

fprintf("Total optimization time of initia segments: %4.3f minutes.\n", tInitial/60);

%% Find the point of local minima on initial NL solutions

% Optional limits on the minimal depth of the local minima and the minimal
% distance of selected minima from the endpoints
minSquareProminence = 0; 
endpointOffset = 0;

cellExtrema = {};
for i_seg = 1:(NSegments)

    segment = InitialSegments{i_seg};
    
    kntVec = segment.KnotVectorL;
    ctrlPnts = segment.CtrlPnts_NL;
    
    cellExtrema{i_seg, 1} = GetFeedrateProfileLocalMinimaAndMaxima(...
        kntVec, ctrlPnts,...
        minSquareProminence, ...
        kinematicSettings.FCmd, ...
        endpointOffset);
end

%% Find connection points
connectionPoints = [];

for i = 1 : (NSegments-1)
    
    segmentFirst = InitialSegments{i};
    segmentSecond = InitialSegments{i+1};

    extremaFirst = cellExtrema{i};
    extremaSecond = cellExtrema{i+1};
    
    connFirstPlateau = [];
    if ~isempty(extremaFirst.sOffsetIntervals)
        connFirstPlateau = extremaFirst.sOffsetIntervals(end,2);
    end

    if ~isempty(extremaFirst.minS)
        connFirst = extremaFirst.minS(end);
    else
        if ~isempty(extremaFirst.maxS)
            warning("No minima found in segment profile: %d " + ...
            "Setting connection point at last local maximum.\n", i);
            connFirst = extremaFirst.maxS(end);
        else
            warning("No minima or maxima found in segment profile: %d " + ...
            "Setting connection point at middle of segment.\n", i);
            KntVec = segmentFirst.KnotVectorL;
            connFirst = (KntVec(1)+KntVec(end))/2;
        end
    end
    if ~isempty(connFirstPlateau)
        connFirst = max(connFirst, connFirstPlateau);
    end

    connSecondPlateau = [];
    if ~isempty(extremaSecond.sOffsetIntervals)
        connSecondPlateau = extremaSecond.sOffsetIntervals(1,1);
    end

    if ~isempty(extremaSecond.minS)
        connSecond = extremaSecond.minS(1);
    else
        if ~isempty(extremaSecond.maxS)
            warning("No minima found in segment profile: %d " + ...
            "Setting connection point at first local maximum.\n", i+1);
            connSecond = extremaSecond.maxS(1);
        else
            warning("No minima found in segment profile: %d. " + ...
                "Setting connection point at middle of segment.\n", i+1)
            KntVec = segmentSecond.KnotVectorL;
            connSecond = (KntVec(1)+KntVec(end))/2;
        end
    end
    if ~isempty(connSecondPlateau)
        
        connSecond = min(connSecond, connSecondPlateau);
    end

    connectionPoints(i,:) = [connFirst, connSecond];
end


%% Check if some segments should be skipped altogether
% These are all the segments for which connection points from the left 
% and connection points from the right are equal
linearizedConnPoints = reshape(transpose(connectionPoints), 2*(NSegments-1), 1);

keepInitialSegment = true(1, NSegments);

tol = 1e-4;   % Units: [mm], or choose a tolerance consistent with your geometry

for i = 2:NSegments-1

    connectionFromLeft = connectionPoints(i-1,2);
    connectionToRight  = connectionPoints(i,1);

    %fprintf('%.5f\n', abs(connectionFromLeft - connectionToRight));
    if abs(connectionFromLeft - connectionToRight) <= tol
    
    keepInitialSegment(i) = false;

    elseif connectionFromLeft > connectionToRight
    
        error("Connection segments overlap on initial segment %d.", i);
    end
end

%% Plot results with connection points
lnWidth = 4;
fntSize = 23;
mrkSize = 20;

figure;
hold on
grid on
set(gca, "LineWidth", lnWidth);
set(gca, "FontSize", fntSize);
title('Initial segment feedrate profiles and connection points')

for i = 1 : NSegments
    
    segment = InitialSegments{i};
    kntVec = segment.KnotVectorL;
    ctrlPnts = segment.CtrlPnts_NL;

    % Plot squared feedrate curve
    x = linspace(kntVec(1), kntVec(end), 1e3);    
    sp = spmak(kntVec(:)', ctrlPnts(:)');
    y = fnval(sp,x);
    c1 = plot(x,sqrt(y),'b', 'LineWidth', lnWidth);
    
    % Plot curve endpoints
    c2 = plot([x(1),x(end)],sqrt(fnval(sp,[x(1),x(end)])), 'vb', 'MarkerSize',mrkSize, 'LineWidth', lnWidth);
    
    % Plot curve connection points
    c3 = [];
    if ~isempty(connectionPoints)
        x_conn = [];
        if (i == 1)
            x_conn = connectionPoints(1,1);
        end
    
        if(i == NSegments)
            x_conn = [x_conn, connectionPoints(end,2)];
        end
    
        if(i > 1 && i < NSegments)
            x_conn = [connectionPoints(i-1,2), connectionPoints(i,1)];
        end
    
        y_conn = fnval(sp, x_conn);
        c3 = plot(x_conn,sqrt(y_conn), 'ro', 'MarkerSize',mrkSize, 'LineWidth', lnWidth);
    end
end
legend([c1,c2,c3], {'Segment profiles', 'Segment endpoints', 'Segment connection points'})
xlabel('Arclength [mm]');
ylabel('Feedrate [mm/s]');
hold off

%% Create initial points for NL optimization of connection segments

% Set to true to plot the connection splines and verify C2 continuity 
% at the points where the initial segments join
verifyConnections  = false;

connectionSplines = cell(NSegments-1,2);
connectionEvalPnts= cell(NSegments-1,2);

for i = 1 : (NSegments-1)

    segment1 = InitialSegments{i};
    segment2 = InitialSegments{i+1};

    Conn1 = connectionPoints(i,1);
    Conn2 = connectionPoints(i,2);

    K1 = segment1.KnotVectorL;
    C1 = segment1.CtrlPnts_NL;

    K2 = segment2.KnotVectorL;
    C2 = segment2.CtrlPnts_NL;

    [C_new,K_new] = StitchSegmentsWithCommonPoint(C1, K1, C2, K2, Conn1, Conn2);
    
    connectionSplines{i,1} = K_new;
    connectionSplines{i,2} = C_new;

    % Get Eval points 
    eval1 = segment1.EvalPntsL(segment1.EvalPntsL > Conn1);
    eval2 = segment2.EvalPntsL(segment2.EvalPntsL < Conn2);

    connectionEvalPnts{i} = unique([eval1,eval2]);

    if verifyConnections
        % Test C2 continuity and plot both sides along with the connection
        % spline
        tau = K1(end);
        sp_first = spmak(transpose(K1(:)), transpose(C1(:)));
        sp_second = spmak(transpose(K2(:)), transpose(C2(:)));
        sp_new = spmak(transpose(K_new(:)), transpose(C_new(:)));
    
        sp_first_d1 = fnder(sp_first,1);
        sp_first_d2 = fnder(sp_first,2);
    
        sp_second_d1 = fnder(sp_second,1);
        sp_second_d2 = fnder(sp_second,2);
    
        sp_new_d1 = fnder(sp_new,1);
        sp_new_d2 = fnder(sp_new,2);
    
        first_val = fnval(sp_first,tau);
        first_d1 = fnval(sp_first_d1, tau);
        first_d2 = fnval(sp_first_d2, tau);
    
        second_val = fnval(sp_second, tau);
        second_d1 = fnval(sp_second_d1, tau);
        second_d2 = fnval(sp_second_d2, tau);
    
        new_val = fnval(sp_new, tau);
        new_d1 = fnval(sp_new_d1, tau);
        new_d2 = fnval(sp_new_d2, tau);
    
        vals = [first_val, second_val, new_val];
        ders1 = [first_d1, second_d1, new_d1];
        ders2 = [first_d2, second_d2, new_d2];
    
        fprintf('Connection: %d Norm vals: %f\n Norm ders: %f, Norm ders2: %f\n', ...
            i, norm(vals-kinematicSettings.FMin^2), norm(ders1), norm(ders2));
    
        % Uncomment the following block of code if you want to inspect the
        % individual connections in more detail
        % figure;
        % hold on
        % grid on
        %     title(['Connection ',num2str(i)]);
        %     x_first  = linspace(K1(1), K1(end), 1e5);
        %     x_second = linspace(K2(1), K2(end), 1e5);
        % 
        %     x_new    = linspace(K_new(1), K_new(end), 1e5);
        %     y_first  = fnval(sp_first, x_first);
        %     y_second = fnval(sp_second, x_second);
        % 
        %     y_new = fnval(sp_new, x_new);
        % 
        %     plot(x_first, y_first, 'b');
        %     plot(x_second, y_second, 'g');
        %     plot(x_new, y_new, 'r');
        % 
        % legend({'First','Second', 'Connection'});
        % hold off
    end
end

%% Compute connecting segments
ConnectionSegments = [];

tConnStart = tic;
for i = 1 : NSegments-1
    
    % Create the connection segment class
    % IMPORTANT: The class must use the knot vector identified during the
    % creation of the initial feasible segments and not modify it!

    kntVec = connectionSplines{i,1};
    ctrlPntsInit = connectionSplines{i,2};

    LStart = kntVec(1);
    LEnd = kntVec(end);

    ctrlStart = ctrlPntsInit(1:3);
    ctrlEnd = ctrlPntsInit(end-2:end);
    
    connSegment =  ProfileSegmentNL(nurbsCurve, ...
    feedCorrectionValues, ...
    internalSettings, ...
    kinematicSettings, ...
    dynamicSettings, ...
    LStart, ...
    LEnd, ...
    ctrlStart, ...
    ctrlEnd);

    % Set Knot vector
    connSegment.KnotVectorL = kntVec; 
    % Set Evaluation points
    connSegment.EvalPntsL = connectionEvalPnts{i}; 
    %(strictly speaking, the vector of evaluation points could be recomputed without 
    % changing the result (because it is uniquely defined by the knot vector 
    % and no new knots were added in the process of connection 
    % the respective parts of the initial segmetns), 
    % but this is the numerically safer option)

    % Set the feasible initial feedrate profile 
    connSegment.CtrlPnts_NL_Init = ctrlPntsInit; 
    
    % Assemble optimization matrices 
    connSegment.ComputePrerequisites();

    % Solve the NL optimization using the initial feasible point and
    % boundary conditions
    connSegment.SolveNLPWithJerkAndSquaredConstraintJerkError('conn');

    ConnectionSegments{i} = connSegment;
end
tConn = toc(tConnStart);
fprintf("Connection segment computation time:               %.2f min\n", round(tConn/60,2));
fprintf("Total optimization time (initial + connection):    %.2f min\n", round((tInitial+tConn)/60,2));


%% Plot the feedrate profiles on initial & connection segments

figure;
hold on
grid on
set(gca, "LineWidth", lnWidth);
set(gca, "FontSize", fntSize);
title("Initial and connection feedrate segments")
% Plot the original segments
h = [];
for i = 1 : numel(InitialSegments)

    segment = InitialSegments{i};

    [y,x] = segment.EvaluateNLValues(1e-3);
    h(1) = plot(x,sqrt(y),'b', 'LineWidth', lnWidth);
end

% Plot connection segments
for i = 1 : numel(ConnectionSegments)

    connSegment = ConnectionSegments{i};
    [y,x] = connSegment.EvaluateNLValues(1e-3);
    h(2) = plot(x,sqrt(y),'r', 'LineWidth', lnWidth);

    % Plot connection point curve
    kntVec = connSegment.KnotVectorL;
    ctrlPnts = connSegment.CtrlPnts_NL;

    % Plot squared feedrate curve
    endpoints =[kntVec(1), kntVec(end)];    
    sp = spmak(kntVec(:)', ctrlPnts(:)');
    y = sqrt(fnval(sp,endpoints));

    h(3) = plot(endpoints, y, ...
        'Marker','o', ...
        'MarkerSize',mrkSize, ...
        'LineWidth', lnWidth, ...
        'MarkerEdgeColor','r', ...
        'LineStyle', 'none');
end

legend(h, {'Initial segments', 'Connection segments', 'Connection points'}, 'FontSize', 18)
xlabel('Arclength [mm]');
ylabel('Feedrate [mm/s]');
hold off

%% Sort profiles with respect to arclength of their start point

Profiles = {};
ProfileStarts = [];
ProfileEnds = [];

tol = 1e-9;

for iSeg = 1:NSegments

    % Retained part of initial segment

    if iSeg == 1
        sStart = InitialSegments{iSeg}.LStart;
    else
        sStart = connectionPoints(iSeg-1,2);
    end

    if iSeg == NSegments
        sEnd = InitialSegments{iSeg}.LEnd;
    else
        sEnd = connectionPoints(iSeg,1);
    end

    % Add only if a nonzero part of the initial segment remains
    if sEnd > sStart + tol
        Profiles{end+1} = InitialSegments{iSeg};
        ProfileStarts(end+1) = sStart;
        ProfileEnds(end+1) = sEnd;
    end

    % Connection segment following it
    if iSeg < NSegments

        Profiles{end+1} = ConnectionSegments{iSeg};

        ProfileStarts(end+1) = connectionPoints(iSeg,1);
        ProfileEnds(end+1)   = connectionPoints(iSeg,2);
    end
end

%% TIME CONVERSION
Ts_interp = 4*10^-3;  % Interpolation period of the feedrate profile

NProfiles = numel(Profiles);
Positions = []; % Time samples toolpath positions
LParams = []; % Arclength parameters corresponding to sample positions
nurbsDersWRS = []; % Toolpath spline curve derivatives w.r.s to arclength at sample positions
qDers = []; % Feedrate spline curve derivatives at sample positions
RemaningTime = 0; % Offset from previous segment caused by discretization at fixed frequency

for iSeg = 1 : NProfiles

    Segment = Profiles{iSeg};

    sqfCurve = Segment.Nurbs_NL;
    LStart = ProfileStarts(iSeg); 
    LEnd = ProfileEnds(iSeg);

    IsLast = (iSeg == NProfiles);

    % Conver the profile segment to the time domain
    [Pos, RemaningTime, CurvParams, LParams_, nurbsDersWRS_, qDers_] = SegmentProfileToTimeDomainSUpdate(...
        Ts_interp,...
        sqfCurve,...
        LStart,...
        LEnd,...
        IsLast,...
        RemaningTime,...
        feedCorrectionValues);

    % Extract nurbsDersWRS and derivatives of q at CurvParams
    % These are used for analytic calculation of V, A, J
    Positions = [Positions, Pos];
    LParams = [LParams, LParams_];
    nurbsDersWRS = cat(3, nurbsDersWRS, nurbsDersWRS_);
    qDers = cat(3,qDers, qDers_);
end


%% Compute velocity, acceleration, jerk and tracking error

F = transpose(sqrt(squeeze(qDers(1,1,:))));
V_ax = GetAxialVelocities(nurbsDersWRS, qDers);
A_ax = GetAxialAccelerations(nurbsDersWRS, qDers);
J_ax = GetAxialJerks(nurbsDersWRS, qDers);
TrackingError_ax = GetAxialTrackingErrorVAJ(nurbsDersWRS, qDers, ...
    dynamicSettings.alpha_v, dynamicSettings.alpha_a, dynamicSettings.alpha_j);

kin_max_tol = 5*1e-2; % Units: Percent; Evaluate the percentage of the time samples for which the absolute value of any constraint is within kin_max_tol percent of its respective limit
I_F_max   = F                           >=(1-kin_max_tol)*kinematicSettings.FCmd;
I_V_max_x = abs(V_ax(1,:))              >=(1-kin_max_tol)*kinematicSettings.VMax(1);
I_V_max_y = abs(V_ax(2,:))              >=(1-kin_max_tol)*kinematicSettings.VMax(2);
I_A_max_x = abs(A_ax(1,:))              >=(1-kin_max_tol)*kinematicSettings.AMax(1);
I_A_max_y = abs(A_ax(2,:))              >=(1-kin_max_tol)*kinematicSettings.AMax(2);
I_J_max_x = abs(J_ax(1,:))              >=(1-kin_max_tol)*kinematicSettings.JMax(1);
I_J_max_y = abs(J_ax(2,:))              >=(1-kin_max_tol)*kinematicSettings.JMax(2);
I_TE_max_x = abs(TrackingError_ax(1,:)) >=(1-kin_max_tol)*dynamicSettings.epsilon_tracking;
I_TE_max_y = abs(TrackingError_ax(2,:)) >=(1-kin_max_tol)*dynamicSettings.epsilon_tracking;

I_any_max = I_F_max   | ...
            I_V_max_x | I_V_max_y | ...
            I_A_max_x | I_A_max_y | ...
            I_J_max_x | I_J_max_y | ...
            I_TE_max_x| I_TE_max_y;

nTimeSamples = size(Positions,2);
kinLimitsMaxxedPer = round(100*sum(I_any_max)/nTimeSamples,2);

fprintf("At least one axial kinematic limit was within %2.2f%% " + ...
        "of its limit for %2.2f%% of the time samples.\n", ...
    round(100*kin_max_tol,2), ...
    kinLimitsMaxxedPer);

% Plot the percentile plot of kinematic limit utilization
uF  = F/kinematicSettings.FCmd;
uVx = abs(V_ax(1,:)) / kinematicSettings.VMax(1);
uVy = abs(V_ax(2,:)) / kinematicSettings.VMax(2);
uAx = abs(A_ax(1,:)) / kinematicSettings.AMax(1);
uAy = abs(A_ax(2,:)) / kinematicSettings.AMax(2);
uJx = abs(J_ax(1,:)) / kinematicSettings.JMax(1);
uJy = abs(J_ax(2,:)) / kinematicSettings.JMax(2);
uTx = abs(TrackingError_ax(1,:)) / dynamicSettings.epsilon_tracking;
uTy = abs(TrackingError_ax(2,:)) / dynamicSettings.epsilon_tracking;

u = min(max([uF;uVx;uVy;uAx;uAy;uJx;uJy;uTx;uTy],[],1),1);   % overall utilization in [0,inf)
p_limits = [1, 3, 5, 10, 15, 25, 50, 75, 90 99];
p = prctile(u,p_limits);

figure;
hold on
grid on;
plot(p_limits,p, 'LineWidth', 2);
title('Percentile of maximal kinematic constraint utilization (computed across all kinematic limits)');
grid on


%% Plot simulation results
figure;
hold on
grid on
axis equal
title("Optimized plot")

plot(Positions(1,:),Positions(2,:));
plot(M_pos(:,1),M_pos(:,2))

legend({'Optimized', 'FAGOR'})
hold off

timeDivis   = (1:(size(Positions,2)))*Ts_interp;
lnWidth = 3;
fntSize = 25;

figure
h(1) = subplot(4,2,1); % X - Velocity
sgtitle('Proposed approach', 'fontSize', fntSize)
vmax=MaxAxVelo.*(60/1000);
amax=MaxAxAccel;
jmax=MaxAxJerk;
hold on
grid on
plot(timeDivis, V_ax(1,:).*(60/1000), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [vmax(1),vmax(1)]  ,'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-vmax(1),-vmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('X axis - Velocity [m/min]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(2) = subplot(4,2,2); % Y - Velocity
hold on
grid on
plot(timeDivis,V_ax(2,:).*(60/1000), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ vmax(2), vmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-vmax(2),-vmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('Y axis - Velocity [m/min]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(3) = subplot(4,2,3); % X - Acceleration
hold on
grid on
plot(timeDivis,A_ax(1,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ amax(1), amax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-amax(1),-amax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('X axis - Acceleration [mm/s^2]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(4) = subplot(4,2,4); % Y - Acceleration
hold on
grid on
plot(timeDivis, A_ax(2,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ amax(2), amax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-amax(2),-amax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('Y axis - Acceleration [mm/s^2]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(3) = subplot(4,2,5); % X - Jerk
hold on
grid on
plot(timeDivis,J_ax(1,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ jmax(1), jmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-jmax(1),-jmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('X axis - Jerk [mm/s^3]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(4) = subplot(4,2,6); % Y - Jerk
hold on
grid on
plot(timeDivis, J_ax(2,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ jmax(2), jmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-jmax(2),-jmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('Y axis - Jerk [mm/s^3]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

alpha_v = dynamicSettings.alpha_v;
alpha_a = dynamicSettings.alpha_a;

h(5) = subplot(4,2,7); % X - Tracking error
hold on
grid on
plot(timeDivis, TrackingError_ax(1,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ epsilon_tracking,  epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-epsilon_tracking, -epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('X axis - Tracking error approximation [mm]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(6) = subplot(4,2,8); % Y - Tracking error
hold on
grid on
plot(timeDivis, TrackingError_ax(2,:), 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [ epsilon_tracking,  epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivis(1), timeDivis(end)], [-epsilon_tracking, -epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivis(end)])
title('Y axis - Tracking error approximation [mm]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

% FAGOR OUTPUT
Ts_orig = 4*10^(-3);

timeDivisFagor   = (1:(size(transpose(M_pos),2)))*Ts_orig;
timeDivisFagor2  = (1:(size(transpose(M_pos),2)))*Ts_orig;
timeDivisFagor3  = (1:(size(transpose(M_pos),2)))*Ts_orig;

[diffs1,diffs2,diffs3] = GetCentralDifferences(transpose(M_pos), Ts_orig);

fagor_tracking_err =  transpose(alpha_v).*diffs1 + ...
                      transpose(alpha_a).*diffs2 + ...
                      transpose(alpha_j).*diffs3;

figure;

subplot(4,2,1)
sgtitle('FAGOR profile','fontsize',fntSize)
vmax=MaxAxVelo.*(60/1000);
amax=MaxAxAccel;
jmax=MaxAxJerk;
hold on
grid on
plot(timeDivisFagor, diffs1(1,:).*(60/1000), 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [vmax(1),vmax(1)]  ,'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [-vmax(1),-vmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor(end)])
title('X axis - Velocity [m/min]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

subplot(4,2,2);
hold on 
grid on
plot(timeDivisFagor,diffs1(2,:).*(60/1000), 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [ vmax(2), vmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [-vmax(2),-vmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor(end)])
title('Y axis - Velocity [m/min]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

subplot(4,2,3);
hold on 
grid on
plot(timeDivisFagor2,diffs2(1,:), 'LineWidth', lnWidth);
line([timeDivisFagor2(1), timeDivisFagor2(end)], [ amax(1), amax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor2(1), timeDivisFagor2(end)], [-amax(1),-amax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor2(end)])
title('X axis - Acceleration [mm/s^2]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

subplot(4,2,4);
hold on 
grid on
plot(timeDivisFagor2, diffs2(2,:), 'LineWidth', lnWidth);
line([timeDivisFagor2(1), timeDivisFagor2(end)], [ amax(2), amax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor2(1), timeDivisFagor2(end)], [-amax(2),-amax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor2(end)])
title('Y axis - Acceleration [mm/s^2]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

subplot(4,2,5);
hold on 
grid on
plot(timeDivisFagor3, diffs3(1,:), 'LineWidth', lnWidth);
line([timeDivisFagor3(1), timeDivisFagor2(end)], [ jmax(1), jmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor3(1), timeDivisFagor2(end)], [-jmax(1),-jmax(1)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor3(end)])
title('X axis - Jerk [mm/s^3]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

subplot(4,2,6);
hold on 
grid on
plot(timeDivisFagor3, diffs3(2,:), 'LineWidth', lnWidth);
line([timeDivisFagor3(1), timeDivisFagor2(end)], [ jmax(2), jmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor3(1), timeDivisFagor2(end)], [-jmax(2),-jmax(2)],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor3(end)])
title('Y axis - Jerk [mm/s^3]');
xlabel('Time [s]'); 
set(gca,'FontSize',fntSize);
hold off

h(5) = subplot(4,2,7); % X - Tracking error
hold on
grid on
plot(timeDivisFagor, fagor_tracking_err(1,:), 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [ epsilon_tracking,  epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [-epsilon_tracking, -epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor(end)])
title('X axis - Tracking error approximation [mm]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);

h(6) = subplot(4,2,8); % Y - Tracking error
hold on
grid on
plot(timeDivisFagor, fagor_tracking_err(2,:), 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [ epsilon_tracking,  epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
line([timeDivisFagor(1), timeDivisFagor(end)], [-epsilon_tracking, -epsilon_tracking],'Color','red','LineStyle','--', 'LineWidth', lnWidth);
xlim([0,timeDivisFagor(end)])
title('Y axis - Tracking error approximation [mm]');
xlabel('Time [s]');
set(gca,'FontSize',fntSize);


%% Display summary
fprintf("**********************************\n");
fprintf("OPTIMIZATION SUMMARY:\n");
TotalTimeSecOrig = size(M_pos,1)*Ts_orig;
TotalTimeSecOptim = size(Positions,2)*Ts_interp;
fprintf("Toolpath length:                       %3.3f mm\n",feedCorrectionValues.TotalLength);

fprintf("Connection segment computation time:   %.2f min\n", round(tConn/60,2));
fprintf("Total optimization time:               %.2f min\n", round((tInitial+tConn)/60,2));

fprintf("Total movement time (original):        %3.3f s\n",TotalTimeSecOrig);
fprintf("Total movement time (optimized):       %3.3f s\n",TotalTimeSecOptim);
fprintf("Speedup:                               %3.2f %%\n", round(100*(1-TotalTimeSecOptim/TotalTimeSecOrig),1))

fprintf("**********************************\n");
