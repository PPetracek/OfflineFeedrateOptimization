function run = solveCase(geometry,arc,internal,k,dynamic,rampDistance,objective,withTracking,dt)
%SOLVECASE Run the same initial and connection NLPs as the release main scripts.
global nl_iters nl_obj_evals num_nl_eval_constraints num_lin_eval_constraints obj_vals
if withTracking, zero = 0; else, zero = []; end
nl_iters = zero; nl_obj_evals = zero;
num_nl_eval_constraints = zero; num_lin_eval_constraints = zero; obj_vals = [];
nominalLength = 10000/(internal.PPUL*internal.EvalPointsPerControlPoint);
[bounds,n] = GetSegmentBoundaries(arc.TotalLength,max(rampDistance,nominalLength),0,0);
initial = cell(n,1);
for i = 1:n
    start = ones(3-(i==1),1)*k.FMin^2;
    finish = ones(3-(i==n),1)*k.FMin^2;
    initial{i} = ProfileSegmentNL(geometry,arc,internal,k,dynamic, ...
        bounds(i,1),bounds(i,2),start,finish);
    initial{i}.ComputeKnotAndEvalPoints();
    initial{i}.ComputePrerequisites();
end
timer = tic;
for i = 1:n, optimize(initial{i},'zero'); end
initialTime = toc(timer);
anchors = zeros(n-1,2);
for i = 1:n
    if n == 1, break; end
    p = initial{i};
    ex = GetFeedrateProfileLocalMinimaAndMaxima(p.KnotVectorL,p.CtrlPnts_NL,0,k.FCmd,0);
    locations = ex.minS;
    if isempty(locations), locations = ex.maxS; end
    if isempty(locations), locations = mean([p.KnotVectorL(1),p.KnotVectorL(end)]); end
    first = locations(1); last = locations(end);
    if ~isempty(ex.sOffsetIntervals)
        first = min(first,ex.sOffsetIntervals(1,1));
        last = max(last,ex.sOffsetIntervals(end,2));
    end
    if i>1, anchors(i-1,2) = first; end
    if i<n, anchors(i,1) = last; end
end
for i = 2:n-1
    gap = anchors(i,1)-anchors(i-1,2);
    if abs(gap)<=1e-9
        anchors(i,1) = anchors(i-1,2);
    elseif gap<0
        error('paperExperiment:Overlap','Overlapping connection windows on segment %d.',i);
    end
end
connections = cell(n-1,1);
timer = tic;
for i = 1:n-1
    a = initial{i}; b = initial{i+1};
    l = anchors(i,1); r = anchors(i,2);
    [ctrl,knots] = StitchSegmentsWithCommonPoint(a.CtrlPnts_NL,a.KnotVectorL, ...
        b.CtrlPnts_NL,b.KnotVectorL,l,r);
    p = ProfileSegmentNL(geometry,arc,internal,k,dynamic,knots(1),knots(end), ...
        ctrl(1:3),ctrl(end-2:end));
    p.KnotVectorL = knots;
    p.EvalPntsL = unique([a.EvalPntsL(a.EvalPntsL>l),b.EvalPntsL(b.EvalPntsL<r)]);
    p.CtrlPnts_NL_Init = ctrl;
    p.ComputePrerequisites();
    optimize(p,'conn');
    connections{i} = p;
end
connectionTime = toc(timer);

% Retain each initial profile only between its neighbouring connection windows.
starts = [bounds(1,1);anchors(:,2)];
ends = [anchors(:,1);bounds(end,2)];
profiles = {}; intervals = zeros(0,2);
for i = 1:n
    if ends(i)>starts(i)
        profiles{end+1} = initial{i}; %#ok<AGROW>
        intervals(end+1,:) = [starts(i),ends(i)]; %#ok<AGROW>
    end
    if i<n
        profiles{end+1} = connections{i}; %#ok<AGROW>
        intervals(end+1,:) = anchors(i,:); %#ok<AGROW>
    end
end
positions = {}; lengths = {}; pathDer = {}; feedDer = {};
carry = 0; integralQ = 0; integratedTime = 0;
for i = 1:numel(profiles)
    p = profiles{i}; l = intervals(i,1); r = intervals(i,2);
    [pos,carry,~,s,rd,qd] = SegmentProfileToTimeDomainSUpdate(dt,p.Nurbs_NL,l,r, ...
        i==numel(profiles),carry,arc);
    if ~isempty(s)
        positions{end+1} = pos; lengths{end+1} = s(:).'; %#ok<AGROW>
        pathDer{end+1} = rd; feedDer{end+1} = qd; %#ok<AGROW>
    end
    q = spmak(p.KnotVectorL(:).',p.CtrlPnts_NL(:).');
    pieces(i) = struct('interval_mm',[l r],'squaredFeedSpline',q); %#ok<AGROW>
    primitive = fnint(q);
    integralQ = integralQ + diff(fnval(primitive,[l r]));
    % Split at knots and integrate in small blocks to resolve low-speed endpoints.
    interior = unique(p.KnotVectorL(p.KnotVectorL>l & p.KnotVectorL<r));
    cuts = [l;interior(:);r];
    for first = 1:32:numel(cuts)-1
        last = min(first+32,numel(cuts));
        integratedTime = integratedTime + integral(@(x) 1./sqrt(reshape(fnval(q,x),size(x))), ...
            cuts(first),cuts(last),'Waypoints',cuts(first+1:last-1).', ...
            'AbsTol',1e-10,'RelTol',1e-8);
    end
end
pos = cat(2,positions{:}); s = cat(2,lengths{:});
rd = cat(3,pathDer{:}); qd = cat(3,feedDer{:});
vel = GetAxialVelocities(rd,qd); acc = GetAxialAccelerations(rd,qd); jrk = GetAxialJerks(rd,qd);
run = struct('objective',objective,'dt_s',dt,'time_s',(0:numel(s)-1)'*dt, ...
    'duration_s',numel(s)*dt,'arclength_mm',s(:),'xy_mm',pos(1:2,:).', ...
    'feed_mm_s',sqrt(reshape(qd(1,1,:),[],1)),'velocity_mm_s',vel(1:2,:).', ...
    'acceleration_mm_s2',acc(1:2,:).','jerk_mm_s3',jrk(1:2,:).', ...
    'integratedTime_s',integratedTime,'integralQ_mm3_s2',integralQ,'pieces',pieces, ...
    'initialIntervals_mm',bounds,'connectionIntervals_mm',anchors, ...
    'initialSolve_s',initialTime,'connectionSetupAndSolve_s',connectionTime, ...
    'solverIterations',sum(nl_iters),'objectiveEvaluations',sum(nl_obj_evals), ...
    'collocationPointsPerSolve',cellfun(@(p) numel(p.EvalPntsL),[initial;connections]));
assert(size(run.xy_mm,1)==numel(s) && size(run.jerk_mm_s3,1)==numel(s) && ...
    all(diff(s)>0) && all(isfinite([run.feed_mm_s;run.jerk_mm_s3(:)])), ...
    'Invalid interpolation output.');
    function optimize(p,mode)
        if withTracking
            p.SolveNLPWithJerkAndSquaredConstraintJerkError(mode);
        else
            p.SolveNLPSquaredJerk(mode,objective,'analytic');
        end
    end
end
