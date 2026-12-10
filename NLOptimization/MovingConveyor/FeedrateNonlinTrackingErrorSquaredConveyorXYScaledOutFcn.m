function [ctrlPnts] = FeedrateNonlinTrackingErrorSquaredConveyorXYScaledOutFcn(...
    VxConveyor, ...
    TangentsX, ...
    kinematicSettings, ...
    dynamicSettings, ...
    FeedCurveDegree, ...
    Q, ...
    Qprime, ...
    V,...
    A,...
    Cv,...
    Cq,...
    Cqprime,...
    kntVec,...
    evalPoints,...
    ctrlInit,...
    ctrlEnd,...
    initPnt, ...
    mode)
%% FeedrateNonlinTrackingErrorSquaredConveyorXYScaledOutFcn - formulate and solve the nonlinear feedrate optimization problem
% with squared jerk inequality.
%% COMMENTARY:
% Squaring the jerk inequality makes the constraint into a cubic constraint
% in the parameters (control points). This leads to more stable constraint
% gradients and hessian
% -------------------------------------------------------------------------
%% INPUT:
%   kinematicSettigns           - Contains definitions of 
%                                 axial and tangential 
%                                 kinematic limits (F, A, J) 
%   FeedCurveDegree             - Degreee of the squared feedrate curve
%   Q                           - feedrate basis function values at eval
%                                 pnts
%   V                           - Matrix of linear velocity constraints
%   A                           - Matrix of linear acceleration constraints
%   J                           - Matrix of nonlinear jerk constraints
%   kntVec                      - knot vector of the squared feedrate
%                                 spline
%                                 Formulated in the ARCLENGTH DOMAIN (!)  
%   evalPoints                  - Evaluation points used to formulate
%                                 the constraints       
%   ctrlInit                    - starting equality constraints on control
%                                 points
%   ctrlEnd                     - end equality constraints on control
%                                 points
% -------------------------------------------------------------------------
%% OUTPUT:
% ctrlPnts                      - a control point vector of the squared
%                                 feedrate curve as computed via the 
%                                 fmincon solver  
% kntVec                        - a knot vector of the squared feedrate
%                                 curve
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    %% Task dimensions and parameters
    nCtrlPoints = numel(kntVec)-(FeedCurveDegree+1);
    nEvalPoints = numel(evalPoints);
    nConstraints = 2*nEvalPoints;
    FCmd = kinematicSettings.FCmd;
    A_lin = [V;A];

    %% Right hand sides

    % Expects the velocity matrix to be in the form used for the case
    % of moving conveyor
    b_lin = VelAccRhsApproxLimitConveyor(nEvalPoints,...
        TangentsX,...
        VxConveyor,...
        FCmd.*ones(nEvalPoints,1),... % Here the ideal feedrate profile is given by the actual commanded feedrate constraint
        kinematicSettings.VMax(1:2),...
        kinematicSettings.AMax(1:2),...
        kinematicSettings.PathAMax);

    % Jerk constraints - make a small relaxation to prevent numerical
    % issues 
    eps_tracking = dynamicSettings.epsilon_tracking;
    b_c = eps_tracking.*ones(2*nEvalPoints,1);

    %% Scale coefficient 
    % We aim to scale the input variables so they lie in [0,1]
    x_scale = FCmd.^2;

    %% Starting point
    yInit = initPnt./x_scale;

    %% Lower and upper bounds
    lb = ones(nCtrlPoints,1).*(kinematicSettings.FMin.^2)./x_scale;
    ub = 1.*ones(nCtrlPoints,1); 

    yInit = min(max(yInit, lb + 1e-12), ub - 1e-12);

    %% Equality constraints
    
    Aeq = [];
    beq = [];

    if(~isempty(ctrlInit) || ~isempty(ctrlEnd))
    
        nCtrlInit = 0;  
        nCtrlEnd = 0;
        ctrlBoundaryIdx = [];
        beq = [];

        % Exact zero feed introduces fixed point in Taylor. 
        % Use a preset smaller limit 
        % (minimal feedrate the machine tool is capable of)
        minCtrlLimit = kinematicSettings.FMin^2; % [mm/s]^2 Eg. 1e-4 = (0.01)^2 corresponds to 10um per second  
        if(~isempty(ctrlInit))
            ctrlInit = max(ctrlInit,minCtrlLimit);
            nCtrlInit = numel(ctrlInit);
            
            ctrlBoundaryIdx = [ctrlBoundaryIdx, 1:nCtrlInit];
            beq = [beq; ctrlInit];
        end
    
        if(~isempty(ctrlEnd))
            ctrlEnd = max(ctrlEnd,minCtrlLimit);
            nCtrlEnd = numel(ctrlEnd);
            ctrlBoundaryIdx = [ctrlBoundaryIdx, numel(initPnt)-nCtrlEnd+1:numel(initPnt)];
            beq = [beq; ctrlEnd];
        end

        Aeq = eye(numel(initPnt));
        % Select only relevant rows
        Aeq = Aeq(ctrlBoundaryIdx,:);
    end

    beq = beq./x_scale;
    [Aeq, beq] = RowNormalize(Aeq, beq);

    

    %% PROBLEM NORMALIZATION
    
    A_lin = (A_lin * x_scale);

    % Remove inactive rows BEFORE normalization
    active = isfinite(b_lin) & abs(b_lin) > eps;
    
    A_lin = A_lin(active,:);
    b_lin = b_lin(active);
    
    % Normalize to O(1)
    A_lin = A_lin ./ b_lin;
    b_lin = ones(size(b_lin));

    %% Prerequisites
    Qrep = repelem(Q, 2, 1);
    Qprimerep = repelem(Qprime, 2, 1);


    %% Nonlinear constraints
    nonlin_con = @(y)TrackingErrorConstraintSquaredGradScaled(...
        y,...
        x_scale,...
        nConstraints,...
        Qrep,...
        Qprimerep,...
        Cv,...
        Cq,...
        Cqprime,...
        b_c);

    % Check strict feasibility
    % This is not necessarily an error, because small infeasibilities
    % will ocurr, but can/should be inspected if occurring often 
    % OR prevents the NL optimization from converging
    [init_con_error,~,~,~] = nonlin_con(yInit);
    nonlin_con_tol = 1e-2;
    if(any(init_con_error>nonlin_con_tol))
        warning(['Initial point of NL not strictly feasible!',' Max constraint error: ', num2str(max(init_con_error))]);
    end
    
    %% Objective function
    
    % Prerequisite for computing integrals of f(q) using Gauss-Legendre quadrature
    
    % Gauss-Legendre quadrature degrees typically used 
    % for smooth functions in literature range from 8 to 12
    % Degree 8 leads to divergence in some cases
    % Increasing degree beyond 12 typically has negligible influence on the 
    % total time (~1% of total time)
    glDegree = 12;
    [weights, pnts, spans] = GLQuadratureOnKnotVector(kntVec, FeedCurveDegree, glDegree);  
    basisDers = basisfunder(spans, FeedCurveDegree, pnts, kntVec, 2);
    Q_L = SplineValueMatrixSparse(FeedCurveDegree, basisDers, spans, nCtrlPoints);
        
    % Minimize time: Minimize T=int(1/sqrt(q+int_delta),0,L)
    Q_L(isnan(Q_L)) = 0;
    int_delta = (kinematicSettings.FMin*1e-1)^2;
    % Estimate cycle time based on the optimization init point
    [init_time,~] = ObjectiveFunctionIntegralInverseSquaredRootWithScale(yInit,weights,Q_L,int_delta,x_scale,1);
    init_time = max(init_time,1e-9); % Guard against numerical issues with tiny values
    %fprintf("Init time(s): %.3f \n", init_time); 
    
    % Objective function scaling
    % We first rescale the function by the initial time estimate
    % to achieve consistency over segments
    % Next the objective is rescaled upwards so the improvement in 
    % the objective has larger weight than the stationarity with respect to
    % constraints.
    % Note: Without this rescaling, the algorithm generally converges to a
    % slower solution
    
    kappa = 1e4;
    objective_mult = kappa/init_time;
    objective_mult = min(max(objective_mult, 1e3), 1e6);
    %fprintf("Objective mult: %.1e \n", objective_mult);
    
    if(strcmp(mode,'zero') || strcmp(mode, 'conn'))
        
        objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
            y, weights, Q_L, int_delta, x_scale, 1e-2);

        t_minimal = objective_fnc(ones(size(yInit)));

        objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
            y, weights, Q_L, int_delta, x_scale, 1);
    else
        objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
            y, weights, Q_L, int_delta, x_scale, objective_mult);
    end

    %% Hessian of the Lagrangian

    % Not considered yet for tracking error

    %% OUTPUT FCN Definition

    % Returns current solution time as a fraction of initial point time
    timeFun = @(x) objective_fnc(x);
    % Computes maximum constraint violation across: 
    % linear eq and ineq & nonlinear ineq
    feasFun = @(x) maxViolationAll(x, A_lin, b_lin, Aeq, beq, lb, ub, nonlin_con);

    feasTol = 1e-3;             % Constraint tolerance limit (constraints are rescaled to be O(1), i.e. units: percent of constraint limits)
    relTol = 1e-12;              % Minimal relative time improvement required to continue
    absTol = 1e-3;              % Minimal absolute time improvement  required to continue
    settleIters = 400;          % Max iters after feasibility reached
    stallIters = 400;           % Max iters the objective is allowed to stall
    maxInfeasStallIters = 400;  % Max iters the solution is allowed to stay infeasible
    feasGateTol = 0.5*feasTol;  % Must be <= feasTol
    minIters = 20;              % Minimal number of iters required

    outputFcn = @(x,optimValues,state) stopOnFeasThenTime( ...
        x, optimValues, state, ...
        timeFun, feasFun, ...
        feasTol, feasGateTol, ...
        relTol, ...     
        absTol, ...     
        stallIters, ...       
        settleIters, ...       
        maxInfeasStallIters);

    %% FMINCON OPTIM OPTIONS

    % using 'SubproblemAlgorithm', 'cg', ... might increase convergence
    % speed, but it leads to iteration points where the time-minimization
    % objective is complex (Q*x + epsilon < 0). This might be worthy of
    % exploring once the whole processing pipeline is tested and verified

    fminconOptions = optimoptions(...
    'fmincon', ...         
    'OutputFcn', outputFcn,...               % Function controlling when optimization stops based on iteration history                      
    'HonorBounds', true, ...                 % 'true' ensures that bound constraints are satisfied at every iteration   
    'Algorithm', 'interior-point',...        % 'interior-point' best for large scales problems, can make use of sparsity. 'sqp' is much faster, but uses full matrices which makes it memory intensive
    'BarrierParamUpdate', 'monotone',...
    'EnableFeasibilityMode', true,...
    'SpecifyObjectiveGradient', true, ...    % Indicate gradient comes from the objective function
    'SpecifyConstraintGradient', true, ...   % Nonlinear constraint gradient computed analytically by a provided function 
    'HessianApproximation', 'lbfgs',...      % Hessian approximation. For analytic Hessian, use: 'HessianFcn', fcnHessian,   ... Warning: Do not use for objective minimization of integral of 1/sqrt(q). The hessian is numerically unstable
    'ScaleProblem', false,...                % Turn automatic scalling off - problem scaled manually. Automatic scaling changes the meaning of tolerances
    'StepTolerance', 1e-18,...               % 1e-10(time opt - intentionally low to avoid quitting early)   
    'OptimalityTolerance', 1e-7,...          % Size of gradient projection onto feasible set (set low 1e-7 to 1e-9 to avoid early quitting)  
    'ConstraintTolerance', feasTol,...       % Because constraints are normalized, this can be interpreted as percentage of constraint limit. Zero == strictly feasible
    'Display', 'iter',...                    % For debugging use 'iter'. For production use 'final' or 'off'. 
    'UseParallel', false, ...                % Parallelize computation if possible      
    'MaxIterations', 5000, ...               % Maximum allowable number of solver iterations (set ~5e3 to avoid early quitting)
    'MaxFunctionEvaluations', Inf);          % Maximum allowable number of objective function evaluations    
   
    %% FMINCON SOLVER RUN
    [ctrlPnts,fval,exitflag,output] = fmincon(...
    objective_fnc, ...                              % Objective function
    yInit, ...                                      % Optimization starting point    
    A_lin, ...                                      % Linear part constraint matrix        
    b_lin, ...                                      % Linear part right hand side    
    Aeq, ...                                        % Equality constraint matrix    
    beq, ...                                        % Equality constraint right hand side
    lb, ...                                         % Input lower bound
    ub, ...                                         % Input upper bound    
    nonlin_con, ...                                 % Nonlinear constraints function & gradient
    fminconOptions);                                % Solver settings    

    %% Choose the best feasible result if such exists
    % Otherwise choose the solution final point
    y_last = ctrlPnts;
    T_last = timeFun(y_last);
    v_last = feasFun(y_last);

    if ~isempty(output.bestfeasible)
        y_bf = output.bestfeasible.x;
        T_bf = timeFun(y_bf);
        v_bf = feasFun(y_bf);
    
        if (v_bf <= feasTol && (v_last > feasTol || T_bf < T_last)) || ...
           (v_bf > feasTol && v_last > feasTol && v_bf < v_last)
            ctrlPnts = y_bf;
        end
    end

    T_init = timeFun(yInit);
    T_selected = timeFun(ctrlPnts);
    % Report results
    fprintf("T_Initial=%.3f  TSelected=%.3f  dT=%.3f Speedup=%2.2f%% \n", ...
        T_init, T_selected, T_selected-T_init, 100*(1-T_selected/T_init));
    
    % Scale back
    ctrlPnts = ctrlPnts.*x_scale;

    %% Explicitly set the equality constraints

    % The nonlinear solver only sets them within constraint tolerance
    % This can lead to issues when connecting spline solutions
    % Here, the boundary conditions and profile beginning and end are
    % explicitly set to exact required values
    if(~isempty(ctrlInit)) 
        ctrlPnts(1:numel(ctrlInit)) = ctrlInit;
    end

    if(~isempty(ctrlEnd))
        ctrlPnts(end-numel(ctrlEnd)+1:end) = ctrlEnd;
    end
end