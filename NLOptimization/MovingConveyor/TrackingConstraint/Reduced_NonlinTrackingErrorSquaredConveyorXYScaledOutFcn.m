function [ctrlPnts] = Reduced_NonlinTrackingErrorSquaredConveyorXYScaledOutFcn(...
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
%% Reduced_NonlinTrackingErrorSquaredConveyorXYScaledOutFcn 
% formulate and solve the nonlinear feedrate optimization problem
% with axial tracking error approximation of the form 
% |alpha_v*v + alpha_a*a|<eps_tracking. This implementation reduces 
% (removes) the equality constraints from the optimization 
% (initial and final control points are not part of the optimization)
%% COMMENTARY:
% After selecting the objective and nonliner constraint functions, both are
% rescaled so that their initial gradients have supremum norm of approx. 
% (numConstraints^2)
% This helps to balance the effect of constraints and the objective
% -------------------------------------------------------------------------
%% INPUT:
%   VxConveyor                  - Constant velocity of the conveyor in
%                                 X-axis direction [mm/s]
%   TangentsX                   - Projection of toolpath tangent vector at
%                                 evaluation points in the direction 
%                                 of the X-axis
%   kinematicSettings           - Contains definitions of 
%                                 axial and tangential 
%                                 kinematic limits (F, A, J)
%   dynamicSettings             - Contains definition of the tracking error
%                                 limit and the tracking model constraints
%   FeedCurveDegree             - Degreee of the squared feedrate curve
%   Q                           - feedrate basis function values at eval
%                                 pnts
%   QPrime                      - feedrate derivative basis function values 
%                                 at eval points
%   V                           - Matrix of linear velocity constraints
%   A                           - Matrix of linear acceleration constraints
%   Cv                          - alpha_v*v = alpha_v*q matrix at eval pnts
%   Cq                          - alpha_a*q matrix at eval pnts
%   Cqprime                     - alpha_a*0.5*q' matrix at eval pnts
%   kntVec                      - knot vector of the squared feedrate
%                                 spline
%                                 Formulated in the ARCLENGTH DOMAIN (!)  
%   evalPoints                  - Evaluation points used to formulate
%                                 the constraints       
%   ctrlInit                    - starting equality constraints on control
%                                 points
%   ctrlEnd                     - end equality constraints on control
%                                 points
%   initPnts                    - initial point
%   mode                        - string specifyin mode
%                                 Either:
%                                 'zero'   - initial segments with zero
%                                 initial point
%                                 'conn'   - connection segments with 
%                                 non-zero intial point  
% -------------------------------------------------------------------------
%% OUTPUT:
% ctrlPnts                      - a control point vector of the squared
%                                 feedrate curve as computed via the 
%                                 fmincon solver  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    %% Task dimensions and parameters
    nCtrlPoints = numel(kntVec)-(FeedCurveDegree+1);
    nEvalPoints = numel(evalPoints);
    nConstraints = 2*nEvalPoints;
    FCmd = kinematicSettings.FCmd;

    %% Linear constraint matrix
    A_lin = [V;A];

    %% Right hand sides

    % Expects the velocity matrix to be in the form used for the case
    % of moving conveyor
    % Here the ideal feedrate profile is given by 
    % the actual commanded feedrate constraint
    b_lin = VelAccRhsApproxLimitConveyor(nEvalPoints,...
        TangentsX,...
        VxConveyor,...
        FCmd.*ones(nEvalPoints,1),... 
        kinematicSettings.VMax(1:2),...
        kinematicSettings.AMax(1:2),...
        kinematicSettings.PathAMax);

    % Tracking error constraint  
    eps_tracking = dynamicSettings.epsilon_tracking;
    b_c = eps_tracking.*ones(2*nEvalPoints,1);

    %% Scale coefficient 
    % We aim to scale the input variables so they lie in [0,1]
    x_scale = FCmd.^2;

    %% Starting point
    yInit = initPnt./x_scale;

    %% Lower and upper bounds
    lb = ones(nCtrlPoints,1).*(kinematicSettings.FMin.^2)./x_scale;
    ub = ones(nCtrlPoints,1); 

    yInit = min(max(yInit, lb + 1e-12), ub - 1e-12);

    %% Indices of fixed vs free variables
    
    % How many coefficients are fixed at start/end
    nCtrlInit = numel(ctrlInit);
    nCtrlEnd  = numel(ctrlEnd);
    
    idxFix = [];
    if nCtrlInit > 0
        idxFix = [idxFix, 1:nCtrlInit];
    end
    if nCtrlEnd > 0
        idxFix = [idxFix, (nCtrlPoints-nCtrlEnd+1):nCtrlPoints];
    end
    idxFix = unique(idxFix);
    
    idxFree = setdiff(1:nCtrlPoints, idxFix);
    
    % Fixed values in SCALED units (y = ctrl/x_scale)
    yFix = zeros(nCtrlPoints,1);
    if nCtrlInit > 0
        yFix(1:nCtrlInit) = ctrlInit(:) ./ x_scale;
    end
    if nCtrlEnd > 0
        yFix(end-nCtrlEnd+1:end) = ctrlEnd(:) ./ x_scale;
    end
    
    % Reduced initial guess and bounds
    yInitFree = yInit(idxFree);
    lb_free    = lb(idxFree);
    ub_free    = ub(idxFree);
    
    % Keep the reduced initial guess inside bounds
    yInitFree = min(max(yInitFree, lb_free + 1e-12), ub_free - 1e-12);

    % Helper that assembles full y
    assembleY = @(yFree) assembleFullY(yFree, yFix, idxFree);

    %% Equality constraints

    % These are empty for the reduced formulation
    A_eq = [];
    b_eq = [];

    %% PROBLEM NORMALIZATION
    
    A_lin = (A_lin * x_scale);

    % Remove inactive rows BEFORE normalization
    active = isfinite(b_lin) & abs(b_lin) > eps;
    
    A_lin = A_lin(active,:);
    b_lin = b_lin(active);
    
    % Normalize to O(1)
    A_lin = A_lin ./ b_lin;
    b_lin = ones(size(b_lin));

    A_lin_free = A_lin(:, idxFree);
    A_lin_fix  = A_lin(:, idxFix);
    
    b_lin_free = b_lin - A_lin_fix * yFix(idxFix);

    %% Prerequisites
    % Expand the q and q' matrices to 
    % account for both axes
    Qrep = repelem(Q, 2, 1);
    Qprimerep = repelem(Qprime, 2, 1);

    %% Nonlinear constraints
    con_scale = 1;
    nonlin_con = @(y)TrackingErrorConstraintSquaredGradScaled(...
        y,...
        x_scale,...
        nConstraints,...
        Qrep,...
        Qprimerep,...
        Cv,...
        Cq,...
        Cqprime,...
        b_c,...
        con_scale);

    % Check strict feasibility
    % This is not necessarily an error, because small infeasibilities
    % can ocurr, but can/should be inspected if occurring often 
    % OR prevents the NL optimization from converging
    [init_con_error,~,~,~] = nonlin_con(yInit);
    nonlin_con_tol = 1e-2;
    if(any(init_con_error>nonlin_con_tol))
        warning(['Initial point of NL not strictly feasible!', ...
            ' Max constraint error: ', num2str(max(init_con_error))]);
    end
    
    nonlin_free = @(yFree) nonlinWrapped(yFree, assembleY, idxFree, nonlin_con);

    % % Rescaling of constraint by initial gradient
    % % Proved to be unnecessary
    % % Compute initial gradient of the free optimization problem 
    % % and reweight the constraint function to rescale its gradient
    % final_grad_norm = 10*nConstraints;
    % [~,~,init_con_grad,~] = nonlin_free(ones(size(yInitFree)));
    % con_scale = final_grad_norm/norm(init_con_grad,'inf');
    % %con_scale = 1;
    % %Redefine with new weight
    % nonlin_con = @(y)TrackingErrorConstraintSquaredGradScaled(...
    % y,...
    % x_scale,...
    % nConstraints,...
    % Qrep,...
    % Qprimerep,...
    % Cv,...
    % Cq,...
    % Cqprime,...
    % b_c,...
    % con_scale);
    % nonlin_free = @(yFree) nonlinWrapped(yFree, assembleY, idxFree, nonlin_con);

    %% Objective function
    
    % Prerequisite for computing integrals of f(q) using Gauss-Legendre quadrature
    
    % Gauss-Legendre quadrature degrees typically used 
    % for smooth functions in literature range from 8 to 12
    % Degree 8 leads to divergence in some cases
    % Increasing degree beyond 12 typically has negligible influence on the 
    % total time (~1% of total estimated time)
    glDegree = 12;
    [weights, pnts, spans] = GLQuadratureOnKnotVector(kntVec, FeedCurveDegree, glDegree);  
    
    %basisDers = basisfunder(spans, FeedCurveDegree, pnts, kntVec, 2);
    % Use vectorized version, the original is slow for large arrays
    basisDers = basisfunder_vec(spans, FeedCurveDegree, pnts, kntVec, 2);
    Q_L = SplineValueMatrixSparse(FeedCurveDegree, basisDers, spans, nCtrlPoints);
        
    % Minimize time: Minimize T=int(1/sqrt(q+int_delta),0,L)
    Q_L(isnan(Q_L)) = 0;
    int_delta = (kinematicSettings.FMin*1e-1)^2;

    if(strcmp(mode,'zero') || strcmp(mode, 'conn') || strcmp(mode, 'lp_init'))
       % Rescaling the objective function is crucial to balance the
       % effect of constraint gradients with the drive to minimize the
       % objective. Without scaling the Lagrangian is dominated by the
       % effect of the constraints and optimization ends prematurely once
       % solution is feasible, without adequately minimizing the objective
       mult_factor = nConstraints;  
       objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
            y, weights, Q_L, int_delta, x_scale, mult_factor);

        % Previous scaling by initial gradient - turned out to be unstable,
        % limited usefulness while solution drifts far away 
        % from initial state 
        % Compute gradient at the smallest time solution
        % [~, f_grad_init] = objective_fnc(ones(size(yInit)));
        % 
        % f_grad_init_free = f_grad_init(idxFree);
        % mult_factor = final_grad_norm/norm(f_grad_init_free,'inf');
        % objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
        %     y, weights, Q_L, int_delta, x_scale, mult_factor);
    else
        error("Not implemented for other modes than zero, conn or lp_init");
    end

    objective_free = @(yFree) objWrapped(yFree, assembleY, idxFree, objective_fnc);

    %% Hessian of the Lagrangian

    % Analytic hessian
    hessian_fcn =  @(yFree,lambda) hessLagrangianFree( ...
        yFree, lambda, assembleY, idxFree, ...
        weights, Q_L, int_delta, x_scale, mult_factor, ...
        Qrep, Qprimerep, Cv, Cq, Cqprime, b_c, con_scale);

    % Hessian multiply function
    % Has not been properly tested - at most it might speed up the
    % computation a bit
    % hessian_mult_fcn = @(yFree,lambda) hessMultiplyLagrangianFree( ...
    %     yFree, lambda, assembleY, idxFree, ...
    %     weights, Q_L, int_delta, x_scale, mult_factor, ...
    %     Qrep, Qprimerep, Cv, Cq, Cqprime, b_c, con_scale);

    %% OUTPUT FCN Definition
    % Can be used to quit early, or when optimization stalls
    % For the sake of obtaining points closest to true minima, it is better
    % to set optimalityTolerance and stepTolerance low and let optimization
    % run its course 
    
    % Constraint tolerance limit (constraints are rescaled to be O(1), i.e. units: percent of constraint limits)
    feasTol = 1e-4;             

    % Returns current solution time 
    timeFun = @(yFree) objective_fnc(assembleY(yFree));
    
    % Computes maximum constraint violation across: 
    % linear eq and ineq & nonlinear ineq
    feasFun = @(yFree) maxViolationAll(yFree, A_lin_free, b_lin_free, A_eq, b_eq, lb_free, ub_free, nonlin_free);
     
    % relTol = 1e-12;             % Minimal relative time improvement required to continue
    % absTol = 1e-3;              % Minimal absolute time improvement  required to continue
    % settleIters = 400;          % Max iters after feasibility reached
    % stallIters = 400;           % Max iters the objective is allowed to stall
    % maxInfeasStallIters = 400;  % Max iters the solution is allowed to stay infeasible
    % feasGateTol = 0.5*feasTol;  % Must be <= feasTol
    % 
    % outputFcn = @(x,optimValues,state) stopOnFeasThenTime( ...
    %     x, optimValues, state, ...
    %     timeFun, feasFun, ...
    %     feasTol, feasGateTol, ...
    %     relTol, ...     
    %     absTol, ...     
    %     stallIters, ...       
    %     settleIters, ...       
    %     maxInfeasStallIters);

    %% FMINCON OPTIM OPTIONS

    fminconOptions = optimoptions(...
    'fmincon', ...                           'OutputFcn', outputFcn,...               % Function controlling when optimization stops based on iteration history                      
    'HonorBounds', true, ...                 % 'true' ensures that bound constraints are satisfied at every iteration. However, they may not be satisfied at intermediate steps  
    'Algorithm', 'interior-point',...        % 'interior-point' best for large scales problems, can make use of sparsity. 'sqp' is much faster, but uses full matrices which makes it memory intensive
    'BarrierParamUpdate', 'monotone',...
    'EnableFeasibilityMode', false,...
    'SpecifyObjectiveGradient', true, ...    % Indicate gradient comes from the objective function
    'SpecifyConstraintGradient', true, ...   % Nonlinear constraint gradient computed analytically by a provided function 
    'HessianFcn', hessian_fcn, ...           % Analytic hessian - this drasticallaly lowers optimization time                             
    'ScaleProblem', false, ...               % Turn automatic scalling off - problem scaled manually. Automatic scaling changes the meaning of tolerances
    'StepTolerance', 1e-14,...               % Set to very small value to prevent optimization from quitting early 
    'OptimalityTolerance', 1e-11, ...        % Size of gradient projection onto feasible set (set low to avoid early quitting)  
    'ConstraintTolerance', feasTol, ...      % Because constraints are normalized, this can be interpreted as percentage of constraint limit. Zero == strictly feasible
    'Display', 'iter', ...                   % For debugging use 'iter'. For production use 'final' or 'off'. 
    'UseParallel', false, ...                % Parallel is used only in gradient etimation via differences     
    'MaxIterations', 2000, ...               % Maximum allowable number of solver iterations (set ~5e3 to avoid early quitting)
    'MaxFunctionEvaluations', Inf);          % Maximum allowable number of objective function evaluations    
   
    %% FMINCON SOLVER RUN

    %profile on
    [yFree, ~, exitflag, output] = fmincon(...
    objective_free, ...                      % Objective function
    yInitFree, ...                           % Optimization starting point    
    A_lin_free, ...                          % Linear part constraint matrix        
    b_lin_free, ...                          % Linear part right hand side    
    A_eq, ...                                % Equality constraint matrix    
    b_eq, ...                                % Equality constraint right hand side
    lb_free, ...                             % Input lower bound
    ub_free, ...                             % Input upper bound    
    nonlin_free, ...                         % Nonlinear constraints function & gradient
    fminconOptions);                         % Solver settings
    %profile viewer

    % TODO: Check the exitflag

    %% Choose the best feasible result if such exists
    % Otherwise choose the solution final point

    % Reconstruct full y
    yFull = assembleY(yFree);
    
    % Best feasible logic: output.bestfeasible.x is in REDUCED coordinates now
    y_last = yFree;
    T_last = timeFun(y_last);
    v_last = feasFun(y_last);
    
    if ~isempty(output.bestfeasible)
        y_bf = output.bestfeasible.x;
        T_bf = timeFun(y_bf);
        v_bf = feasFun(y_bf);
    
        if (v_bf <= feasTol && (v_last > feasTol || T_bf < T_last)) || ...
           (v_bf > feasTol && v_last > feasTol && v_bf < v_last)
            yFree = y_bf;
            yFull = assembleY(yFree);
        end
    end
    
    % Report
    T_init = timeFun(yInitFree);
    T_selected = timeFun(yFree);
    fprintf("T_Initial=%.3f  TSelected=%.3f  dT=%.3f Speedup=%2.2f%% \n", ...
        T_init, T_selected, T_selected-T_init, 100*(1-T_selected/T_init));
    
    % Scale back to control points
    ctrlPnts = yFull .* x_scale;
end
