function [ctrlPnts] = Reduced_NonlinSquaredJerkConveyorXYScaledOutFcn(VxConveyor, TangentsX, kinematicSettings, FeedCurveDegree, Q, V, A, J, kntVec, evalPoints, ctrlInit, ctrlEnd, initPnt, mode, objective, hessian)
%% FeedrateNLSolve - formulate and solve the nonlinear feedrate optimization problem
% with squared jerk inequality.
%% COMMENTARY:
% Squaring the jerk inequality makes the constraint into a cubic constraint
% in the parameters (control points). This leads to more stable constraint
% gradients and hessian
% -------------------------------------------------------------------------
%% INPUT:
%   kinematicSettings           - Contains definitions of 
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
%   mode                        - char vector. One of:
%                                 'zero', 'conn'
%   objective                   - char vector. One of:
%                                 't_min', 'q_max'
%   hessian                     - char vector. One of:
%                                  'analytic', 'lbfgs'  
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
    nConstraints = 6*nEvalPoints;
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
    b_j = JerkAxialSquaredRhsXY(nEvalPoints,...
        1.0.*kinematicSettings.JMax);

    %% Scale coefficient 
    % We aim to scale the input variables so they lie in [0,1]
    x_scale = FCmd.^2;

    %% Starting point
    yInit = initPnt./x_scale;

    %% Lower and upper bounds
    lb = ones(nCtrlPoints,1).*(kinematicSettings.FMin.^2)./x_scale;
    ub = 1.*ones(nCtrlPoints,1); 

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
    yInitFree = min(max(yInitFree, lb_free + 1e-14), ub_free - 1e-14);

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
    Qrep = repelem(Q, 2, 1);    

    %% Nonlinear constraints
    nonlin_con = @(y)JerkSquaredNonlinConstraintGradScaled(...
        y,...
        x_scale,...
        Qrep,...
        J,...
        b_j, ...
        1);

    % Check strict feasibility
    % This is not necessarily an error, because small infeasibilities
    % will ocurr, but can/should be inspected if occurring often 
    % OR prevents the NL optimization from converging
    [init_con_error,~,~,~] = nonlin_con(yInit);
    nonlin_con_tol = 1e-2;
    if(any(init_con_error>nonlin_con_tol))
        warning(['Initial point of NL not strictly feasible!',' Max constraint error: ', num2str(max(init_con_error))]);
    end

    nonlin_free = @(yFree) nonlinWrapped(yFree, assembleY, idxFree, nonlin_con);
    
    %% Objective function
    
    % Prerequisite for computing integrals of f(q) using Gauss-Legendre quadrature
    
    % Gauss-Legendre quadrature degrees typically used 
    % for smooth functions in literature range from 8 to 12
    % Degree 8 leads to divergence in some cases
    % Increasing degree beyond 12 typically has negligible influence on the 
    % total time 
    glDegree = 12;
    [weights, pnts, spans] = GLQuadratureOnKnotVector(kntVec, FeedCurveDegree, glDegree);  
    basisDers = basisfunder_vec(spans, FeedCurveDegree, pnts, kntVec, 2);
    Q_L = SplineValueMatrixSparse(FeedCurveDegree, basisDers, spans, nCtrlPoints);
        
    % Minimize time: Minimize T=int(1/sqrt(q+int_delta),0,L)
    Q_L(isnan(Q_L)) = 0;
    int_delta = 1e-9; % (kinematicSettings.FMin*1e-1)^2;

    if(strcmp(mode, 'lp_init') | strcmp(mode, 'zero') | strcmp(mode, 'conn'))

        if(strcmp(objective, 't_min'))

            % Minimize int_0^L(1/sqrt(q(s))ds)
            [init_time,~] = ObjectiveFunctionIntegralInverseSquaredRootWithScale(yInit,weights,Q_L,int_delta,x_scale,1);
            init_time = max(init_time,1e-9); % Guard against numerical issues with tiny values
            kappa = 3*6*nEvalPoints; 
            mult_factor = kappa/init_time;
            objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
            y, weights, Q_L, int_delta, x_scale, mult_factor);

        elseif(strcmp(objective, 'q_max'))
            
            % Maximize int_0^L(q(s)ds)
            w_bspline_integrals = ComputeBSplineBasisIntegrals(kntVec,FeedCurveDegree);
            objective_fnc = @(y)ObjectiveFunctionIntegralOfQ(y,-transpose(w_bspline_integrals),x_scale,1);
            initial_val = abs(objective_fnc(ones(size(yInit))));
            kappa = 3*6*nEvalPoints; 
            mult_factor = kappa/initial_val;
            objective_fnc = @(y)ObjectiveFunctionIntegralOfQ(y,-transpose(w_bspline_integrals),x_scale,mult_factor);
        else
            error("Reduced_NonlinSquaredJerkConveyorXYScaledOutFcn: Invalid objective option. The objective options are: 't_min' and 'q_max'");
        end

        % % !!! FOR COMPARISON OF THE EFFECT OF OBJECTIVE SCALING ON LBFGS
        % ONLY !!!
        % [init_time,~] = ObjectiveFunctionIntegralInverseSquaredRootWithScale(yInit,weights,Q_L,int_delta,x_scale,1);
        % init_time = max(init_time,1e-9); % Guard against numerical issues with tiny values
        % kappa = 3*6*nEvalPoints; %1e4;
        % mult_factor = 1; %kappa; % Drop the multiplications
        % mult_factor = min(max(mult_factor, 1e3), 1e6);
        % objective_fnc = @(y)ObjectiveFunctionIntegralInverseSquaredRootWithScale( ...
        % y, weights, Q_L, int_delta, x_scale, mult_factor);
    else
        error("Not implemented for other modes than: lp_init, zero or conn ");
    end

    objective_free = @(yFree) objWrapped(yFree, assembleY, idxFree, objective_fnc);

    %% Hessian of the Lagrangian
    if(strcmp(objective, 't_min'))

        hess_fcn = @(yFree,lambda) hessJerkLagrangianFree( ...
            yFree, lambda, assembleY, idxFree, ...
            weights, Q_L, int_delta, x_scale, mult_factor, ...
            Qrep, J, b_j, 1);
    elseif(strcmp(objective, 'q_max'))

        hess_fcn = @(yFree,lambda) hessJerkLagrangianLinearObjectiveFree( ...
            yFree, lambda, assembleY, idxFree, ...
            weights, Q_L, int_delta, x_scale, mult_factor, ...
            Qrep, J, b_j, 1);
    else
         error("Reduced_NonlinSquaredJerkConveyorXYScaledOutFcn: Invalid objective option. The objective options are: 't_min' and 'q_max'");
    end
    %% OUTPUT FCN Definition

    % Constraint tolerance limit (constraints are rescaled to be O(1), i.e. units: percent of constraint limits)
    feasTol = 1e-4;             

    % Returns current solution time 
    timeFun = @(yFree) objective_fnc(assembleY(yFree));
    
    % Computes maximum constraint violation across: 
    % linear eq and ineq & nonlinear ineq
    feasFun = @(yFree) maxViolationAll(yFree, A_lin_free, b_lin_free, A_eq, b_eq, lb_free, ub_free, nonlin_free);

    %% FMINCON OPTIM OPTIONS    
    if(strcmp(hessian, 'analytic'))
        fminconOptions = optimoptions(...
        'fmincon', ...                           
        'HonorBounds', true, ...                 % 'true' ensures that bound constraints are satisfied at every iteration   
        'Algorithm','interior-point',...         % 'interior-point' best for large scales problems, can make use of sparsity. 'sqp' is much faster, but uses full matrices which makes it memory intensive
        'SpecifyObjectiveGradient', true, ...    % Indicate gradient comes from the objective function
        'SpecifyConstraintGradient', true, ...   % Nonlinear constraint gradient computed analytically by a provided function 
        'HessianFcn', hess_fcn, ...              % Analytic Hessian. Analytic Hessian is essential to increase convergence speed
        'ScaleProblem', false,...                % Turn automatic scalling off - problem scaled manually. Automatic scaling changes the meaning of tolerances
        'StepTolerance', 1e-14,...               % Intentionally low to avoid quitting early   
        'OptimalityTolerance', 1e-8,...          % Size of gradient projection onto feasible set (set low to avoid early quitting)  
        'ConstraintTolerance', feasTol,...       % Because constraints are normalized, this can be interpreted as percentage of constraint limit. Zero == strictly feasible
        'Display', 'iter',...                    % For debugging use 'iter'. For production use 'final' or 'off'. 
        'UseParallel', false, ...                % Parallel computation is only used in objective gradient estimation (we provide it explicitly)      
        'MaxIterations', 2000, ...               % Maximum allowable number of solver iterations
        'MaxFunctionEvaluations', Inf);          % Maximum allowable number of objective function evaluations    

    %% !!! FOR COMPARISON WITH ANALYTIC APPROACH ONLY!!
    elseif(strcmp(hessian, 'lbfgs'))
        warning("WARNING: The 'lbfgs' optimization may take several hours! ");
        if(~strcmp(objective, 't_min'))
            warning("Reduced_NonlinSquaredJerkConveyorXYScaledOutFcn: 'lbfg Hessian option currently tested only with time minimization'");
        end

        fminconOptions = optimoptions(...
        'fmincon', ...                               
        'HonorBounds', true, ...                 % 'true' ensures that bound constraints are satisfied at every iteration   
        'Algorithm','interior-point',...         % 'interior-point' best for large scales problems, can make use of sparsity. 'sqp' is much faster, but uses full matrices which makes it memory intensive
        'SpecifyObjectiveGradient', true, ...    % Indicate gradient comes from the objective function
        'SpecifyConstraintGradient', true, ...   % Nonlinear constraint gradient computed analytically by a provided function 
        'HessianApproximation', 'lbfgs', ...     % Recommended by MATLAB for Hessian approximation of large scale problems
        'ScaleProblem', false,...                % Turn automatic scalling off - problem scaled manually. Automatic scaling changes the meaning of tolerances
        'StepTolerance', 1e-14,...               % With lbfgs the initialization ocassionally causes 1e-13 steps   % Intentionally low to avoid quitting early   
        'OptimalityTolerance', 1e-8,...          % Use higher tolerance for verification 1e-8   % Size of gradient projection onto feasible set (set low to avoid early quitting)  
        'ConstraintTolerance', feasTol,...       % Because constraints are normalized, this can be interpreted as percentage of constraint limit. Zero == strictly feasible
        'Display', 'iter',...                    % For debugging use 'iter'. For production use 'final' or 'off'. 
        'UseParallel', false, ...                % Parallel computation is only used in objective gradient estimation (we provide it  explicitly)      
        'MaxIterations', 10000, ...               % Maximum allowable number of solver iterations - increase to give this version as much chance as possible
        'MaxFunctionEvaluations', Inf);          % Maximum allowable number of objective function evaluations
    else
        error("Reduced_NonlinSquaredJerkConveyorXYScaledOutFcn: 'Invalid hessian option. The options are: 'analytic' and 'lbfgs'");

    end
               
    %% FMINCON SOLVER RUN
    [yFree,yfval,exitflag,output] = fmincon(...
    objective_free, ...                             % Objective function
    yInitFree, ...                                      % Optimization starting point    
    A_lin_free, ...                                      % Linear part constraint matrix        
    b_lin_free, ...                                      % Linear part right hand side    
    A_eq, ...                                        % Equality constraint matrix    
    b_eq, ...                                        % Equality constraint right hand side
    lb_free, ...                                         % Input lower bound
    ub_free, ...                                         % Input upper bound    
    nonlin_free, ...                                 % Nonlinear constraints function & gradient
    fminconOptions);                                % Solver settings    

    global nl_iters nl_obj_evals num_nl_eval_constraints num_lin_eval_constraints obj_vals

    nl_iters = [nl_iters, output.iterations]; 
    nl_obj_evals = [nl_obj_evals, output.funcCount]; 
    num_nl_eval_constraints = [num_nl_eval_constraints, 2*nEvalPoints];
    num_lin_eval_constraints = [num_lin_eval_constraints, 4*nEvalPoints];
    obj_vals = [obj_vals, yfval];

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
    
    % Report - debugging purpose only
    % T_init = timeFun(yInitFree);
    % T_selected = timeFun(yFree);
    % fprintf("T_Initial=%.3f  TSelected=%.3f  dT=%.3f Speedup=%2.2f%% \n", ...
    %     T_init, T_selected, T_selected-T_init, 100*(1-T_selected/T_init));
    
    % Scale back to control points
    ctrlPnts = yFull .* x_scale;
end