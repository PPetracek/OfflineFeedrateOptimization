function stop = stopOnFeasThenTime(x, optimValues, state, timeFun, feasFun, feasTol, feasGateTol, ...
                                  relTol, absTol, stallIters, settleIters, maxInfeasStallIters)
%STOPONFEASTHENTIME -Robust termination for segment-wise constrained NLP:
%   Phase 1: drive feasibility (don't stop on time)
%   Phase 2: once feasible, stop when best feasible time stalls
%   For details on the required form of fmincon output functions see:
%   https://www.mathworks.com/help/optim/ug/output-function.html
%   -----------------------------------------------------------------------
%% INPUTS:
%   timeFun  :              returns TRUE time (objective result) 
%   feasFun  :              returns max normalized violation (0 feasible)
%   feasTol  :              final accept tolerance (usually ConstraintTolerance)
%   feasGateTol :           stricter tolerance to *enter* phase 2 (e.g. 0.5*feasTol)
%   relTol/absTol :         meaningful time improvement thresholds
%   stallIters :            iterations without time improvement before stopping
%   settleIters :           iterations to wait after first becoming feasible
%   maxInfeasStallIters :   stop if infeasibility doesn't improve for too long (optional)
% -------------------------------------------------------------------------

    persistent phase bestT stallCount bestV infeasStallCount becameFeasIter

    stop = false;

    switch state
        case 'init'
            phase = 1;        % 1=feasibility, 2=time refinement
            bestT = inf;
            stallCount = 0;
            bestV = inf;
            infeasStallCount = 0;
            becameFeasIter = -inf;

        case 'iter'

            iter = optimValues.iteration;
            v = feasFun(x);

            % ---------- Phase 1: Feasibility ----------
            if phase == 1
                % Track best infeasibility
                if v < bestV - 1e-6*max(bestV,1)   % small improvement threshold
                    bestV = v;
                    infeasStallCount = 0;
                else
                    infeasStallCount = infeasStallCount + 1;
                end

                % Switch to Phase 2 (time refinement) only when we're comfortably feasible
                if v <= feasGateTol
                    phase = 2;
                    becameFeasIter = iter;
                    bestT = inf;       % reset time tracking
                    stallCount = 0;
                else
                    % Optional: if feasibility is not improving for a long time, stop
                    if infeasStallCount >= maxInfeasStallIters
                        stop = true;
                    end
                end
                
                % Return if we were in phase 1 at the start of iteration
                return;
            end

            % ---------- Phase 2: Time refinement ----------
            % We only enter this part if phase==2 
            % (otherwise we return at the end of previous block)
            
            % Give solver time to settle after feasibility is reached
            if iter - becameFeasIter < settleIters
                return;
            end

            % If we become notably infeasible again, pause time-based stopping
            if v > feasTol
                return;
            end

            % Track best feasible time
            T = timeFun(x);

            thresh = max(relTol * max(bestT,1), absTol);
            if (bestT - T) >= thresh
                bestT = T;
                stallCount = 0;
            else
                stallCount = stallCount + 1;
            end

            if stallCount >= stallIters 
                stop = true;
            end

        case 'done'
            % nothing
    end
end