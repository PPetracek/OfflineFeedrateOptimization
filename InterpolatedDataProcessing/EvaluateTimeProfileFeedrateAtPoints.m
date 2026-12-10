function [Points, E_feed] = EvaluateTimeProfileFeedrateAtPoints(EvalPos, LStart, I_Pos, I_Feed, I_Arclengths)
%EVALUATETIMEPROFILEATPOINTS Given an interpolator output and a sequence
%of points on (or very close) to a curve, evaluate F A J in these points 
%The points are projected onto the closes linear segement on the
%interpolated output and FAJ values are evaluated as a convex
%combination of values at the endpoints of this segment
%% INPUT:
% EvalPos           - nPoints*dim (dim = 2 or 3)                     
%                     Points to be projected onto the path
%                     EVALPOS ARE ASSUMED TO BE SUCH THAT THE ARCLENGTH
%                     OF THEIR PROJECTIONS ARE INCREASING!
%                     (in other words, we move on along the curve, never
%                      going backwards)  
%
% LStart            - approximate arclength corresponding to the projection
%                     of the first EvalPos point onto the piecewise linear                         
%                     path defined by I_Pos
%                     This is necessary to avoid incorrect projections near  
%                     points of intersection  
%
% I_Pos             - nPointsI*dim
%                     Points of the path we project onto
%                     
% I_Feed            - nPointsI*dim
%                     Axial velocity at points of I_Pos
%
% I_Arclengths      - nPointsI*1
%                     The arclengths of I_Pos measured from the start 
%                     of the path  
% -------------------------------------------------------------------------
%% OUTPUT:
% Points            - nPoints * dim
%                     The corresponding projections of EvalPos onto  
%                     the I_Pos path  
%
% E_feed            - nPoints * dim
%                     The axial feedrates at Points  
%                     Obtained by linear interpolation of I_Feed values   
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    % Number of points and segments
    numEval = size(EvalPos, 1);
    numSegments = size(I_Pos, 1) - 1;
    numDims = size(I_Pos,2);

    % Find the index of the first I_Pos with arclength at least
    % LStart

    first_ipos_idx = find(I_Arclengths>=LStart,1,"first");
    if(isempty(first_ipos_idx))
        error("No point with arclength larger " + ...
            "or equal than LStart was found!");
    end
    
    % Use knnsearch to find the closest vertex in M_pos
    kdtree = KDTreeSearcher(I_Pos);
    
    % Closest vertex indices in I_Pos
    % Search for several closest points. This is required so that we 
    % make sure that we obtain a nondecreasing sequence of indices
    % In other words, we want the projected points to form a sequence that
    % is non-decreasing in arclength. This is not achieved by default 
    % in the neighborhood of points where the curve intersects itself
    nearest_idx = knnsearch(kdtree, EvalPos(:,1:2), ...
        'IncludeTies',true, ...
        'K', 100, ...
        'SortIndices', true);
    
    % Create a nondeacreasing sequence of indices 
    % (avoid issues at intersection points)
    n_indices = zeros(size(EvalPos,1),1);
    last_index = [];
    for i_pos = 1 : size(EvalPos,1)
    
        nearest_i = nearest_idx{i_pos};
        if(i_pos == 1)
            % The start of the curve
            % We look for the point with the smallest index

            % However we also want the arclength of the projected point
            % to be bounded from below by L_Start to avoid projecting
            % to a close point nearer to the path start
            nearest_i = nearest_i(nearest_i>=first_ipos_idx);

            if(isempty(nearest_i))
                error("First point projection returned an empty result.\n" + ...
                    " Check the provided arclength parameter.\n " + ...
                    "This might ocurr when the two paths are not close.");
            end

            n_indices(i_pos) = min(nearest_i);
        else
    
            % The indices are sorted with respect to distance
            % We want to find the index of the closest among found points
            % that does not lie before the selected one
            k = find(nearest_i>=last_index, 1, "first");

            % This might happen at the very end,
            % pick the last point
            if(~isempty(k))
            
                n_indices(i_pos) = nearest_i(k);
            else

                n_indices(i_pos) = last_index;

            end
        end
    
        % Store to use as lower bound in next iteration
        last_index = n_indices(i_pos);
    end
    % ---------------------------------------------------------------------
    
    % Storage for results
    proj_points = zeros(numEval, 2); % Projected points on the polyline
    seg_indices = zeros(numEval, 1); % Segment indices
    t_projections = zeros(numEval, 1);
    
    E_feed = zeros(numEval,numDims);
    
    % Step 2: For each EvalPos, check only nearby segments
    for i = 1:numEval
        p = EvalPos(i, :); % The point to project
        k = n_indices(i); % Closest vertex in M_pos
        
        % Determine candidate segments (ensure valid indices)
        candidates = [];

        if(k==1)
            candidates = [candidates; k];
        end

        if k > 1
            candidates = [candidates; k-1];% Segment [M_pos(k-1), M_pos(k)]
        end

        if k < numSegments
            candidates = [candidates; k]; % Segment [M_pos(k), M_pos(k+1)]
        end

        % Search only in candidate segments
        min_dist = Inf;
        for j = candidates'
            A = I_Pos(j, :);
            B = I_Pos(j+1, :);
            AB = B - A;
            AP = p - A;
            
            % Projection scalar
            t = dot(AP, AB) / dot(AB, AB);
            t = max(0, min(1, t)); % Make sure t is in [0,1]
            
            % Compute projected point
            proj = A + t * AB; 
            % Can be rewritten as (1-t)*A + t*(A + AB) = (1-t)*A + t*B
            % which explains the interpolation of feed below 
            
            % Compute squared distance
            dist_sq = sum((p - proj).^2);
            
            % Update best projection
            if dist_sq < min_dist
                min_dist = dist_sq;
                proj_points(i, :) = proj;
                seg_indices(i) = j;
                t_projections(i) = t;
            end
        end
        feed = (1-t_projections(i)) * I_Feed(seg_indices(i),:) + ...
                  t_projections(i)  * I_Feed(seg_indices(i)+1,:);
        E_feed(i,:) = feed;
    end

    Points = proj_points;
end