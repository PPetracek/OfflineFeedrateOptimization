function [curve] = SpapsFitPointwiseTol(samples,tol_fit)
%SPAPSFITPOINTWISETOL Fit a spaps curve to a polyline so that the maximum
% closest-point distance from the input polyline to a sampled-polyline 
% approximation of the fitted spline is below tolerance.
%% NOTES:
% Uses the MATLAB spaps function with a binary search on the provided
% tolerance. The polyline approximation is constructed by evaluating the
% spline at N Chebyshev points in each knot span, where N = degree of the
% spline curve
%% INPUT:
%   samples             Nx3 matrix of polyline vertices 
%   tol_fit             Positive scalar - maximal allowed geometric
%                       closest-point deviation from the input polyline to
%                       the sampled-polyline approximation of the spline
% -------------------------------------------------------------------------
%% OUTPUT:
%   curve               A B-spline struct
%                       A smoothing curve constructed using the spaps
%                       function
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    tol_low = tol_fit;
    tol_high = 10*tol_low;
    tol_delta_min = 1e-5;

    max_iter = 30;
    i_iter = 0;

    % The binary search is predicated on the assumption that lower spaps
    % fitting tolerance leads to lower distance from the approximation
    % polyline. 
    % This is generally true, but is not strictly guaranteed
    while (tol_high-tol_low)>tol_delta_min
    
        i_iter = i_iter + 1;
        
        if(i_iter>max_iter)
            warning('SpapsFitPointwiseTol:MaxIter', ...
                    'Exhausted maximal number of iterations: %d.', ...
                    max_iter);
            break;
        end
        
        disp(['Spaps fitting iter: ', num2str(i_iter)]);
        tol_mid = (tol_low + tol_high)/2;
    
        % Fit spline 
        curve = SpapsFit(samples, tol_mid);
        % Evaluate
        sp_vals = SpapsEvalAtChebyshevPoints(curve);

        % Find the distances of the samples points from the polyline defined by
        % sp_vals
        [~, dist] = ClosestPointPolylineToPolyline(sp_vals(:,1:2),samples(:,1:2));
    
        max_dist = max(abs(dist));
        % If the achieved deviation is within target, 
        % try a larger INTERNAL smoothing tolerance.
        % Among the acceptable fits, find the smoothest one
        if (max_dist <= tol_fit)
            
            tol_low = tol_mid;
            
            % Stop early if an admissible fit is found whose achieved 
            % deviation is sufficiently close to the target tolerance.
            if(max_dist > 0.97*tol_fit)
                break;
            end
        else
            tol_high = tol_mid;
        end
    end
    
    % Return final curve
    curve = SpapsFit(samples, tol_low);
end

