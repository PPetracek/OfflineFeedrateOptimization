function [curve, bestTol, maxDistFinal] = SpapsFitPointwiseTolWeighted(samples, tol_fit, sampleWeights)

    if nargin < 3 || isempty(sampleWeights)
        sampleWeights = ones(size(samples,1),1);
    end

    tol_low = tol_fit;
    tol_high = 10*tol_low;
    tol_delta_min = 1e-5;

    max_iter = 30;
    i_iter = 0;

    while (tol_high-tol_low) > tol_delta_min

        i_iter = i_iter + 1;

        if i_iter > max_iter
            warning('SpapsFitPointwiseTol:MaxIter', ...
                    'Exhausted maximal number of iterations: %d.', ...
                    max_iter);
            break;
        end

        tol_mid = (tol_low + tol_high)/2;

        curve = SpapsFit(samples, tol_mid, sampleWeights);
        sp_vals = SpapsEvalAtChebyshevPoints(curve);

        [~, dist] = ClosestPointPolylineToPolyline(sp_vals(:,1:2), samples(:,1:2));
        max_dist = max(abs(dist));

        if max_dist <= tol_fit
            tol_low = tol_mid;

            if max_dist > 0.97*tol_fit
                break;
            end
        else
            tol_high = tol_mid;
        end
    end

    curve = SpapsFit(samples, tol_low, sampleWeights);
    sp_vals = SpapsEvalAtChebyshevPoints(curve);
    [~, dist] = ClosestPointPolylineToPolyline(sp_vals(:,1:2), samples(:,1:2));
    maxDistFinal = max(abs(dist));
    bestTol = tol_low;
end

