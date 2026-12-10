function [curve, weights, history] = SpapsFitPointwiseTolAdaptive( ...
    samples, tol_fit, A, wEnd, wSmooth, maxOuter)
% Fit planar CNC samples with a smoothing spline and adaptive spatial weights.
% tol_fit is in the coordinate units of samples. The acceptance test is the
% maximum distance from an input XY vertex to the sampled spline polyline.
% Output weights and the last history entry correspond to the returned curve.

    if nargin < 3 || isempty(A),        A = 100;       end
    if nargin < 4 || isempty(wEnd),     wEnd = 0.1;    end
    if nargin < 5 || isempty(wSmooth),  wSmooth = 0.02; end
    if nargin < 6 || isempty(maxOuter), maxOuter = 25; end

    validateattributes(samples, {'numeric'}, {'2d','real','finite'});
    validateattributes(tol_fit, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(A, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(wEnd, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(wSmooth, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(maxOuter, {'numeric'}, {'scalar','integer','positive','finite'});
    if size(samples,2) < 2 || size(samples,1) < 2
        error('SpapsFitPointwiseTolAdaptive:InvalidSamples', ...
              'Supply at least two samples with X and Y coordinates.');
    end

    lengths = [0; cumsum(sqrt(sum(diff(samples,1,1).^2,2)))];
    if lengths(end) == 0
        error('SpapsFitPointwiseTolAdaptive:DegenerateInput', ...
              'The input polyline has zero total length.');
    end
    s = lengths / lengths(end);
    xy = samples(:,1:2);
    keep = [true; diff(s) > 1e-12];

    weights = 1 + A * (exp(-(s/wEnd).^2) + exp(-((1-s)/wEnd).^2));
    weights = weights / mean(weights);
    history = struct();
    for k = 1:maxOuter
        [curve, bestTol, dist] = fitWithWeights(s, xy, keep, tol_fit, weights);
        maxDist = max(dist);
        rho = dist / tol_fit;
        history.maxDist(k,1) = maxDist;
        history.bestTol(k,1) = bestTol;
        history.weights{k,1} = weights;
        history.rho{k,1} = rho;
        history.dist{k,1} = dist;

        % Keep the original initial redistribution pass.
        if k == maxOuter || (k > 1 && maxDist <= tol_fit)
            return
        end

        updated = weights .* min(max(1 + rho - 0.90, 0.10), 10);
        if wSmooth > 0
            for i = 1:numel(s)
                kernel = exp(-0.5*((s-s(i))/wSmooth).^2);
                weights(i) = sum(kernel.*updated) / sum(kernel);
            end
        else
            weights = updated;
        end
        weights = weights / mean(weights);
    end
end

function [curve, lo, dist] = fitWithWeights(s, xy, keep, target, weights)
    sites = s(keep).';
    values = xy(keep,:).';
    w = weights(keep).';
    w = w / mean(w);

    % Preserve the original upper search limit. Anchor the search at a
    % fit that passes the geometric test, tightening it first if needed.
    hi = 10 * target;
    [trial, d] = evaluateFit(hi);
    if max(d) <= target
        curve = trial;
        lo = hi;
        dist = d;
        return
    end

    lo = target;
    [curve, dist] = evaluateFit(lo);
    if max(dist) > target
        hi = lo;
        lo = 0;
        [curve, dist] = evaluateFit(lo);
        if max(dist) > target
            error('SpapsFitPointwiseTolAdaptive:InterpolationLimit', ...
                  'Interpolating fit gives %.9g, above the requested %.9g.', ...
                  max(dist), target);
        end
    end

    resolution = min(1e-5, 0.002*target);
    while hi-lo > resolution
        mid = (hi+lo)/2;
        [trial, d] = evaluateFit(mid);
        worst = max(d);
        if worst <= target
            lo = mid;
            curve = trial;
            dist = d;
            if worst >= 0.97*target
                break
            end
        else
            hi = mid;
        end
    end

    function [sp, distances] = evaluateFit(scale)
        % Weighted sum of squared coordinate residuals has budget scale^2.
        sp = spaps(sites, values, scale^2, w, 2);
        distances = samplePolylineDistances(sp, s, xy);
    end
end

function distances = samplePolylineDistances(curve, s, xy)
    % Include the input parameters and knots as well as the original
    % Chebyshev nodes. This also includes both curve endpoints.
    degree = curve.order - 1;
    nodes = GetKnotVectorChebyshevPointsPerSpan(degree, degree, curve.knots);
    [u, ~, map] = unique([s; nodes(:); curve.knots(:)]);
    vertices = fnval(curve, u.').';
    delta = diff(vertices,1,1);
    lenSq = sum(delta.^2,2);
    usable = (lenSq > 0);
    segStart = vertices(1:end-1,:);
    segEnd = vertices(2:end,:);
    boxMin = min(segStart(usable,:), segEnd(usable,:));
    boxMax = max(segStart(usable,:), segEnd(usable,:));
    segStart = segStart(usable,:);
    delta = delta(usable,:);
    lenSq = lenSq(usable);

    % The vertex at the input parameter gives a known upper bound. Any
    % closer segment must intersect the bounding square of this radius.
    offset = xy - vertices(map(1:numel(s)),:);
    distances = sqrt(sum(offset.^2,2));
    for i = 1:numel(s)
        p = xy(i,:);
        radius = distances(i);
        candidates = all(boxMin <= p+radius & boxMax >= p-radius, 2);
        if radius == 0 || ~any(candidates)
            continue
        end
        v = delta(candidates,:);
        r = p - segStart(candidates,:);
        fraction = sum(r.*v,2) ./ lenSq(candidates);
        fraction = min(1, max(0, fraction));
        residual = r - fraction.*v;
        distances(i) = min(radius, sqrt(min(sum(residual.^2,2))));
    end
end
