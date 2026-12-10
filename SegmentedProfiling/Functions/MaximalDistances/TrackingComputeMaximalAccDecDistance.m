function L = TrackingComputeMaximalAccDecDistance(VMax, AMax, JMax, alpha_v, alpha_a, alpha_j, epsilon_tracking)
%TRACKINGCOMPUTEMAXIMALACCDECDISTANCE Maximum axial 0 -> VMax -> 0 distance.
%   L = TrackingComputeMaximalAccDecDistance(VMax,AMax,av,aa,e)
%   uses the original velocity/acceleration tracking estimate.
%
%   L = TrackingComputeMaximalAccDecDistance(VMax,AMax,av,aa,e,aj,JMax)
%   fits a symmetric S-curve satisfying |av*v + aa*a + aj*j| <= e
%   and the axial acceleration and jerk limits. Omit JMax or use Inf
%   for tracking with no independent mechanical jerk limit.
%
%   Only the first numel(av) axes are evaluated, with unit axis-to-path
%   mapping as in the original estimator. VMax contains axial target
%   speeds [mm/s]. AMax and JMax use mm/s^2 and mm/s^3, respectively.
%   av, aa and aj have units s, s^2 and s^3. The limit e is in mm.
%   e and JMax may be scalar or axial vectors. aj can be a scalar shared
%   by all tracked axes or have one entry per tracked axis.

    nAxis = numel(alpha_v);
    assert(numel(alpha_a) == nAxis, ...
        'alpha_v and alpha_a must have the same number of elements.');
    assert(numel(VMax) >= nAxis && numel(AMax) >= nAxis, ...
        'VMax and AMax must contain a value for each tracked axis.');
    if nargin < 7 || isempty(JMax)
        JMax = Inf;
    end
    useJerkModel = all(~isinf(JMax));
    if useJerkModel && isempty(alpha_j)
        alpha_j = 0;
    end
    if isscalar(epsilon_tracking)
        epsilon_tracking = repmat(epsilon_tracking,1,nAxis);
    end
    assert(numel(epsilon_tracking) >= nAxis, ...
        'Supply a tracking limit for every tracked axis.');
    if useJerkModel
        if isscalar(alpha_j)
            alpha_j = repmat(alpha_j,1,nAxis);
        end
        if isscalar(JMax)
            JMax = repmat(JMax,1,nAxis);
        end
        assert(numel(alpha_j) == nAxis && numel(JMax) >= nAxis, ...
            'Check the number of jerk coefficients and axial jerk limits.');
    end

    lengths = zeros(1,nAxis);
    for i = 1:nAxis
        if useJerkModel
            lengths(i) = TrackingComputeAxialAccDecDistance(VMax(i),AMax(i), ...
                alpha_v(i),alpha_a(i),epsilon_tracking(i),1,alpha_j(i),JMax(i));
        else
            lengths(i) = TrackingComputeAxialAccDecDistance(VMax(i),AMax(i), ...
                alpha_v(i),alpha_a(i),epsilon_tracking(i),1);
        end
    end
    L = max(lengths);
end
