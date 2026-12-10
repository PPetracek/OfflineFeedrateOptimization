function [maxDecelDist] = ComputeMaximalDecelerationDistance(VMax,AMax,JMax)

    nAxis = numel(VMax);
    dists = zeros(1,nAxis);

    for iAxis = 1 : nAxis
        dists(iAxis) = ComputeAxialDecelerationDistance(VMax(iAxis), AMax(iAxis),JMax(iAxis));
    end
    maxDecelDist = max(dists);
end