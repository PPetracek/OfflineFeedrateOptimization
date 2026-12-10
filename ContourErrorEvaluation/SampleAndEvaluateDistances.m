function [PosSampled, ProjectionPoints, Distances, Arclengths] = SampleAndEvaluateDistances(Pos1,Pos2, delta)
%SAMPLEANDEVALUATEDISTANCES Summary of this function goes here
%   Detailed explanation goes here
%% IMPLEMENTATION:

    [PosSampled, Arclengths] = SamplePolylineByArclength(Pos1, delta);
    [ProjectionPoints, Distances] = ClosestPointPolylineToPolyline(Pos2, PosSampled);
end

