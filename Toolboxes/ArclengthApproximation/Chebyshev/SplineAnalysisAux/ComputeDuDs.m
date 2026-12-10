function [dUdS] = ComputeDuDs(nurbsCurve, uVals)
%COMPUTEDUDS Summary of this function goes here
%   Detailed explanation goes here

       [~, ders] = nurbsCurve.DeriveCurve(numel(uVals), reshape(uVals, 1, []),1);
       derNorms = vecnorm(squeeze(ders(:,2,:)));

       dUdS = 1./derNorms;

       dUdS  = reshape(dUdS,[],1);
end

