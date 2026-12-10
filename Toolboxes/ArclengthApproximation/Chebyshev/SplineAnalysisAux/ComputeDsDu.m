function [dSdU] = ComputeDsDu(nurbsCurve, uVals)
%COMPUTEDUDS Summary of this function goes here
%   Detailed explanation goes here

       [~, ders] = nurbsCurve.DeriveCurve(numel(uVals), reshape(uVals, 1, []),1);
       derNorms = vecnorm(squeeze(ders(:,2,:)));

       dSdU = derNorms;
       dSdU  = reshape(dSdU,[],1);
end