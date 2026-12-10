function [RightHandSide] = VelAccRhsApproxLimit(dimension,FHigh,VCmd,AMax,ATot)
%VelAccRhsSimple - Assemble acceleration and velocity part of Right hand side vector in LP (Simple version)
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of vector b representing acceleration and velocity constraint. This
% function returns the simple version of b, only with machine limits and 0
% toolpath accleration at the begining and end.
%% INPUT:  
% dimension     - Dimension of optimization problem. This corresponds to the number of control points of spline curve representing the velocity profile.  
% VMax          - Axis velecity limits [x y z] in [mm/s]
% VCmd          - Programed toolpath velocity in [mm/s]
% AMax          - Axis acceleration limits [x y z] in [mm/s^2]
% ATot          - Toolpath acceleration limit in [mm/s^2]
%% OUTPUT: 
% RightHandSide - Vector b containig only velocity and acceleration constraints.

%% IMPLEMENTATION:
    %ATot2=0;
    ATot2=ATot;

    RightHandV = [];

    for i = 1:dimension
        RightHandV = [RightHandV;[FHigh(i).^2;FHigh(i).^2; VCmd.^2]];
    end

    RightHandA = [[AMax' ; ATot2] ; repmat([ AMax' ; ATot] ,dimension-2,1) ; [AMax' ; ATot2] ; [AMax' ; ATot2] ; repmat([ AMax' ; ATot], dimension-2, 1) ; [AMax' ; ATot2]];

    RightHandSide = [RightHandV;RightHandA];
    %RightHandSide=[ repmat([VMax'.^2 ; VCmd.^2],dimension,1) ; [AMax' ; ATot2] ; repmat([ AMax' ; ATot] ,dimension-2,1) ; [AMax' ; ATot2] ; [AMax' ; ATot2] ; repmat([ AMax' ; ATot], dimension-2, 1) ; [AMax' ; ATot2]];
end