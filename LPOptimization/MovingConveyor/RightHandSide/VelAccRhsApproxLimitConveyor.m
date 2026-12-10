function [RightHandSide] = VelAccRhsApproxLimitConveyor(dimension,TangentsX, VXConveyor, FHigh, VmaxAxial, AMax, ATot)
%elAccRhsApproxLimitConveyor - Assemble acceleration and velocity part of 
% theRight hand side vector of the LP formulation for the case of conveyor
% moving in the direction of the X-axis
%% PURPOSE:
% Given the optimization problem max cq s. t. Mq <= b and q>=0, assemble
% part of vector b representing acceleration and velocity constraint. This
% function returns the version of b that assumes the a conveyor is moving
% along the X-axis at a constant speed.
%% INPUT:  
% dimension     - Number of constraint evaluation points.
% TangentsX     - 1 x dimension vector of the x-axis components of toolpath
%                 geometric derivatives at evalution points
% VXConveyor    - Velocity of the conveyor in the X-axis [mm/s]
% FHigh         - dimension x 1 vector of feedrate upper limit at evaluation
%                 points
% VmaxAxial     - 1 x 2 vector of axial velocity limits [mm/s]
% AMax          - Axis acceleration limits [x y z] in [mm/s^2]
% ATot          - Toolpath acceleration limit in [mm/s^2]
%% OUTPUT: 
% RightHandSide - 6*dimension x 1 right hand side of the velocity 
%                 and acceleration LP.
%% IMPLEMENTATION:


    RightHandV = VelRhsConveyorApproxLimit(TangentsX, VmaxAxial, VXConveyor,FHigh);
    RightHandA = [repmat([AMax';ATot],dimension,1); repmat([AMax';ATot],dimension,1)];

    RightHandSide = [RightHandV;RightHandA];
end

