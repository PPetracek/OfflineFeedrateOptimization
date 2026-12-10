function [rightHandSide] = VelRhsConveyorApproxLimit(TangentsX, VMaxAxial, VXConveyor, FMax)
%VELRHSCONVEYORAPPROXLIMIT Construct a right hand side constraints for the
%velocity part of the LP solution, where the constant velocity 
% of the conveyor in the X-axis direction is accounted for.
%   Detailed explanation goes here
%% NOTES:
% We have the following inequality:
%
% |r'(s)*f + V_conveyor| <= VMaxAxial_X, f >= 0
%
% By squaring we get:  
%
% (r')^2*f^2 + 2*r'*V_conveyor*f + V_conveyor^2-VMaxAxial_X^2 <= 0
% f >= 0
%
% This is a quadratic with nonnegative leading coefficient so the 
% inequality is satisfied between the two roots
%
% To calculate the roots we have:
%
% a = (r')^2
% b = 2*r'*V_conveyor
% c = V_conveyor^2-VMaxAxial_X^2
%
% Furthermore, because the quadratic has a positive leading coefficient
% and we assume c = V_conveyor^2-VMaxAxial_X^2 < 0 
% (otherwise there is no feasible solution because 
% the X-axis can never 'catch up' with the conveyor)
% The quadratic has two real roots, one positive and one negative
% Only the positive root actively limits the solution, because we
% assume that f>0.
%% INPUTS:
% TangentsX
% VMaxAxial
% VXConveyor
% FMax
% -------------------------------------------------------------------------
%% OUTPUTS:
% rightHandSide         - 
%
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    rightHandSide = [];

    assert(abs(VMaxAxial(1))>abs(VXConveyor), ...
        ['Conveyor velocity is higher than maximal X-axis velocity. ' ...
        'No feasible solution can be found']);
    dimension = numel(TangentsX);

    % Find indices of collocation points with negligible X-axis tangent
    % The limit of these points will be set to Inf
    eps_tx_zero = 1e-9;
    I_tx_zero = (abs(TangentsX)<eps_tx_zero);

    % Find the roots of the quadratic
    a = TangentsX.^2;
    b = 2*TangentsX.*VXConveyor;
    c = VXConveyor^2-VMaxAxial(1)^2;

    DSqrt = sqrt(max(0,b.^2- 4*a*c)); % Check for numerical instability around points where a ~ 0
    Roots = (-b+DSqrt)./(2*a); % Taking the only positive root (that is guaranteed to exist)
    
    Roots(isnan(Roots)) = Inf;
    Roots(isinf(Roots)) = Inf; 
    Roots(I_tx_zero) = Inf; % The points with negligible X-axis tangent do not limit velocity
    
    % Apply the inequality f>=0
    % Done to be absolutely sure, but ultimately superfluous
    Roots = max(Roots,0);

    % Now we are in the situation:
    %
    % For a collocation point a_i:
    % 0 <= f(a_i) <= Roots(i)
    %
    % And Roots(k) is nonnegative
    % This means that we can square both inequalities 
    % and express the axial limits as a linear inequality in terms of 
    % squared feedrate q = f^2

    for i = 1 : dimension
        rightHandSide = [rightHandSide;[Roots(i).^2; VMaxAxial(2).^2; FMax(i).^2]];
    end
end

