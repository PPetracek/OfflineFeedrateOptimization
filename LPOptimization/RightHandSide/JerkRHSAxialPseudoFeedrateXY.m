function [rightHand] = JerkRHSAxialPseudoFeedrateXY(dimension, JMax, pseudoFeedrateVals)
%JERKRHSAXIALPSEUDOFEEDRATE Create a right hand side for the jerk part of
%the LP formulation with pseudo jerk. This only considers axial limitation
%on jerk, not path limitations
%% IMPLEMENTATION:
    rightHand = zeros(2*2*dimension,1);

    % Offset from zero to avoid Infs or NaNs
    epsilon = 1e-14;

    for i=1:dimension
        %Positive part 
        rightHand(2*i - 1,1) = JMax(1,1)*(1/max(epsilon,1+sqrt(pseudoFeedrateVals(i))));
        rightHand(2*i    ,1) = JMax(1,2)*(1/max(epsilon,1+sqrt(pseudoFeedrateVals(i))));
        %Negative part 
        rightHand(2*dimension + 2*i - 1,1) = JMax(1,1)*(1/max(epsilon,1+sqrt(pseudoFeedrateVals(i))));
        rightHand(2*dimension + 2*i    ,1) = JMax(1,2)*(1/max(epsilon,1+sqrt(pseudoFeedrateVals(i))));
    end
end
