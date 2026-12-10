function [C_new,K_new] = StitchSegmentsWithCommonPoint(C1, K1, C2, K2, Tau1, Tau2)
%STITCHSEGMENTSWITHCOMMONPOINT Compute knot vector and control points of a
%cubic spline created by connecting two cubic splines 
% where the endpoint of the first spline is the starting point of the
% second spline. It is assumed the splines can be connected with C2
% continuity. If not, this function throws an error
%% INPUT:
% C1                - column vector of control points of the first cubic spline
% K1                - row knot vector of the first cubic spline                 
% C2                - column vector of control points of the second cubic spline
% K2                - row knot vector of the second cubic spline
% Tau1              - starting point of the new spline                  
% Tau2              - endpoint of the new spline
%--------------------------------------------------------------------------
%% OUTPUT:
% C_new             - column vector of control points of the new spline
% K_new             - row knot vector of the new spline
%--------------------------------------------------------------------------
%% IMPLEMENTATION:

    % Select spline from Conn1 to end of K1
    [~,~,C1,K1] = CutSplineAtKnot(C1,K1, Tau1);
    C1 = C1(1,:);

    % Select spline from start of K2 to Conn2
    [C2,K2,~,~] = CutSplineAtKnot(C2,K2, Tau2);
    C2 =C2(1,:);

    % Connect the two spline and reduce the connection point 
    % K1(end) == K2(1) to a multiplicity of 1

    % Create control points and knot vector for connected spline
    % where the connection point is not yet removed
    C = [C1,C2]; 
    K = [K1,K2(5:end)];
    K_normalized = (K-K(1))/(K(end)-K(1)); % Map to [0,1] for nrbmak

    % Create nrbmak representation
    nnurbs = nrbmak(transpose(C(:)), K_normalized);
    
    % The last index is required for correct application of crvkntremove
    % below  
    % Define the knot to be removed as the last knot of the first knot
    % vector (i.e. K1(end)). 
    % Due to the construction of K, this is the last occurrence of
    % this point in K
    tauIndex = numel(K1);
    tau_normalized = K_normalized(tauIndex);
    multiplicity = sum(K_normalized == tau_normalized);
    assert(multiplicity == 4, "Connection point must have multiplicity 4!");
    
    % Number of times the knot should be removed
    % We expect the knot to have final multiplicity one
    nRemove = multiplicity-1; 
    
    % This is a bit ad-hoc
    % READ!: If knot removal fails, try increasing tolerance first 
    % to see if the issue is purely numerical, or if the splines, in fact, 
    % do not join with C2 continuity 
    % (in which case, some error must have occurred in their construction)
    tol = 1e-6;
    [rcv, remflag] = crvkntremove( ...
        nnurbs, ...
        tau_normalized, ...
        tauIndex, ...
        multiplicity, ...
        nRemove, ...
        tol);
    
    % Check that removal was successful 
    assert(remflag == nRemove, ...
        "Failed to perform the desired number of knot removals");

    % Extract the connected nurbs parameters from nrbmak
    C_new = transpose(rcv.coefs(1,:));
    % Transfer knot vector back to original scale
    K_new = rcv.knots.*(K(end)-K(1)) + K(1); 
end

