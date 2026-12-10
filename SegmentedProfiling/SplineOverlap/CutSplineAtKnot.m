function [CtrlLeft, KntVecLeft, CtrlRight, KntVecRight] = CutSplineAtKnot(CtrlPnts, KntVec, u_cut, degree)
% Cut a NURBS curve at a selected knot and return the control points
% and knot vectors of the resulting left (up to knot) and right (from knot)
% Nurbs curves
%
%% INPUT:
% 
% CtrlPnts          - control points
% KntVec            - knot vector
% u_cut             - a point in the knot vector
%                     This can be a point other than internal knot 
%                     If u_cut is the first or last knot of KntVec
%                     the parameters of the left or right curve will be  
%                     returned as empty, respectively
% degree            - degree of the curve
%                     Not mandatory, default value is 3  
% -------------------------------------------------------------------------
%% OUTPUT:
% 
% CtrlLeft          - control points of the left curve
% KntVecLeft        - knot vector of the left curve
% CtrlRight         - control points of the right curve
% KntVecRight       - knot vector of the right curve
%% IMPLEMENTATION:

    if(nargin==3)
        degree = 3;
    end
    
    NCtrlPnts = numel(KntVec) - (degree+1);
    if(size(CtrlPnts,1)==NCtrlPnts)
        % nrbmak expects control points to be in columns
        CtrlPnts =  transpose(CtrlPnts);
    end
    
    nrb = nrbmak(CtrlPnts, KntVec);
    if(nrb.order ~= (degree+1))
        error("The spline is not of degree: " + num2str(degree) + newline + ...
            "Did you mean to specify degree other than default (3)?");
    end
    
    % Check situations when the knot is at the beginning or end of the spline
    if(u_cut == KntVec(end))
        CtrlLeft = CtrlPnts;
        KntVecLeft = KntVec;
    
        CtrlRight = [];
        KntVecRight = [];
        return;
    elseif(u_cut == KntVec(1))
    
        CtrlLeft = [];
        KntVecLeft = [];
        
        CtrlRight = CtrlPnts;
        KntVecRight = KntVec;
        return;
    end
    
    u_cut_normalized = (u_cut-KntVec(1))./(KntVec(end)-KntVec(1));
    
    deg = nrb.order - 1;
    
    % Evaluate position and first derivative at u_cut_normalized
    % [pos, der] = nrbdeval(nrb, nrbderiv(nrb), u_cut_normalized);
    
    % Insert knot until the spline becomes clamped
    
    multiplicity = histc(KntVec, u_cut);
    nrb_kref = nrbkntins(nrb, repmat(u_cut_normalized, 1, deg+1-multiplicity));
    
    % Find index of knot
    split_idx = find(nrb_kref.knots == u_cut_normalized, 1, 'last');
    
    % Extract control points
    P = nrb_kref.coefs; 
    KntVecExtended = nrb_kref.knots;
    KntVecExtended = (KntVecExtended).*(KntVec(end)-KntVec(1)) + KntVec(1);
    
    % Knot vectors and control points of left and right splines
    U_left = KntVecExtended(1:split_idx);
    U_right = KntVecExtended(split_idx-degree:end);
    
    NCtrl_left = numel(U_left)-(degree+1);
    NCtrl_right = numel(U_right)-(degree+1);
    P_left  = P(:,1:NCtrl_left);
    P_right = P(:,(end-NCtrl_right+1):end);
    
    % Make NURBS objects
    nrb_left = nrbmak(P_left, U_left);
    nrb_right = nrbmak(P_right, U_right);
    
    %% Return results
    KntVecLeft = U_left;
    KntVecRight = U_right;
    
    CtrlLeft = nrb_left.coefs(1:3,:);
    CtrlRight = nrb_right.coefs(1:3,:);
end
