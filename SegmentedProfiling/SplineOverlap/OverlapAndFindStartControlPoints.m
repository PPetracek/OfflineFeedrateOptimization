function [COverlap, KOverlap] = OverlapAndFindStartControlPoints(K1,C1,K2)

    degree = 3;
    
    %% Insert knots into spline1 to match overlap knots of K2
    [overlap_knots,i_k1,i_k2] = intersect(K1,K2); % internal knots only in overlap
    multiplicities = histc(K2,overlap_knots)-histc(K1,overlap_knots);
    
    spline1 = nrbmak(C1,K1);
    
    if ~isempty(overlap_knots)
    
        knts_to_insert = repelem(spline1.knots(i_k1), max(multiplicities,0));
        spline1_refined = nrbkntins(spline1, knts_to_insert);
    else
        warning("No knot to insert identified");
        spline1_refined = spline1;
    end
    
    % Now, spline1_refined has all needed knots.
    C1_refined = spline1_refined.coefs(1:2, :);
    K1_refined = spline1_refined.knots;
    
    % Denormalize
    K1_refined = K1_refined*(K1(end)-K1(1)) + K1(1);
    
    % Identify the control points for the overlap
    idx_start = find(K1_refined == K2(1), 1, 'first');
    KntOverlap = K1_refined(idx_start:end);
    nCtrlPnts = numel(KntOverlap)-(degree+1);
    C2_overlap = C1_refined(:, end-nCtrlPnts+1:end);
    
    
    %% Now we need to define control points past the overlap to maintain
    % C1 - continuity
    %CtrlEndOverlap = C2_overlap(:,end-1:end);
    K2First = find(K2==KntOverlap(:,end),1,"first");
    
    KOverlap = [KntOverlap,K2(:,K2First+1:end)];
    
    % Knots immediately before the end of overlap
    u_m = KntOverlap(end-degree);
    u_m1 = KntOverlap(end-(degree+1));
    u_m2 = KntOverlap(end-(degree+2));
    
    
    % Knots after the end of overlap
    v_0 = K2(K2First);
    v_1 = K2(K2First+1);
    v_2 = K2(K2First+2);
    
    Pm = C2_overlap(:,end);
    Pm1 = C2_overlap(:,end-1);
    Pm2 = C2_overlap(:,end-2);
    
    % First derivative match
    d1 = (degree / (u_m - u_m1)) * (Pm - Pm1);
    
    % Second derivative of Spline 1 at endpoint
    d2 = (degree*(degree-1)) / ((u_m - u_m1)*(u_m1 - u_m2)) * (Pm - 2*Pm1 + Pm2);
    
    % C^0 continuity
    Q0 = Pm;
    
    % First derivative match
    Q1 = Q0 + (v_1 - v_0)/degree * d1;
    
    Q2 = 2*Q1 - Q0 + ((v_2 - v_1) * (v_1 - v_0)) / ((u_m - u_m1) * (u_m1 - u_m2)) * (Pm - 2*Pm1 + Pm2);
    
    CtrlPastOverlap = [Q0, Q1, Q2];
    
    
    %% Append and return
    COverlap = [C2_overlap, CtrlPastOverlap];
end