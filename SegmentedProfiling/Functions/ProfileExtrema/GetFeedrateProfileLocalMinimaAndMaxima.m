function [out] = GetFeedrateProfileLocalMinimaAndMaxima(kntVec, ctrlPnts, limitProminence, fCmd, endpointOffset)
%GETFEEDRATEPROFILELOCALMINIMAANDMAXIMA Detect local minima/maxima/plateaus
%of squared feedrate profile parameterized by arclength. Filter extrema by
%prominence and minimal distance from endpoints
%% INPUTS:
% kntVec                - knot vector of feedrate spline profile
% ctrlPnts              - control points of feedrate spline profile
% limitProminence       - minimal prominence of maxima/minima with respect
%                         to neighbouring extrema
% fCmd                  - commanded feedrate: [mm/s]
% endpointOffset        - minimal distance of detected extrema from knot
%                         vector endpoints [mm]
% -------------------------------------------------------------------------
%% IMPLEMENTATION:
    if nargin < 5 || isempty(endpointOffset)
        endpointOffset = 0;
    end

    rList = 0.50;
    k = 4; % order for cubic
    kntVec   = kntVec(:).';      % 1xM
    ctrlPnts = ctrlPnts(:).';    % 1xn
    nExpected = numel(kntVec) - k;
    assert(numel(ctrlPnts) == nExpected, ...
        "For cubic (order 4), numel(ctrlPnts) must equal numel(kntVec)-4.");

    % Spline parameter domain for clamped cubic B-spline:
    s0 = kntVec(k);
    s1 = kntVec(end-k+1);

    % Endpoint-exclusion window
    sMinAllowed = s0 + endpointOffset;
    sMaxAllowed = s1 - endpointOffset;

    if sMinAllowed >= sMaxAllowed
        error("endpointOffset too large for the spline domain.");
    end

    % (Optional) Keep your original heuristic exclusion due to BC influence
    lMin = kntVec(4+3);
    lMax = kntVec(end-(4+3)+1);

    % Combine both: must be inside BOTH windows
    leftCut  = max(lMin, sMinAllowed);
    rightCut = min(lMax, sMaxAllowed);

    % Curve
    q_sp   = spmak(kntVec, ctrlPnts);
    assert(q_sp.order==4, 'Spmak has wrong order!');
    
    % Curve derivatives
    dq  = fnder(q_sp,1); % q'
    d2q = fnder(q_sp,2); % q''

    % Extrema candidates from dq zeros
    Z = fnzeros(dq);  % 2xN, columns [a;b]
    if isempty(Z)
        out = struct( ...
            'extremaS', [], 'extremaQ', [], 'extremaType', [], ...
            'minS', [], 'minQ', [], 'minProminence', [], 'minLocalRange', [], ...
            'minSByR', {cell(size(rList))}, 'minQByR', {cell(size(rList))}, ...
            'maxS', [], 'maxQ', [], 'maxProminence', [], 'maxLocalRange', [], ...
            'maxSByR', {cell(size(rList))}, 'maxQByR', {cell(size(rList))}, ...
            'sPlateauIntervals', [], 'qPlateauIntervals', [], ...
            'sOffsetIntervals', [], 'qOffsetIntervals', [] );
        return;
    end

    a = Z(1,:).';
    b = Z(2,:).';
    sExt = mean([a b],2);  % representative point in each q'-zero bracket

    % Classify extrema by sign of second derivative of q
    qExt  = fnval(q_sp, sExt);
    d2Ext = fnval(d2q, sExt);

    type = zeros(size(sExt));     % +1 max, -1 min, 0 ambiguous/flat
    type(d2Ext > 0) = -1;
    type(d2Ext < 0) = +1;

    % Sort by s
    [sExt, ord] = sort(sExt);
    qExt = qExt(ord);
    type = type(ord);

    iMinAll = find(type == -1);
    iMaxAll = find(type == +1);

    %% Prominence for MINIMA (bracketed by maxima)
    minS = sExt(iMinAll);
    minQ = qExt(iMinAll);

    minProm  = nan(size(minS));
    minRange = nan(size(minS));

    for kk = 1:numel(iMinAll)
        idx = iMinAll(kk);

        idxLeftMax  = iMaxAll(find(iMaxAll < idx, 1, 'last'));
        idxRightMax = iMaxAll(find(iMaxAll > idx, 1, 'first'));

        if isempty(idxLeftMax) || isempty(idxRightMax)
            continue;
        end

        qL = qExt(idxLeftMax);
        qR = qExt(idxRightMax);

        minProm(kk)  = min(qL, qR) - minQ(kk);
        minRange(kk) = max(qL, qR) - minQ(kk);
    end

    validMin = ~isnan(minProm) & ~isnan(minRange) & (minRange > 0) & (minProm >= 0);
    minS = minS(validMin);
    minQ = minQ(validMin);
    minProm = minProm(validMin);
    minRange = minRange(validMin);

    minSByR = cell(size(rList));
    minQByR = cell(size(rList));
    for i = 1:numel(rList)
        r = rList(i);
        keep = minProm >= (r .* minRange);
        minSByR{i} = minS(keep);
        minQByR{i} = minQ(keep);
    end

    %% Prominence for MAXIMA (bracketed by minima)
    maxS = sExt(iMaxAll);
    maxQ = qExt(iMaxAll);

    maxProm  = nan(size(maxS));
    maxRange = nan(size(maxS));

    for kk = 1:numel(iMaxAll)
        idx = iMaxAll(kk);

        idxLeftMin  = iMinAll(find(iMinAll < idx, 1, 'last'));
        idxRightMin = iMinAll(find(iMinAll > idx, 1, 'first'));

        if isempty(idxLeftMin) || isempty(idxRightMin)
            continue;
        end

        qL = qExt(idxLeftMin);
        qR = qExt(idxRightMin);

        maxProm(kk)  = maxQ(kk) - max(qL, qR);
        maxRange(kk) = maxQ(kk) - min(qL, qR);
    end

    validMax = ~isnan(maxProm) & ~isnan(maxRange) & (maxRange > 0) & (maxProm >= 0);
    maxS = maxS(validMax);
    maxQ = maxQ(validMax);
    maxProm = maxProm(validMax);
    maxRange = maxRange(validMax);

    maxSByR = cell(size(rList));
    maxQByR = cell(size(rList));
    for i = 1:numel(rList)
        r = rList(i);
        keep = maxProm >= (r .* maxRange);
        maxSByR{i} = maxS(keep);
        maxQByR{i} = maxQ(keep);
    end

    %% Plateaus - maximal intervals where feedrate is almost equal 
    % to the commanded feedrate
    sPlateauIntervals = [];
    qPlateauIntervals = [];
    sOffsetIntervals  = [];
    qOffsetIntervals  = [];
    
    offset = 0.01*fCmd; % Actual feedrate within one percent of the commanded value [mm/s]
    lowerLimit = (fCmd-offset)^2;
    
    q_sp_threshold = spmak(kntVec, ctrlPnts-lowerLimit);
    sPlateauZeros = fnzeros(q_sp_threshold);
    
    sPlateau = sPlateauZeros(:,:);
    if ~isempty(sPlateau)
    
        % Build intervals from zero brackets
        sPlateauIntervals = transpose(reshape(sPlateau, 2, numel(sPlateau)/2));
    
        % Clip intervals to [sMinAllowed, sMaxAllowed]
        % Intersect each interval [a,b] with [sMinAllowed, sMaxAllowed]
        a = sPlateauIntervals(:,1);
        b = sPlateauIntervals(:,2);
    
        a2 = max(a, sMinAllowed);
        b2 = min(b, sMaxAllowed);
    
        keep = (b2 > a2); % keep only intervals with positive length after clipping
        sPlateauIntervals = [a2(keep), b2(keep)];
    
        if ~isempty(sPlateauIntervals)
            % Recompute plateau endpoint values on the clipped endpoints
            qPlateauIntervals = fnval(q_sp, sPlateauIntervals);
    
            % Offset intervals (avoid endpoints of plateau interval)
            sLengths = sPlateauIntervals(:,2) - sPlateauIntervals(:,1);
    
            sOffsetPercentage = 0.1;
            sOffsetIntervals = [ ...
                sPlateauIntervals(:,1) + sOffsetPercentage*sLengths, ...
                sPlateauIntervals(:,2) - sOffsetPercentage*sLengths ];
    
            % If a clipped interval became very short, the offset interval can collapse.
            keep2 = (sOffsetIntervals(:,2) > sOffsetIntervals(:,1));
            sOffsetIntervals = sOffsetIntervals(keep2,:);
    
            if ~isempty(sOffsetIntervals)
                qOffsetIntervals = fnval(q_sp, sOffsetIntervals);
            else
                qOffsetIntervals = [];
            end
        else
            qPlateauIntervals = [];
        end
    end

    %% Assemble the output
    out = struct();
    out.extremaS = sExt;
    out.extremaQ = qExt;
    out.extremaType = type;
    
    % Filter extrema by prominence and by endpointOffset window
    IMinProminence = minProm > limitProminence;
    IMinInside = (minS > leftCut) & (minS < rightCut);
    
    out.minS = minS(IMinInside & IMinProminence);
    out.minQ = minQ(IMinInside & IMinProminence);
    out.minProminence = minProm(IMinInside & IMinProminence);
    out.minLocalRange = minRange(IMinInside & IMinProminence);
    out.minSByR = {minSByR};
    out.minQByR = {minQByR};
    
    IMaxProminence = maxProm > limitProminence;
    IMaxInside = (maxS > leftCut) & (maxS < rightCut);
    
    out.maxS = maxS(IMaxInside & IMaxProminence);
    out.maxQ = maxQ(IMaxInside & IMaxProminence);
    out.maxProminence = maxProm(IMaxInside & IMaxProminence);
    out.maxLocalRange = maxRange(IMaxInside & IMaxProminence);
    out.maxSByR = {maxSByR};
    out.maxQByR = {maxQByR};
    
    out.sPlateauIntervals   = sPlateauIntervals;
    out.qPlateauIntervals   = qPlateauIntervals;
    out.sOffsetIntervals    = sOffsetIntervals;
    out.qOffsetIntervals    = qOffsetIntervals;
end

