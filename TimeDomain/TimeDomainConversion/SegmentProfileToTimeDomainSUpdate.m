function [Positions, RemainingTime, CurveParameters, ArcParameters, ...
    nurbsDersWRS, qDers] = SegmentProfileToTimeDomainSUpdate( ...
    Ts, sqf_curve, LStart, LEnd, IsLast, ...
    RemainingTimeStart, feedCorrectionValues)

%% Preparation

SLimit = 1e-4;
timeTol = 1e-12;

SEnd = LEnd;
RemainingTime = 0;

InterpolationPnts = zeros(1,1e8);
j = 0;

%% First interpolation point of this segment

if RemainingTimeStart > timeTol

    % The previous interpolation period crossed the segment boundary.
    % Continue the UNUSED PART of that period using the NEW profile.
    lastS = LStart;

    nextS = GetNextInterpPointS_C( ...
        sqf_curve,RemainingTimeStart,lastS);

    % Normally this will be inside the current segment.
    if nextS < SEnd

        j = 1;
        InterpolationPnts(j) = nextS;
        lastS = nextS;

    else

        % Defensive case: the remaining part of the interpolation period
        % crosses the complete current segment as well.
        timeToEnd = GetTimeToReachS( ...
            sqf_curve,lastS,SEnd,RemainingTimeStart);

        RemainingTime = RemainingTimeStart-timeToEnd;

        InterpolationPnts = [];

        ArcParameters = [];
        CurveParameters = [];
        Positions = [];
        nurbsDersWRS = [];
        qDers = [];

        return;
    end

else

    % Same convention as in the original implementation.
    %
    % First segment:
    %   avoid evaluating exactly at s = 0.
    %
    % Later segment with RemainingTimeStart == 0:
    %   the segment boundary itself is an interpolator sample.
    lastS = max(LStart,SLimit);

    j = 1;
    InterpolationPnts(j) = lastS;
end

%% Original interpolation loop

while true

    nextS = GetNextInterpPointS_C( ...
        sqf_curve,Ts,lastS);

    if nextS < SEnd && abs(SEnd-nextS) > SLimit

        j = j+1;
        InterpolationPnts(j) = nextS;
        lastS = nextS;

    else
        break;
    end
end

%% Handle transition to following segment

while ~IsLast

    nextS = GetNextInterpPointS_C( ...
        sqf_curve,Ts,lastS);

    if nextS >= SEnd

        % OLD:
        %
        % Offset = nextS-SEnd;
        %
        % NEW:
        % Determine how much of this interpolation period was consumed
        % before reaching the segment boundary.

        timeToEnd = GetTimeToReachS( ...
            sqf_curve,lastS,SEnd,Ts);

        RemainingTime = Ts-timeToEnd;

        if abs(RemainingTime) < timeTol
            RemainingTime = 0;
        end

        break;

    else

        j = j+1;
        InterpolationPnts(j) = nextS;
        lastS = nextS;
    end
end

%% Output definition

InterpolationPnts = InterpolationPnts(1:j);
ArcParameters = InterpolationPnts;

CurveParameters = ...
    feedCorrectionValues.EvaluateCurveParameters(InterpolationPnts);

nurbsDersWRS = EvaluateNURBSDersWRLength_C( ...
    feedCorrectionValues.CurveONW,CurveParameters);

[~,qDers] = sqf_curve.DeriveCurve( ...
    numel(ArcParameters),ArcParameters,3);

Positions = nrbeval( ...
    feedCorrectionValues.CurveNRBMAK,CurveParameters);

end