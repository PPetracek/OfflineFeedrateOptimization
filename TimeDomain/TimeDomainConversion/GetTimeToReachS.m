function dt = GetTimeToReachS(sqf_curve,sStart,sTarget,dtMax)
%GETTIMETOREACHS Find the time required to reach sTarget from sStart.
%
% Uses the same time-domain stepping approximation as
% GetNextInterpPointS_C. It is assumed that s increases monotonically over
% the interval [0,dtMax] and that sTarget is reached within dtMax.

    if sTarget <= sStart
        dt = 0;
        return;
    end
    
    sAtMax = GetNextInterpPointS_C(sqf_curve,dtMax,sStart);
    
    if sAtMax < sTarget
        error('GetTimeToReachS:TargetNotBracketed', ...
            ['Target arclength %.15g is not reached within the supplied ' ...
             'time interval %.15g s.'], ...
            sTarget,dtMax);
    end
    
    dtLow = 0;
    dtHigh = dtMax;
    
    % 40 bisection iterations give vastly more precision than required for a
    % millisecond-scale interpolation period.
    for i = 1:40
    
        dtMid = 0.5*(dtLow+dtHigh);
    
        sMid = GetNextInterpPointS_C( ...
            sqf_curve,dtMid,sStart);
    
        if sMid < sTarget
            dtLow = dtMid;
        else
            dtHigh = dtMid;
        end
    end
    
    dt = 0.5*(dtLow+dtHigh);

end

