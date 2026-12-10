function s_ramp = TrackingComputeAxialAccDecDistance(VMax, AMax, alpha_v, alpha_a, epsilon_tracking, k, alpha_j, JMax)
%TRACKINGCOMPUTEAXIALACCDECDISTANCE Estimate path length for 0 -> VMax -> 0.
%   (...,epsilon_tracking,k) uses the original two-term model, with
%   instantaneous acceleration switches and its original target-speed cap.
%   k = |d(axis position)/d(path arclength)| defaults to 1.
%
%   (...,epsilon_tracking,k,alpha_j,JMax) uses the signed tracking model
%       |alpha_v*v + alpha_a*a + alpha_j*j| <= epsilon_tracking.
%   alpha_v, alpha_a and alpha_j have units s, s^2 and s^3. JMax is the
%   optional positive mechanical jerk limit in axis units/s^3 (default Inf).
%   The target is held at a = j = 0. Inf indicates that no ramp of the
%   assumed form reaches and can hold that target under the given limits.
%   With alpha_j = 0 and JMax = Inf the two-term integral is used.

    if nargin < 6 || isempty(k)
        k = 1;
    end

    jerkMode = nargin >= 7;
    if jerkMode
        if nargin < 8 || isempty(JMax)
            JMax = Inf;
        end
        validateattributes(VMax,{'numeric'},{'real','scalar','finite','nonnegative'});
        validateattributes(AMax,{'numeric'},{'real','scalar','finite','positive'});
        validateattributes(k,{'numeric'},{'real','scalar','finite','positive'});
        validateattributes(epsilon_tracking,{'numeric'},{'real','scalar','positive'});
        validateattributes(JMax,{'numeric'},{'real','scalar','positive'});
        validateattributes(alpha_v,{'numeric'},{'real','scalar','finite'});
        validateattributes(alpha_a,{'numeric'},{'real','scalar','finite'});
        validateattributes(alpha_j,{'numeric'},{'real','scalar','finite'});

        steadyError = abs(alpha_v)*VMax;
        if VMax == 0
            s_ramp = 0;
            return;
        elseif steadyError > epsilon_tracking
            s_ramp = Inf;
            return;
        elseif isinf(epsilon_tracking)
            s_ramp = minLengthZeroToFcmdToZero(VMax,AMax,JMax)/k;
            return;
        elseif alpha_v == 0 && alpha_j == 0
            accelLimit = AMax;
            if alpha_a ~= 0
                accelLimit = min(AMax,epsilon_tracking/abs(alpha_a));
            end
            s_ramp = minLengthZeroToFcmdToZero(VMax,accelLimit,JMax)/k;
            return;
        elseif alpha_j ~= 0 || isfinite(JMax)
            T = sCurveRampTime(VMax,AMax,JMax,alpha_v,alpha_a,alpha_j,epsilon_tracking);
            s_ramp = VMax*T/k;
            return;
        end

        % No jerk term or mechanical jerk bound. Reuse the two-term
        % integral below at the requested speed, including signed inputs.
        alpha_v = abs(alpha_v);
        alpha_a = abs(alpha_a);
        if alpha_a == 0
            s_ramp = VMax^2/(AMax*k);
            return;
        elseif steadyError == epsilon_tracking
            s_ramp = Inf;
            return;
        end
    end

    % Basic validation
    if VMax <= 0 || AMax <= 0 || alpha_a <= 0 || epsilon_tracking <= 0 || k <= 0
        error("All of VMax, AMax, alpha_a, epsilon_tracking, k must be positive.");
    end

    % Handle alpha_v == 0 separately (tracking becomes pure accel bound)
    if alpha_v == 0
        a_track = epsilon_tracking / alpha_a;      % from |alpha_a*a| <= eps
        a_lim   = min(AMax, a_track);
        s_acc   = (VMax^2) / (2*a_lim);            % ds = (1/k) * v dv / a
        s_ramp  = 2*s_acc / k;
        return;
    end

    % Cap reachable velocity if tracking would be violated at VMax
    Vcap = epsilon_tracking / alpha_v;
    if jerkMode
        Vtar = VMax;
    else
        Vtar = min(VMax, 0.999999999 * Vcap);  % original two-term convention
    end
    if Vtar <= 0
        % Essentially cannot move under this tracking constraint
        s_ramp = Inf;
        return;
    end

    % Tracking-implied maximum acceleration as a function of v (during accel):
    %   alpha_v*v + alpha_a*a <= epsilon  => a <= (epsilon - alpha_v*v)/alpha_a
    % Also limited by AMax.
    %
    % Switch velocity where AMax equals tracking accel limit:
    %   AMax = (epsilon - alpha_v*v)/alpha_a  => v_switch = (epsilon - alpha_a*AMax)/alpha_v
    v_switch = (epsilon_tracking - alpha_a*AMax) / alpha_v;

    % Helper: integral of v / ((epsilon - alpha_v*v)/alpha_a) dv from v0 to v1
    % = alpha_a * [ (epsilon/alpha_v^2) * ln((epsilon - alpha_v*v0)/(epsilon - alpha_v*v1)) - (v1 - v0)/alpha_v ]
    function s = int_tracking(v0, v1)
        e = epsilon_tracking;
        av = alpha_v;
        aa = alpha_a;
        denom0 = e - av*v0;
        denom1 = e - av*v1;
        if denom0 <= 0 || denom1 <= 0
            % Outside feasible range for tracking bound
            s = Inf;
            return;
        end
        if jerkMode
            dv = v1 - v0;
            x = av*dv/denom1;
            % Integrating from v1 backwards gives a log1p expression.
            % For a small velocity term, expand (x-log1p(x))/x^2.
            if x < 1e-3
                phi = 1/2 - x/3 + x^2/4 - x^3/5 + x^4/6;
                s = aa*dv/denom1 * (v1 - (e*dv/denom1)*phi);
            else
                s = aa/av * ((e/av)*log1p(x) - dv);
            end
            return;
        end
        s = aa * ( (e/(av^2)) * log(denom0/denom1) - (v1 - v0)/av );
    end

    % Compute accel distance (in "axis displacement" units), then convert to arclength via /k
    if v_switch <= 0
        % Tracking bound is tighter than AMax from the start
        s_acc_axis = int_tracking(0, Vtar);
    elseif v_switch >= Vtar
        % AMax is tighter over the whole ramp up to Vtar
        s_acc_axis = (Vtar^2) / (2*AMax);
    else
        % Piecewise: AMax up to v_switch, then tracking bound
        s1 = (v_switch^2) / (2*AMax);
        s2 = int_tracking(v_switch, Vtar);
        s_acc_axis = s1 + s2;
    end

    % Full up+down, converted to arclength
    s_ramp = 2 * (s_acc_axis / k);
end


function T = sCurveRampTime(V,Amax,Jmax,av,aa,aj,e)
% Each 0 -> V ramp uses jerk +J, 0, -J for durations h, p, h.
% The V -> 0 ramp is its time reversal. With peak acceleration A,
% J=A/h, p=V/A-h, T=h+V/A, and the two ramps cover distance V*T.
% At a given h the tracking constraints are linear in A.

    if av < 0
        av = -av;
        aj = -aj;
    end
    aa = abs(aa);                 % both acceleration signs occur
    headroom = e - av*V;
    % For av=0 the peak tracking error on the full S-curve is exactly
    % aa*A + abs(aj)*J. If the tracking-only optimum fits the mechanical
    % limits, it gives the ramp time directly.
    if av == 0 && aj ~= 0
        hTrack = sqrt(V)*sqrt(abs(aj)/e);
        peakA = 1/(aa/e + hTrack/V);
        if peakA <= Amax && peakA/hTrack <= Jmax
            T = 2*hTrack + V*(aa/e);
            return;
        end
    end

    hMin = 0;
    if headroom == 0
        % At equality, the low-speed error contributions must all be
        % nonnegative. The plateau needs h >= 2*aa/av, and the minimum
        % of the jerk-phase quadratic then requires aj >= aa^2/(2*av).
        hMin = 2*(aa/av);
        if aj < 0.5*aa*(aa/av)
            T = Inf;
            return;
        end
    end

    if isfinite(Jmax)
        h = min(Amax/Jmax,sqrt(V/Jmax));
        if h >= hMin
            Tkin = h + V/min(Amax,Jmax*h);
            T = duration(h);
            if T <= Tkin
                return;   % the purely kinematic ramp already fits
            end
        end
    end

    % At v=a=0, |aj|*J <= e. Together with J <= Jmax this gives
    % T >= hScale^2/h. Nonnegative plateau time also gives T >= 2*h.
    hScale = sqrt(V)*sqrt(max(1/Jmax,abs(aj)/e));
    hSeed = max(hMin,hScale);
    T = duration(hSeed);
    hLo = max(hMin,hScale*(hScale/T));
    hHi = max(hSeed,T/2);
    if hLo < hHi
        % Work in log(h) so the tolerance is relative to a time scale.
        [~,Tinterior] = fminbnd(@(x) duration(exp(x)),log(hLo),log(hHi), ...
            optimset('TolX',1e-10,'Display','off'));
        T = min([T,Tinterior,duration(hLo),duration(hHi)]);
    end

    function t = duration(h)
        % At matching points on the low- and high-speed ends the errors
        % form pairs A*f and av*V-A*f. In a jerk phase, 0 <= u <= 1,
        % f = av*h*u^2/2 +/- aa*u + aj/h. Plateau endpoint values
        % use u=1 and omit aj/h. This includes both sides of every switch.
        if h < hMin
            t = Inf;
            return;
        end
        curvature = av*h/2;
        jerkTerm = aj/h;
        upper = curvature + aa + max(0,jerkTerm);
        invA = max([1/Amax,1/(Jmax*h),h/V,upper/e]);
        if headroom > 0
            u = 1;
            if av > 0
                u = min(1,aa/(av*h));
            end
            lower = max(aa-curvature,(aa-curvature*u)*u-jerkTerm);
            invA = max(invA,lower/headroom);
        end
        t = h + V*invA;
    end
end
