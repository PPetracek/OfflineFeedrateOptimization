function testTrackingJerkDistance()
% Run testTrackingJerkDistance from the MaximalDistances folder.

    % B-pillar: 120 m/min, two tracking-limited axes, 0.2 mm tolerance.
    V = 2000;
    A = 60000;
    J = 2e6;
    e = 0.2;
    av = [0 0];
    aa = [4.1863e-6 5.1471e-6];
    aj = [7.1987e-8 1.1373e-7];
    speeds = [V V 100];
    accelerations = [A A 1000];
    expected = V^2*aa/e + 2*V*sqrt(V*aj/e);
    for i = 1:2
        check(TrackingComputeAxialAccDecDistance(V,A,0,aa(i),e,1,aj(i),J),expected(i));
    end
    check(TrackingComputeMaximalAccDecDistance(speeds,accelerations,av,aa,e,aj,J),max(expected));
    check(TrackingComputeMaximalAccDecDistance(speeds,accelerations,av,aa,e),V^2*max(aa)/e);
    check(TrackingComputeMaximalAccDecDistance(speeds,accelerations,av,aa,e,0),V^2*max(aa)/e);

    aLimited = e./aa;
    expectedTwoTerms = V^2./aLimited + V*aLimited/J;
    check(TrackingComputeMaximalAccDecDistance(speeds,accelerations,av,aa,e,0,J),max(expectedTwoTerms));

    % Inactive tracking: triangular and trapezoidal acceleration.
    for v = [0.5, 6]
        check(TrackingComputeAxialAccDecDistance(v,2,0.01,0.02,100,1,0.03,4), ...
            minLengthZeroToFcmdToZero(v,2,4));
    end

    % Pure jerk tracking with no mechanical jerk cap: J = e/abs(aj).
    check(TrackingComputeAxialAccDecDistance(8,200,0,0,1,1,-0.25),2*8^(3/2)/sqrt(4));

    % Negative jerk coefficient: an interior extremum limits the ramp.
    check(TrackingComputeAxialAccDecDistance(1,10,1,1,1.125,1,-0.25),2*sqrt(6));
    check(TrackingComputeAxialAccDecDistance(1,10,-1,-1,1.125,0.5,0.25),4*sqrt(6));

    % Target speed at the steady-feed tracking limit: feasible and
    % infeasible examples within the S-curve family.
    assert(isfinite(TrackingComputeAxialAccDecDistance(1,3,1,1,1,1,0.5,5)));
    assert(isinf(TrackingComputeAxialAccDecDistance(1,3,1,1,1,1,0.49,5)));
    assert(isinf(TrackingComputeAxialAccDecDistance(2,3,1,0,1,1,0.5,5)));
    check(TrackingComputeAxialAccDecDistance(0,3,1,1,1,1,0.5,5),0);

    fprintf('Tracking jerk distance checks passed.\n');
end

function check(actual,expected)
    assert(isfinite(actual) && abs(actual-expected) <= 1e-8*max(1,abs(expected)), ...
        'Expected %.15g, obtained %.15g.',expected,actual);
end
