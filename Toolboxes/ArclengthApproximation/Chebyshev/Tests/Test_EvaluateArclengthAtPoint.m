close all
clear

%% FAGOR OUTPUT PATH
name = 'Spikes50';
load(['NCCodes\',name,'.mat']);
%% Fit the interpolated path as a spline 

M_pos = M(:,1:2);
Samples = [M_pos, zeros(size(M_pos,1),1)];

tol_fit = 2*1e-3;
spmak_toolpath = SpapsFitPointwiseTol(Samples, tol_fit);
coefs = spmak_toolpath.coefs;
knots = spmak_toolpath.knots;

x_plot = linspace(0,1,1000000);
y_plot = fnval(spmak_toolpath, x_plot);

figure;
hold on
axis equal
grid on
title('FAGOR interpolated vs. spline fit')
plot(Samples(:,1),Samples(:,2));
plot(y_plot(1,:),y_plot(2,:));
legend({'Sampled', 'SplineFit'})

%% Line curve
% L = 1;
% LAnalytic = L;
% [knots, coefs] = LineSpline(L);

%% Quarter arc curve
% R = 100;
% LAnalytic = 0.5*pi*R;
% [knots, coefs] = QuarterCircleSpline(R);

%% Quarter arc NURBS (exact representation)
% R = 1;
% LAnalytic = 0.5*pi*R;
% [coefs, knots, degree] = MakeQuarterCircleNurbs(R);

%% Cycloid arclength
% T = 2*pi;
% r = 1;
% 
% [splineObj, LAnalytic] = CycloidArclength(T, r);
% 
% coefs = splineObj.coefs;
% knots = splineObj.knots;

%% Convert the spaps result to NRBMAK
knots = knots./knots(end);
nrbmakCurve = nrbmak(coefs,knots);

%% Settings
dir = GetONWrapperPath();
nurbsCurve = InitializeONWFromNRBMAK(nrbmakCurve, dir);

glDegree = 20;
[spanArcLengths, glNodes, glWeights] = SplineCumSpanArclengths(nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, glDegree);
fcn_arclength = @(u)SplineArclengthUpTo(u, nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, spanArcLengths, glNodes, glWeights);

U = 1;
L = fcn_arclength(U);

feedCorrectionValuesOld = FeedrateCorrectionValues(nrbmakCurve,dir);

LTotSimpson = feedCorrectionValuesOld.LValues(end);

fprintf('Simpson value: %+.6E Gauss-LegendreLength: %+.6E  Difference: %+.3E\n', LTotSimpson, L, abs(LTotSimpson-L));

SimpsonUvalues  = feedCorrectionValuesOld.UValues;
SimpsonLvalues  = feedCorrectionValuesOld.LValues;

glLvalues = zeros(size(SimpsonUvalues));
for i = 1 : numel(SimpsonUvalues)

    glLvalues(i) = fcn_arclength(SimpsonUvalues(i));
end

figure;
hold on
grid on
plot(SimpsonLvalues);
plot(glLvalues);
legend({'Adaptive Simpson', 'GaussLegendre'});
hold off

figure;
hold on
grid on
plot(glLvalues-SimpsonLvalues);
legend({'GaussLegendre minus AdaptiveSimpson'});
hold off

% UDense = linspace(0,1,1e5);
% LDenseQuad = fcn_arclength(UDense);
% UDenseSimpson = feedCorrectionValuesOld.EvaluateUAtS(LDenseQuad);
% 
% 
% figure;
% hold on
% 
% hold off
