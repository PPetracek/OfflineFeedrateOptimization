close all
clear

%% FAGOR OUTPUT PATH
name = 'ShurikenNC';
load(['NCCodes\',name,'.mat']);

%Approximate with spline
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

% R = 1;
% LAnalytic = 0.5*pi*R;
% [coefs, knots, degree] = MakeQuarterCircleNurbs(R);

%% Cycloid arclength
% T = pi;
% r = 1;
% 
% [splineObj, LAnalytic] = CycloidArclength(T, r);
% 
% coefs = splineObj.coefs;
% knots = splineObj.knots;

%% Convert the spaps result to NRBMAK
nrbmakCurve = nrbmak(coefs,knots);

%% Settings
dir = GetONWrapperPath();
nurbsCurve = InitializeONWFromNRBMAK(nrbmakCurve, dir);

%% Compute quadrature using Gauss Legendre
glDegree = 100;
[spanArcLengths, glNodes, glWeights] = SplineCumSpanArclengths(nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, glDegree);
fcn_arclength = @(u)SplineArclengthUpTo(u, nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, spanArcLengths, glNodes, glWeights);

U = 1;
L = fcn_arclength(U);

nodes_per_span = 3;
evalPnts = uniform_chebyshev_nodes(nrbmakCurve.knots, nrbmakCurve.order-1, nodes_per_span, L);

sampledPnts = nrbeval(nrbmakCurve, evalPnts);
densePnts = nrbeval(nrbmakCurve, linspace(0,1,1e6));

figure;
hold on
grid on
axis equal
plot(sampledPnts(1,:), sampledPnts(2,:), 'ro');
plot(densePnts(1,:), densePnts(2,:), 'b');
legend({'Sampling points', 'Curve'});
xlabel('X [mm]')
ylabel('Y [mm]')
hold off