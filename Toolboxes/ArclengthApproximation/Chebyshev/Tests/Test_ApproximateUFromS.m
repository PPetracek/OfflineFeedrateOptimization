close all
clear

%% FAGOR OUTPUT PATH
% name = 'Spikes20NarrowBand';
% load(['NCCodes\',name,'.mat']);
% 
% %Approximate with spline
% M_pos = M(:,1:2);
% Samples = [M_pos, zeros(size(M_pos,1),1)];
% 
% tol_fit = 2*1e-3;
% spmak_toolpath = SpapsFitPointwiseTol(Samples, tol_fit);
% coefs = spmak_toolpath.coefs;
% knots = spmak_toolpath.knots;
% 
% x_plot = linspace(0,1,1000000);
% y_plot = fnval(spmak_toolpath, x_plot);
% 
% figure;
% hold on
% axis equal
% grid on
% title('FAGOR interpolated vs. spline fit')
% plot(Samples(:,1),Samples(:,2));
% plot(y_plot(1,:),y_plot(2,:));
% legend({'Sampled', 'SplineFit'})

%% Line curve

% L = 1;
% LAnalytic = L;
% [knots, coefs] = LineSpline(L);

%% Quarter arc curve

R = 1000;
LAnalytic = 0.5*pi*R;
[coefs, knots, degree] = MakeQuarterCircleNurbs(R);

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

%% Compute Simpson correction pol
fc = FeedrateCorrectionValues(nrbmakCurve,dir);

%% Compute Chebyshev correction pol
fc_cheb = FeedrateCorrectionCheb(nrbmakCurve, dir);

%% Compute quadrature using Gauss Legendre
glDegree = 100;
[spanArcLengths, glNodes, glWeights] = SplineCumSpanArclengths(nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, glDegree);
fcn_arclength = @(u)SplineArclengthUpTo(u, nurbsCurve, nrbmakCurve.order-1, nrbmakCurve.knots, spanArcLengths, glNodes, glWeights);

U = 1;
L = fcn_arclength(U);

LKnots = fcn_arclength(transpose(nrbmakCurve.knots(nrbmakCurve.order:end)));
%fprintf('Difference in knot evaluation: %+.3E\n', max(abs(spanArcLengths-LKnots)));

% UValsDense = linspace(0,1,1e2);
% LValsDens = fcn_arclength(UValsDense);

% UValsDense = nrbmakCurve.knots(nrbmakCurve.order:end);
% LValsDense = LKnots;
% 
% UValsDense = fc.UValues;
% LValsDense = fcn_arclength(UValsDense);

nodes_per_span = 5;


UValsDense = uniform_chebyshev_nodes(nrbmakCurve.knots, nrbmakCurve.order-1, nodes_per_span, L);
LValsDense = fcn_arclength(UValsDense);


dUdS = ComputeDuDs(nurbsCurve, UValsDense);


fcn_dsdu = @(u)ComputeDsDu(nurbsCurve,u);
fcn_duds = @(u)ComputeDuDs(nurbsCurve,u);

degreeCh = 13;
tol_integral = max(1e-6,1e-5/max(1,L));

%profile on

segments = fit_chebyshev_piecewise_interp(LValsDense, UValsDense,  fcn_arclength, fcn_dsdu, fcn_duds, degreeCh, tol_integral);

%profile viewer

UValsCheb = evaluate_u_of_s_optimized(LValsDense, segments);
LValsCheb = fcn_arclength(UValsCheb);
UErr = UValsDense(:)-UValsCheb(:);
LErr = LValsDense(:)-LValsCheb(:);



UTest = linspace(0,1,10^4);
LTest = fcn_arclength(UTest);
UTestPredicted = evaluate_u_of_s_optimized(LTest, segments);
LTestPredicted = fcn_arclength(max(min(UTestPredicted,1),0));
UTestSimpson = fc.EvaluateUAtS(transpose(LTest));

LUniform  = linspace(0,L,10^4);
UUniformSimpson = fc.EvaluateUAtS(LUniform);
UUniformCheby = evaluate_u_of_s_optimized(LUniform, segments);

LUniformSimpson = fcn_arclength(UUniformSimpson);
LUniformCheby = fcn_arclength(UUniformCheby);


figure;
title('Uniform sampling of curve parameter  - ideal minus monomial approximation')
hold on
plot(UTest-UTestSimpson);
grid on
hold off

figure;
title('Uniform sampling of curve parameter - ideal minus Chebyshev approximation')
hold on
grid on
plot(UTest(:)-UTestPredicted(:))
hold off


figure;
title('Uniform sampling of arclength - predicted parameter values monomial vs Chebyshev')
hold on
grid on
plot(UUniformSimpson);
plot(UUniformCheby);
legend({'Monomials', 'Cheby'});
hold off

figure;
title('Uniform sampling of arclength - predicted u parameters projected back to arclength (difference)')
hold on
grid on
plot(diff(LUniformSimpson));
plot(diff(LUniformCheby));
legend({'Monomials', 'Cheby'})
hold off

figure;
title('Uniform sampling of arclength - difference from ideal result')
hold on
grid on
plot(LUniform,LUniformSimpson(:) - LUniform(:));
plot(LUniform,LUniformCheby(:) - LUniform(:));
xlabel('L [mm]')
ylabel('Prediction error [mm]')
legend({'Monomials', 'Cheby'})
hold off






figure;
hold on
grid on
plot(LTest, UTest);
plot(LTestPredicted(1:end), UTestPredicted(1:end));
legend({'Original (Gauss-Legendre)', 'Fitted (Chebyshev)'})


% TODO: Use the aproximation on a sparser set and then evaluate over a
% denser set to evaluate the results

figure;
hold on
grid on
title('Difference in exact vs. predicted U values (excluding first and last point)')
ylabel('Error [-]')
xlabel('Length [mm]')
plot(LValsDense,UErr,'b');
hold off

figure;
hold on
grid on
title('Difference in exact vs. predicted L values (excluding first and last point)')
ylabel('Error [mm]')
plot(LErr,'b');
hold off


% Plot normalized dUdS
figure;
hold on
grid on
plot(dUdS.*L);
title('dU/dS multiplied by total length')

