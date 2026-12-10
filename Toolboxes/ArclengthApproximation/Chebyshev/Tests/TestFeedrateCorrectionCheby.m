close all
clear

%% FAGOR OUTPUT PATH

name = 'Spikes20NarrowBand';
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

% R = 1000;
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

%% Compute Simpson correction pol
fc = FeedrateCorrectionValues(nrbmakCurve,dir);

%% Compute Chebyshev correction pol

profile on
fc_cheb = FeedrateCorrectionCheb(nrbmakCurve, dir);
profile viewer

%% Plot results

UTest = linspace(0,1,10^4);
LTest = fc_cheb.EvaluateArclengths(UTest);

%profile on
UTestPredicted = fc_cheb.EvaluateCurveParameters(LTest);
%profile viewer

%profile on
LTestPredicted = fc_cheb.EvaluateArclengths(max(min(UTestPredicted,1),0));
%profile viewer

UTestSimpson = fc.EvaluateUAtS(transpose(LTest));

LUniform  = linspace(0,fc_cheb.TotalLength,10^4);
UUniformSimpson = fc.EvaluateUAtS(LUniform);
UUniformCheby = fc_cheb.EvaluateCurveParameters(LUniform);

LUniformSimpson = fc_cheb.EvaluateArclengths(UUniformSimpson);
LUniformCheby = fc_cheb.EvaluateArclengths(UUniformCheby);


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

fprintf('Maximal arclength difference (Monomial) : %.1e mm.\n', max(abs(LUniformSimpson(:) - LUniform(:))));
fprintf('Maximal arclength difference (Chebyshev): %.1e mm.\n', max(abs(LUniformCheby(:) - LUniform(:))));

figure;
hold on
grid on
plot(LTest, UTest);
plot(LTestPredicted(1:end), UTestPredicted(1:end));
legend({'Original (Gauss-Legendre)', 'Fitted (Chebyshev)'})

% % Plot normalized dUdS
% figure;
% hold on
% grid on
% plot(dUdS.*L);
% title('dU/dS multiplied by total length')

