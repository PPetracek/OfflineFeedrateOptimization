function param_points = AdaptiveLCPointDistributionSegment(nurbs_curve, u_start, u_end, l_start, l_end, m, curv_tol, lambda_s, lambda_kappa,lambda_pnts)
%AdaptiveLCPointDistributionExactCurv - NURBS sampling using exact curv
%% PURPOSE:
% Given a nurbs curve, calculate a sampling that takes into account both 
% the arc-length derivative and curvature. The contribution of the 
% arc-length density function and the curvatures density function are given
% by a convex (sic!) combination specified as lambda_s and lambda_kappa,
% respectively. The curvatures are computed exactly
% -------------------------------------------------------------------------
%% INPUT:
% nurbs_curve       - a ON_Wrapper C object representing the NURBS curve
% m                 - desired number of points of the sampling minus one
% curv_tol          - a scalar threshold
%                   - if the contribution of the curvature density function
%                     does not exceed this value, the curvature density   
%                     function is disregarded in the sampling calculation  
% lambda_s          - a scalar value specifying the contribution of the 
%                     arc-length density function
% lambda_kappa      - a scalar value specifying the contribution of the 
%                     curvature density function
% -------------------------------------------------------------------------
%% OUTPUT:
% param_points      - a 1*(m+1) vector of nurbs_curve parameter values,
%                     corresponding to the sampling points  
% -------------------------------------------------------------------------
%% SOURCE:
% title={Hybrid curve point distribution algorithms},
% author={Khamayseh, Ahmed and Kuprat, Andrew},
% journal={SIAM Journal on Scientific Computing},
% volume={23},
% number={5},
% pages={1464--1484},
% year={2002},
% publisher={SIAM}
% -------------------------------------------------------------------------

%% IMPLEMENTATION:
    M = 3*m; %Original: 5*m
    param_points = zeros(1,m+1);

    %Compute arclengths
    s = zeros(1,M+1);
    s(1) = l_start;
    lin_div = linspace(u_start,u_end,M+1);
    [~,valders] = nurbs_curve.DeriveCurve(numel(lin_div),lin_div,2);
    valders = squeeze(valders);

    %vals        = squeeze(valders(:,1,:));
    ders        = squeeze(valders(:,2,:));
    ders2       = squeeze(valders(:,3,:));
    % valdiffs    = diff(vals,1,2);
    % valdiffnrms = sum(valdiffs.^2,1);
    dernrms     = sqrt(sum(ders.^2,1));

    %Rescale such that the maximum scaled arclength is m
    %Add to ksi, weighted by lambda_s
    for i = 2:(M+1)
        s(i) = s(i-1)+dernrms(1,i);
    end
    s_M = s(end);
    s = s*(m/s_M);
    ksi = lambda_s*s;
    %Compute curvature weighted arclengths on fine grid
    %Check if curve has a nontrivial amount of curvature.
    %If so, normalize to m and add into ksi, weighted by lambda_kappa.
    %If not, use arclength instead.

    %ders_normed         = ders./(dernrms);
    %ders_normed_diffs   = diff(ders_normed,1,2);
    %diff_ders_normed    = sqrt(sum(ders_normed_diffs.^2,1));
    curvs               = sqrt(sum(cross(ders,ders2).^2,1))./(dernrms.^3);
    theta = zeros(1,M+1);
    theta(1,1) = curvs(1);
    for i = 2:(M+1)
        theta(i) = theta(i-1) + curvs(i)*dernrms(i);
    end
    theta_M = theta(end);

    if(theta_M>=curv_tol)
        theta = theta*(m/theta_M);
        ksi = ksi + lambda_kappa*theta;
    else
        ksi = ksi + lambda_kappa*s;
    end
    %Contributions due to attractor points would go here
    u_star = [u_start,u_end];
    for j = 1:2
        for i = 1:M
            ksi(i) = ksi(i)+lambda_pnts(j)*m*(asinh(100*(i/M-u_star(j)))+asinh(100*u_star(j)))/(asinh(100*(1-u_star(j)))+asinh(100*u_star(j)));
        end
    end
    
    %Obtain point distribution by inverting the grid function
    ksi(end) = m;
    ksi = [0,ksi];
    j=1;
%     for i = 2:(M+1)
%         while(j<=ksi(i))
%             param_points(j+1) = (i-1)/(M) - (1/(M))*((ksi(i)-j)/(ksi(i)-ksi(i-1)));
%             j = j + 1;
%         end
%     end
    for i = 1:(M+1)
        while(j<=ksi(i+1))
            param_points(j+1) = (i)/(M+2) - (1/(M+2))*((ksi(i+1)-j)/(ksi(i+1)-ksi(i)));
            j = j + 1;
        end
    end
  
    %Setting end point parameter manually for safety
    param_points = [param_points, 1];
    
    % Transform the output from interval [0,1] to [u_start, u_end]
    param_points = u_start + (param_points-param_points(1))*(u_end-u_start);
    % Make sure the endpoint is exact
    param_points(end) = u_end;

    %param_points(end) = 1.0;
end