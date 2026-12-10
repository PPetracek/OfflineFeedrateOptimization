function [track_err_ax] = GetAxialTrackingErrorVAJ(nurbsDersWRS, q_ders, alpha_v, alpha_a, alpha_j)
%GETAXIALTRACKINGERRORVA Summary of this function goes here
%   Detailed explanation goes here
%GETAXIALJERKS Summary of this function goes here
%   alpha_v*v + alpha_a*a + alpha_j*j = track_err, i.e
%   track_err = 
%   alpha_v*[r'(s)*sqrt(q(s))] + 
%   alpha_a*[r''(s)*q(s) + 0.5*r'(s)*q'(s)] +
%   alpha_j*sqrt(q)*[r'''(s)*q(s) + 1.5*r''(s)*q'(s) + 0.5*r'(s)*q''(s)]
%% IMPLEMENTATION:

    r_prime  = squeeze(nurbsDersWRS(:,2,:));
    r_2prime = squeeze(nurbsDersWRS(:,3,:));
    r_3prime = squeeze(nurbsDersWRS(:,4,:));
    
    q       = transpose(squeeze(q_ders(1,1,:)));
    q_prime = transpose(squeeze(q_ders(1,2,:)));
    q_primeprime = transpose(squeeze(q_ders(1,3,:)));

    alpha_v = alpha_v(:);
    % Fill to 3D if not set
    if(size(alpha_v,1) < 3)
        alpha_v(3) = 0;
    end

    alpha_a = alpha_a(:);
    % Fill to 3D if not set
    if(size(alpha_a,1) < 3)
        alpha_a(3) = 0;
    end
    
    alpha_j = alpha_j(:);
    % Fill to 3D if not set
    if(size(alpha_j,1) < 3)
        alpha_j(3) = 0;
    end


    track_err_ax = ...
        alpha_v.*(r_prime.*sqrt(q)) + ...
        alpha_a.*(r_2prime.*q + 0.5*r_prime.*q_prime) + ...
        alpha_j.*sqrt(q).*(r_3prime.*q + 1.5*r_2prime.*q_prime + 0.5*r_prime.*q_primeprime);
end

