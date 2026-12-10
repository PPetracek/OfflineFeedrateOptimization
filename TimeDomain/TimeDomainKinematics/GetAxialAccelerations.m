function [acc_ax] = GetAxialAccelerations(nurbsDersWRS, q_ders)
%GETAXIALACCELERATIONS Summary of this function goes here
%   r''(s)*q(s) + 0.5*r'(s)*q'(s) = a(s)
%% IMPLEMENTATION:

    r_2prime = squeeze(nurbsDersWRS(:,3,:));
    r_prime  = squeeze(nurbsDersWRS(:,2,:));

    q = transpose(squeeze(q_ders(1,1,:)));
    q_prime = transpose(squeeze(q_ders(1,2,:)));

    acc_ax = r_2prime.*q + 0.5.*r_prime.*q_prime;
end

