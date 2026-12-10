function [jerk_ax] = GetAxialJerks(nurbsDersWRS, q_ders)
%GETAXIALJERKS Summary of this function goes here
%   (r'''(s)*q(s) + 1.5*r''(s)*q'(s) + 0.5*r'(s)q''(s))*sqrt(q(s)) = j(s)
%% IMPLEMENTATION:

    r_prime  = squeeze(nurbsDersWRS(:,2,:));
    r_2prime = squeeze(nurbsDersWRS(:,3,:));
    r_3prime = squeeze(nurbsDersWRS(:,4,:)); 
    
    q       = transpose(squeeze(q_ders(1,1,:)));
    q_prime = transpose(squeeze(q_ders(1,2,:)));
    q_2prime =transpose(squeeze(q_ders(1,3,:))); 

    jerk_ax = (r_3prime.*q + 1.5.*r_2prime.*q_prime + 0.5.*r_prime.*q_2prime).*sqrt(q);
end

