function [vel_ax] = GetAxialVelocities(nurbsDersWRS, q_ders)
%GETAXIALVELOCITIES Summary of this function goes here
%   r'(s)*sqrt(q(s)) = v(s)


%% IMPLEMENTATION:

    

    r_prime = squeeze(nurbsDersWRS(:,2,:));
    q = sqrt(squeeze(q_ders(1,1,:)));

    vel_ax = r_prime.*transpose(q);

end

