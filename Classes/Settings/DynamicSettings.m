classdef DynamicSettings < handle
    %DYNAMICSETTINGS Represents the tracking error constraint and the 
    %coefficients of the axis gains from the axial transfer functions
    %   Detailed explanation goes here
    
    properties
        epsilon_tracking
        alpha_v % A 2x1 vector of axis gains corresponding to velocity  
        alpha_a % A 2x1 vector of axis gains corresponding to acceleration
        alpha_j % A 2x1 vector of axis gains corresponding to jerk
    end
    
    methods
        function obj = DynamicSettings(epsilon_tracking_, alpha_v_, alpha_a_, alpha_j_)
            %DYNAMICSETTINGS Construct an instance of this class
            %   Detailed explanation goes here
            obj.epsilon_tracking = epsilon_tracking_;
            obj.alpha_v = alpha_v_;
            obj.alpha_a = alpha_a_;

            if nargin > 3
                obj.alpha_j = alpha_j_;
            end
        end
    end
end

