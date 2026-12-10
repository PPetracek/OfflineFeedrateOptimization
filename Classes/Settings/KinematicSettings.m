classdef KinematicSettings < handle
    %KINEMATICSETTINGS Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        VMax;
        AMax;
        JMax;

        FCmd;
        PathAMax;
        PathJMax;

        VXConveyor;

        % Minimal feedrate which the axes are capable of; 
        % Used to avoid fixed points at feedrate profile start
        % (at zero feed and acc the Taylor approach )
        FMin = 5*(1/60);         % [mm/s] 
    end
    
    methods
        function obj = KinematicSettings(FCmd_, VMax_, AMax_, JMax_, PathAMax_, PathJMax_, VXConveyor_)
            %KINEMATICSETTINGS Construct an instance of this class
            %   Detailed explanation goes here

            if nargin == 4
                % Path Acceleration and Path Jerk unspecified
                obj.FCmd = FCmd_;
                obj.VMax = VMax_;
                obj.AMax = AMax_;
                obj.JMax = JMax_;
    
                obj.PathAMax = norm(AMax_);
                obj.PathJMax = norm(JMax_);
            
                obj.VXConveyor = 0;
            elseif nargin == 6
                
                obj.FCmd = FCmd_;
                obj.VMax = VMax_;
                obj.AMax = AMax_;
                obj.JMax = JMax_;
    
                obj.PathAMax = PathAMax_;
                obj.PathJMax = PathJMax_;
                obj.VXConveyor = 0;
            elseif nargin == 7

                obj.FCmd = FCmd_;
                obj.VMax = VMax_;
                obj.AMax = AMax_;
                obj.JMax = JMax_;
    
                obj.PathAMax = PathAMax_;
                obj.PathJMax = PathJMax_;
                obj.VXConveyor = VXConveyor_;
            else
                error("The class KinematicSettings expects 4,6 or 7 arguments");
            end
        end % ! Constructor
    end
end

