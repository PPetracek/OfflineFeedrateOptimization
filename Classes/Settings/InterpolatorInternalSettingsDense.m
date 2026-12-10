classdef InterpolatorInternalSettingsDense < handle
    %INTERPOLATORINTERNALSETTINGS Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        
        DIR;                        % Directory where the OpenNurbsWrapper is located
        FeedrateCurveDegree;        % Degree of the feedrate curve 
        PPUL;                       % Number of control points of feedrate profile curve per unit of length of trajectory curve
        EvalPointsPerControlPoint;  % Number of constraint evaluation points per control point
        MaxControlPoints;
        MinControlPoints;
        CurvatureTolerance;

        MaxMSE; % S (distance) as a function of U (curve parameter) is appproximated within this error
    end
    
    methods
        function obj = InterpolatorInternalSettingsDense(FeedrateCurveDegree_, ...
                PPUL_, ...
                EvalPointsPerControlPoints_,...
                MaxControlPoints_, ...
                MinControlPoints_, ...
                CurvatureTolerance_)
           
            obj.MaxMSE = 10^(-12);
            obj.DIR = GetONWrapperPath();

            if nargin == 0
                obj.FeedrateCurveDegree = 3;
                obj.PPUL = 5;
                obj.EvalPointsPerControlPoint = 1;
                obj.MaxControlPoints = 300;
                obj.MinControlPoints = 3*obj.FeedrateCurveDegree;
                obj.CurvatureTolerance = 1*10^(-8);
            elseif nargin == 1
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
            elseif nargin == 2
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
                obj.PPUL = PPUL_;
            elseif nargin == 3
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
                obj.PPUL = PPUL_;
                obj.EvalPointsPerControlPoint = EvalPointsPerControlPoints_;
            elseif nargin == 4
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
                obj.PPUL = PPUL_;
                obj.EvalPointsPerControlPoint = EvalPointsPerControlPoints_;
                obj.MaxControlPoints = MaxControlPoints_;
            elseif nargin == 5
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
                obj.PPUL = PPUL_;
                obj.EvalPointsPerControlPoint = EvalPointsPerControlPoints_;
                obj.MaxControlPoints = MaxControlPoints_;
                obj.MinControlPoints = MinControlPoints_;
            elseif nargin == 6
                obj.FeedrateCurveDegree = FeedrateCurveDegree_;
                obj.PPUL = PPUL_;
                obj.EvalPointsPerControlPoint = EvalPointsPerControlPoints_;
                obj.MaxControlPoints = MaxControlPoints_;
                obj.MinControlPoints = MinControlPoints_;
                obj.CurvatureTolerance = CurvatureTolerance_;
            else
                error("The constructor of InterpolatorInternalSettings expects from 0 to 5 inputs");
            end
        end

    end
end

