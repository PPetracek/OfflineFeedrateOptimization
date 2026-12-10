classdef FeedrateCorrectionValues < handle
    %FEEDRATECORRECTIONVALUES Summary of this class goes here
    %   Detailed explanation goes here
    
    properties

        CurveNRBMAK;
        DIR; % Director where OPEN NURBS WRAPPER is located
        MaxMSE; % S (distance) as a function of U (curve parameter) is appproximated within this error

        UValues;
        LValues;

        Coefs;
        Indices;

        UPointsAtLPoints;
        TotalLength;
    end
    
    methods
        function obj = FeedrateCorrectionValues(CurveNRBMAK_, DIR_)
            %FEEDRATECORRECTIONVALUES Construct an instance of this class
            %   Detailed explanation goes here

            obj.CurveNRBMAK = CurveNRBMAK_;
            obj.DIR = DIR_;
            obj.MaxMSE = 10^(-6);
            
            obj.FitFeedCorrPoly();
            obj.EvaluateFeedCorrPoly();
        end
        
        function FitFeedCorrPoly(obj)
            %METHOD1 Summary of this method goes here
            %   Detailed explanation goes here

            NurbsONW = InitializeONWFromNRBMAK(obj.CurveNRBMAK, obj.DIR);
            
            [obj.UValues, obj.LValues]  = AdaptiveSimpsonForNurbs_C(NurbsONW, 0.000, 1.000, 10^(-11), 10, 0.0);
            [obj.Coefs, obj.Indices]    = FitFCPolynomialAdaptive_C(NurbsONW, obj.UValues, obj.LValues, obj.MaxMSE);

            obj.TotalLength = obj.LValues(end);
        end

        function EvaluateFeedCorrPoly(obj)

            obj.UPointsAtLPoints = EvaluateFeedrateCorrectionPol(obj.LValues, obj.Coefs, obj.Indices, obj.LValues);
        end

        function uvals =  EvaluateUAtS(obj,vals)
            
            uvals = EvaluateFeedrateCorrectionPol(vals, obj.Coefs, obj.Indices, obj.LValues);
        end

    end
end

