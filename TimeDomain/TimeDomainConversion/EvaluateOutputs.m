function [Positions, CurveParameters, ArcParameters, ...
    nurbsDersWRS, qDers] = EvaluateOutputs( ...
    InterpolationPnts,sqf_curve,feedCorrectionValues)

    ArcParameters = InterpolationPnts;
    
    if isempty(InterpolationPnts)
    
        Positions = [];
        CurveParameters = [];
        nurbsDersWRS = [];
        qDers = [];
    
        return;
    end
    
    % Convert arclength parameter to original curve parameter.
    CurveParameters = ...
        feedCorrectionValues.EvaluateCurveParameters(InterpolationPnts);
    
    % Toolpath derivatives with respect to arclength.
    nurbsDersWRS = EvaluateNURBSDersWRLength_C( ...
        feedCorrectionValues.CurveONW,CurveParameters);
    
    % Squared-feedrate derivatives.
    [~,qDers] = sqf_curve.DeriveCurve( ...
        numel(ArcParameters),ArcParameters,3);
    
    % Cartesian positions.
    Positions = nrbeval( ...
        feedCorrectionValues.CurveNRBMAK,CurveParameters);

end

