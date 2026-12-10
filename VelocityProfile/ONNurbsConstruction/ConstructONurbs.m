function [nurbs] = ConstructONurbs(CtrlPnts, kntVec)
%CONSTRUCTONURBS Summary of this function goes here
%   Detailed explanation goes here
    
    dir = GetONWrapperPath();
    NRBMAK_sqf_curve = nrbmak(transpose(CtrlPnts(:)),kntVec);
    ONW_nurbs = mex_interface(str2fun(dir)); % str2fun allows us to use the full path, so the mex need not be on our path
    CtrlPntCount = size(NRBMAK_sqf_curve.coefs,2);
    KntCount = size(NRBMAK_sqf_curve.knots,2);
    result = ONW_nurbs.InitCurve(NRBMAK_sqf_curve.order-1, 1, CtrlPntCount, NRBMAK_sqf_curve.coefs, KntCount, kntVec);

    nurbs = ONW_nurbs;
end

