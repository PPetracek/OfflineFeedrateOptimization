function [nurbs] = ConstructONurbsRow(CtrlPnts, kntVec, degree)
%CONSTRUCTONURBSRow - construct when control points are in rows
    
    if(nargin == 2)
        degree = 3;
    end

    nPnts = numel(kntVec)-(degree+1);
    if(size(CtrlPnts,1) == nPnts)
        CtrlPnts = transpose(CtrlPnts);
    end

    if(~any(size(CtrlPnts)==nPnts))
        error(["ConstructONurbsRow: " + ...
            "Length of knot vector and number of control points do not match degree = " + num2str(degree) + newline +...
            "Did you mean to specify degree other than 3 (default)?"]);
    end

    dir = GetONWrapperPath();
    NRBMAK_sqf_curve = nrbmak(CtrlPnts,kntVec);
    ONW_nurbs = mex_interface(str2fun(dir)); % str2fun allows us to use the full path, so the mex need not be on our path
    CtrlPntCount = size(NRBMAK_sqf_curve.coefs,2);
    KntCount = size(NRBMAK_sqf_curve.knots,2);
    result = ONW_nurbs.InitCurve(NRBMAK_sqf_curve.order-1, 1, CtrlPntCount, NRBMAK_sqf_curve.coefs, KntCount, kntVec);

    nurbs = ONW_nurbs;
end