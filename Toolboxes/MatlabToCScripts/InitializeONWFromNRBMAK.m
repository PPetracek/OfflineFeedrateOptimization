function ONW_nurbs = InitializeONWFromNRBMAK(NRBMAK_nurbs, dir)
%%INPUT: 
%       NRBMAK_nurbs   - nurbs structure created by nrbmak
%       dir            - variable containing the path to current folder where OpenNURBSWrapper.mex resides 
%%OUTPUT: 
%       ONW_nurbs      - OpenNURBSWrapper structure initialized with the
%       data from NRBMAK_NURBS
%
    ONW_nurbs = mex_interface(str2fun(dir)); % str2fun allows us to use the full path, so the mex need not be on our path
    %nrbmak stores the control points as 4-dim homogeneous coordinates
    CtrlPntCount = size(NRBMAK_nurbs.coefs,2);
    KntCount = size(NRBMAK_nurbs.knots,2);
    result = ONW_nurbs.InitCurve(NRBMAK_nurbs.order-1, 1, CtrlPntCount, NRBMAK_nurbs.coefs, KntCount, NRBMAK_nurbs.knots);
    if(result ~= 1)
       error('Could not initialize ONWrapperCurve!'); 
    end    
end