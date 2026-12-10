function [CtrlPntsSection,KntVecSection] = ExtractSplineSegment(CtrlPnts,KntVec,u_start,u_end, degree)

    if((u_start<KntVec(1)) | (u_end>KntVec(end)))
        
        error("ExtractSplineSegment.m :Boundary points are not in spline domain");
    end

    if(u_start>=u_end)
        error("ExtractSplineSegment.m : Starting point must be smaller than end point!");
    end

    if(nargin==4)
        degree = 3;
    end

    % Extract from u_start forward
    [~,~,CtrlRight,KntRight] = CutSplineAtKnot(CtrlPnts,KntVec,u_start,degree);
    % Cut off part beyond u_end
    [CtrlPntsSection,KntVecSection,~,~] = CutSplineAtKnot(CtrlRight,KntRight,u_end,degree);
end