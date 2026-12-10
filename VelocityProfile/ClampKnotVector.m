function [kntVecClamped] = ClampKnotVector(kntVec, degree)
%ClampKnotVector - clamp a vector based on a part of knot vector, the
%vector may already be clamped on one side
%% IMPLEMENTATION:


    mult_first = histc(kntVec,kntVec(1));
    mult_last  = histc(kntVec,kntVec(end));

    rep_first = degree+1-mult_first;
    rep_last = degree+1-mult_last;

    prefix  = repmat(kntVec(1)  , 1, rep_first);
    postfix = repmat(kntVec(end), 1, rep_last);

    kntVecClamped = [prefix, kntVec, postfix]; 
end