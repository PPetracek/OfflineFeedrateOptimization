function [CR,KR, result] = RemoveTripleKnotOnce(C,K,u, tol)

    result = false;
    CR = [];
    KR = [];

    if(nargin==3)
        tol = 1e-4;
    end

    
    s = sum(K==u);

    if(s ~=3)
        error("Knot must have multiplicity equal to degree (=3)");
    end

    idx_last = find(K==u,1,"last");
    idx_first = find(K==u,1,"first");
    

    alpha = (u-K(idx_first-1))/(K(idx_last+1)-K(idx_first-1));

    d = C(:,idx_last-s) - (alpha.*C(:,idx_last-s+1)+(1-alpha).*C(:,idx_last-s-1));

    if(max(abs(d))<=tol*max(C(:)))
        
        CR = C;
        CR(:,idx_last-s) = [];
        KR = K;
        KR(idx_last) = [];

        result = true;
    else
        warning("Cannot remove knot, lack of continuity");
        
    end

end