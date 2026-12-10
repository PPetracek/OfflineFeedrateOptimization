function [CR,KR, result] = RemoveDoubleKnotOnce(C,K,u, tol)

    result = false;
    degree = 3;
    CR = [];
    KR = [];

    if(nargin==3)
        tol = 1e-9;
    end

    
    s = sum(K==u);

    if(s ~=2)
        error("Knot must have multiplicity equal to degree-1 (=2)");
    end

    r = find(K==u,1,"last");
    
    i = r-degree;
    j = i+1;

    alphai = (u-K(i))/(K(i+degree+1)-K(i));
    alphaj = (u-K(j))/(K(j+degree+1)-K(j));

    P2i = (C(:,i) - (1-alphai).*C(:,i-1))./alphai;
    P2j = (C(:,j)-alphaj.*C(:,i+2))./(1-alphaj);

    d = P2i-P2j;
    if(max(d)<tol*max(C(:)))
        
        KR = K;
        KR(r) = [];

        CR = C;
        CR(:,i) = P2i;
        CR(:,i+1) = [];

        result = true;
    else
        warning("Cannot remove knot, lack of continuuity");
    end
end

