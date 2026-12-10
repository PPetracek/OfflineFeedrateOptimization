function [A2,b2,Aeq2,beq2,f2,lb2,ub2,scale] = ColScaleLP(A,b,Aeq,beq,f,lb,ub)
%COLSCALELP Column scale LP problem  by max abs in each column (use both A and Aeq)
    n = numel(f);

    sA   = full(max(abs(A),[],1));
    if isempty(Aeq)
        sAeq = zeros(1,n);
    else
        sAeq = full(max(abs(Aeq),[],1));
    end
    s = max([sA; sAeq], [], 1);
    s(s==0) = 1;

    D = spdiags(s(:),0,n,n);   % x = D*y  (columns scaled)
    A2   = A   * D;
    Aeq2 = Aeq * D;
    f2   = D' * f;

    lb2 = lb ./ s';
    ub2 = ub ./ s';

    b2   = b;
    beq2 = beq;

    scale = s;
end

