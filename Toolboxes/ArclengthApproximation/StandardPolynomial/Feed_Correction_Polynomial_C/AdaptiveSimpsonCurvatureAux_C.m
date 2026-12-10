function [Uvalues, Lvalues, numberOfInputs] = AdaptiveSimpsonCurvatureAux_C(nurbs_curve, a, b, epsilon, S, f_a, f_b, f_c, bottom, Uvalues, Lvalues, numberOfInputs)
    c = (a+b)/2; h = b-a;
    d = (a+c)/2; e = (c+b)/2;

    [~,nrbs_der] = nurbs_curve.DeriveCurve(2, [d, e], 2);

    f_d = sqrt(nrbs_der(1,2,1)^(2) + nrbs_der(2,2,1)^(2) + nrbs_der(3,2,1)^(2));
    f_e = sqrt(nrbs_der(1,2,2)^(2) + nrbs_der(2,2,2)^(2) + nrbs_der(3,2,2)^(2));

    % Estimate curvature
    curvature_d = ComputeCurvature(nurbs_curve, d);
    curvature_e = ComputeCurvature(nurbs_curve, e);
    
    % % If the curvature exceeds a threshold, increase the density
    % curvatureThreshold = 2;  % You can adjust this threshold based on the behavior
    % if curvature_d > curvatureThreshold
    %     epsilon = epsilon / 4;  % Increase the density by decreasing epsilon
    % 
    % end
    % if curvature_e > curvatureThreshold
    %     epsilon = epsilon / 4;  % Increase the density by decreasing epsilon
    % end
    % 
    % % Dynamically adjust epsilon based on curvature (smaller epsilon for higher curvature)
    % epsilonLeft = epsilon / (1 + curvature_d);
    % epsilonRight = epsilon / (1 + curvature_e);


    % Compute the curvature gradient between points d and e
    curvature_gradient = abs(curvature_e - curvature_d) / (e - d);

    % Dynamically adjust epsilon based on curvature gradient (larger gradient means higher resolution)
    epsilonLeft = epsilon / (1 + curvature_d + curvature_gradient);
    epsilonRight = epsilon / (1 + curvature_e + curvature_gradient);


    SLeft  = (h/12)*(f_a + 4*f_d + f_c);
    SRight = (h/12)*(f_c + 4*f_e + f_b);

    S2 = SLeft + SRight;
    if(bottom <= 1 || abs(S2-S) <= (10*epsilon)) 
        numberOfInputs = numberOfInputs + 1;

        Uvalues(1,numberOfInputs) = b;
        Lvalues(1,numberOfInputs) = Lvalues(1,numberOfInputs-1) + S2;
        return;
    else
        % Continue recursion with adjusted epsilon
        [Uvalues, Lvalues, numberOfInputs] = AdaptiveSimpsonCurvatureAux_C(nurbs_curve, a, c, epsilonLeft, SLeft, f_a, f_c, f_d, bottom-1, Uvalues, Lvalues, numberOfInputs); 
        [Uvalues, Lvalues, numberOfInputs] = AdaptiveSimpsonCurvatureAux_C(nurbs_curve, c, b, epsilonRight, SRight, f_c, f_b, f_e, bottom-1, Uvalues, Lvalues, numberOfInputs);
        return;
    end
end