function curvature = ComputeCurvature(nurbs_curve, u)
%ComputeCurvature - Compute curvature for a given point on the curve


    % Derive the second derivative of the NURBS curve at parameter u
    [~, second_derivative] = nurbs_curve.DeriveCurve(2, u, 2);
    
    % Compute curvature based on the second derivative
    dx = second_derivative(1);
    dy = second_derivative(2);
    dz = second_derivative(3);
    
    curvature = sqrt(dx^2 + dy^2 + dz^2);
end

