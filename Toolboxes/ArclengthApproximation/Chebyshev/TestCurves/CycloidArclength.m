function [splineObj, exactArclength] = CycloidArclength(T, r)
    % T is the total parameter range for the cycloid (end point)
    % r is the radius for the cycloid

    % Step 1: Generate cycloid points (parametric equations)
    t_vals = linspace(0, T, 100); % Parameter t
    x = r * (t_vals - sin(t_vals));
    y = r * (1 - cos(t_vals));

    % Plot the Cycloid
    figure;
    plot(x, y, 'b-', 'LineWidth', 2);
    title('Cycloid Curve');
    xlabel('x');
    ylabel('y');
    axis equal;
    grid on;

    % Step 2: Compute Exact Arclength (analytical formula)
    % Exact arclength of cycloid from t=0 to t=T
    exactArclength = 8 * r * sin(T / 4)^2;

    % Display the exact arclength
    fprintf('Exact Arclength (Cycloid) = %.4f\n', exactArclength);

    % Step 3: Approximate Arclength using your method
    % Fit a B-Spline or NURBS to the cycloid points
    % Note: We're fitting a B-Spline here for simplicity; NURBS would need weighted control points
    splineObj = spapi(4, t_vals, [x; y]); % Degree 3 B-Spline (Cubic)
end

