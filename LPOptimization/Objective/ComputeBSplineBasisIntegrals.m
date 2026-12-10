function [b_ints] = ComputeBSplineBasisIntegrals(knot_vector, degree)
%ComputeBSplineBasisIntegrals - compute the integrals of individual basis
%functions of a B-spline with a given knot vector
%% INPUT:
%
% knot_vector   - a 1*N vector of non-decreasing knot vector values.
% degree        - a positive scalar
%                 degree of the curve  
% -------------------------------------------------------------------------
%% OUTPUT:
%
% b_ints        - a 1*(numel(knot_vector)-degree-1) vector 
%                 i-th value is the integral of the i-th basis function  
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    n_control_points = numel(knot_vector)-degree-1;
    n_basis = n_control_points;

    % Initialize an array to store the values of integrals of basis functions
    b_ints = zeros(n_basis,1);
    
    % Get gaussian points and weights
    n_gauss = 4; % Selecting higher, but the following would suffice: ceil((degree+1)/2);
    [p,w] = GaussianQuadrature(n_gauss);

    % Loop through each basis function
    for i = 1:n_basis
        % The support of the i-th basis function is [t_i, t_{i+degree+1})
        
        % Prepare a B-spline with the i-th control vector equal to 1, 
        % otherwise zero - this means that evaluation of this spline
        % reduces to the evaluation of the i-th basis function
        ctrl = zeros(2,n_control_points);
        ctrl(2,i) = 1;

        % NRBMAK does not work with knot vectors that exceed [0,1]!
        % SPMAK does not have this issue
        nrb_i = spmak(knot_vector,ctrl);
    
        % Iterate over knot spans in the basis function support
        for j = 1 : degree + 1  
    
            a = knot_vector(i + (j-1));
            b = knot_vector(i + j);
    
            if(a==b)
                % Skip degenerate spans
                continue;
            end
    
            % Transform quadrature points from [-1,1] to [a,b]
            gauss_pnts = ((b-a)/2).*p+(a+b)/2;
           
            gauss_eval = fnval(nrb_i, gauss_pnts);
            gauss_eval = gauss_eval(2,:);
    
            % Contribution to the interval over the knot span
            increment = ((b-a)/2)*dot(w,gauss_eval);
            b_ints(i) = b_ints(i) + increment;
        end    
    end
end