classdef FeedrateCorrectionCheb < handle
%FEEDRATECORRECTIONCHEB Use adaptive fitting of Chebyshev polynomials
%to approximate the arclength-to-spline parameter relationship
%  The approach consists of the following steps:
% 1. Precompute the arclength integrals for each knot span, use these
%    values to efficiently compute the arclength of curve over intervals 
%    [0,u] for given parameters of u. Gauss-Legendre quadrature is used   
%    to estimate arclength   
% 
% 2. Discretize the curve by placing a certain number of Chebyshev nodes 
%    within each knot span. Use the Gauss-Legendre quadrature to evaluate   
%    the arclengths at these discretization points
%
% 3. Adaptively fit Chebyshev polynomials to the values of du/ds at the 
%    discrete arclength values from previous step
%
% 4. When queried to estimate arclengths at general values of u, integrate 
%    the corresponding Chebyshev spline. This can be done efficiently 
%    because integrals of Chebyshev polynomials are themselves 
%    a linear combination of two Chebyshev polynomials of different degrees
% -------------------------------------------------------------------------


    
    properties
        DIR;            % Directory where OPEN NURBS WRAPPER is located
        CurveNRBMAK;    % NRBMAK representation of the NURBS curve
        CurveONW;       % OpenNurbsWrapper representation of the NURBS curve
        
        FcnArclength;   % Function handle: Evaluate cumulative arclength over interval [0, u]
        FcndSdU;        % Function handle: Evaluate ds/du at values of u
        FcndUdS;        % Function handle: Evaluate du/ds at values of u

        UValues;        % Curve parameter values used in discretization
        LValues;        % Arclength parameter values corresponding to UValues
        
        ChebyshevSegments; % Array of structs with the following parameters:
                           % s_start:   Arclength at segment start
                           % s_end:     Arclength at segment end 
                           % u_start:   Curve parameter at segment start
                           % coeffs:    Chebyshev coefficents
                           % elements:  Number of elements used in
                           %            Chebyshev interpolation

        TotalLength;    % Curve arclength as estimated by the GL quadrature
    end
    
    methods (Access = public)
        function obj = FeedrateCorrectionCheb(CurveNRBMAK_, DIR_)
            %FEEDRATECORRECTIONCHEB Discretize curve and fit piecewise
            %Chebyshev approximation of the arclength to curve parameter
            %relationship

            obj.CurveNRBMAK = CurveNRBMAK_;
            obj.DIR = DIR_;
            obj.CurveONW = InitializeONWFromNRBMAK(obj.CurveNRBMAK, obj.DIR);

            obj.InitializeDerivativeHandles();
            obj.ComputeGLQuadrature();
            obj.ComputeDiscretization();
            obj.FitPiecewiseChebyshev();
        end

        function U = EvaluateCurveParameters(obj, Arclengths)
             %EVALUATECURVEPARAMETER - Estimate curve parameters 
             % for provided arclengths
             %using the previously fitted approximation of du/ds
             U = evaluate_u_of_s_optimized(Arclengths, obj.ChebyshevSegments);
             
             % Force values to lie in [0,1]
             % Small violations can ocurr in the vicinity of boundary
             % points
             U = min(max(0,U),1);
        end

        function S = EvaluateArclengths(obj, CurveParameters)
            %EVALUATEARCLENGTHS - Estimate arclengths for provided
            %curve parameters using Gauss-Legendre quadrature based on
            %precomputed results
            S = obj.FcnArclength(CurveParameters);
        end
    end

    methods (Access = private)
     
        function InitializeDerivativeHandles(obj)
            %INITIALIZEDERIVATIVEHANDLES Initialize function handles that
            %compute the values of ds/du and du/ds at values of curve
            %parameter analytically
            obj.FcndSdU = @(u)ComputeDsDu(obj.CurveONW,u);
            obj.FcndUdS = @(u)ComputeDuDs(obj.CurveONW,u);
        end
        
        function ComputeGLQuadrature(obj)
            %COMPUTEGLQUADRATURE Initialize a function handle capable of
            %evaluating arclength from the start of the curve at values 
            %of curve parameter. Use the quadrature to evaluate the total
            %curve arclength
            %   The evaluation uses Gauss-Legendre quadrature. Integrals
            %   over individual knot spans are precomputed to increase
            %   efficiency

            glDegree = 100;
            [spanArcLengths, glNodes, glWeights] = ...
                SplineCumSpanArclengths( ...
                    obj.CurveONW, ...
                    obj.CurveNRBMAK.order-1, ...
                    obj.CurveNRBMAK.knots, ...
                    glDegree);

            obj.FcnArclength = @(u)SplineArclengthUpToOptimized(u, ...
                obj.CurveONW, ...
                obj.CurveNRBMAK.order-1, ...
                obj.CurveNRBMAK.knots, ...
                spanArcLengths, ...
                glNodes, glWeights);

            obj.TotalLength = obj.FcnArclength(1);
        end

        function ComputeDiscretization(obj)
            %COMPUTEDISCRETIZATION - Discretize the knot vector by placing
            %a number of chebyshev nodes inside each knot span. Arclength
            %at these values are computed as well as the values of du/ds
            %These values are later fitted by piecewise Chebyshev
            %representation
            nodes_per_span = 12;
            obj.UValues = uniform_chebyshev_nodes(obj.CurveNRBMAK.knots, obj.CurveNRBMAK.order-1, nodes_per_span, obj.TotalLength);
            obj.LValues = obj.FcnArclength(obj.UValues);
        end

        function FitPiecewiseChebyshev(obj)
            %FITPIECEWISECHEBYSHEV - Fit a piecewise Chebyshev polynomial
            %to the values of Lvalues, DuDsValues
            % The estimation of u from s is then performed by integrating
            % this approximation over the corresponding segment
            degreeChebyshev = 3;
            tolIntegral = max(1e-6,1e-5/max(1,obj.TotalLength));

            obj.ChebyshevSegments = fit_chebyshev_piecewise_interp( ...
                obj.LValues, ...
                obj.UValues, ...
                obj.FcnArclength, ...
                obj.FcndSdU, ...
                obj.FcndUdS, ...
                degreeChebyshev, ...
                tolIntegral);
        end

    end

end