function sVals = SplineArclengthUpTo(uVals, nurbsCurve, degree, knots, spanLengths, glNodes, glWeights)
% SplineArcLengthUpTo: Compute arclengths from the beggining up to specified array of curve parameters
%% Uses precomputed arclengths of basis functions in combination with a GaussLegendre quadrature
%% INPUTS:
% uVals: parameter values for which arclengths are to be computed
% nurbsCurve: a NRBMAK nurbs curve
% degree: degree of the nurbs curve
% knots: knot vector
% spanLengths: Precomputed integrals of individual knot spans
% glNodes: Nodes of Gauss-Legendre quadrature over [-1,1]
% glWeigths: Weights of Gauss-Legendre quadrature over [-1,1]

%% IMPLEMENTATION:

    % Sanity check, to avoid numerical issues
    uVals = max(0,min(uVals,1));
    numSpans = length(knots) - (degree+1);

    numVals = numel(uVals);
    sVals = zeros(size(uVals));

    for i_val = 1 : numVals
        for span = 1:numSpans

            u0 = knots(span + degree);
            u1 = knots(span + degree + 1);
            
            u = uVals(i_val);

            if u < u0
                break;  % We're done, all other spans have values larger than u
            end
            if(u == u1) % Knot span endpoint
                sVals(i_val) = spanLengths(span);
                break;
            end
    
            if((u>=u0) && (u<u1))
    
                % Determine actual integration limits
                a = u0;
                b = min(u1, u);

                assert(b>=a, 'Interval limits switched!');
                
                % Map GL nodes from [-1,1] to [a,b]
                uEval = ((b - a) / 2) * glNodes + (a + b) / 2;
                
                % Evaluate spline derivative norm at each quadrature point
        
                % Compute derivatives
                [~,ders] = nurbsCurve.DeriveCurve(numel(uEval) , transpose(uEval), 1);
          
                %Evaluate the integrand
                integrand = transpose(vecnorm(squeeze(ders(:,2,:))));
                
        
                % Apply quadrature
                integral = ((b - a) / 2) * sum(glWeights .* integrand);

                if(integral<0)
                    fprintf('Integrand in arclenth computation is negative!. Values: %.4f\n', integral);
                end

                if(span>1)
                    sVals(i_val) = sVals(i_val) + spanLengths(span-1);
                end

                sVals(i_val) = sVals(i_val) + integral;
    
                break; % Move on to next point
            end
            if u < u1
                break;  % Stop after handling the partial span
            end
        end
    end

    sVals = reshape(sVals,[],1);
end

