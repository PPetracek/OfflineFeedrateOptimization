function segments = fit_chebyshev_piecewise_interp(s, u, fcn_arclength, fcn_dsdu, fcn_to_fit, max_deg, tol)
% Recursively fits piecewise Chebyshev interpolants to du/ds data.
% Each segment ensures interpolation and bounded integral error.
segments = struct('s_start', {}, 's_end', {}, 'u_start', {}, ...
                  'coeffs', {}, 'elements', {});
i = 1;
%u_start = 0;


dbg = false; % Turn on for console messages

while i < length(s)
    best = [];
    % Try largest segments first (greedy)
    for j = min(length(s), i + max_deg + 1):-1:(i + 2)
        s_start = s(i);
        s_end = s(j);
        u_start = u(i);
        u_end = u(j);

        scale = (s_end-s_start)/2;

        degree = j - i - 1;
        
        coeffs = fit_chebyshev_interp(s_start, s_end, u_start, u_end, fcn_arclength, fcn_dsdu, fcn_to_fit, degree);
        cheb_integral = scale*compute_arc_length(coeffs, 1);

        % Compare with integral evaluation from previously evaluated values
        true_integral = u_end-u_start;
        err = abs(true_integral - cheb_integral);
        
        if(dbg)
            fprintf('Error: %.3e\n', err);    
        end
        
        if err <= tol
            best.s_start = s_start;
            best.s_end = s_end;
            best.u_start = u_start;
            best.coeffs = coeffs;
            best.elements = j-i+1;
            break;
        end
    end

    if isempty(best)
        %fprintf('Initial Chebyshev fit failed. Trying smaller segments...\n');
        
        % Attempt smaller segments with reduced degree
        success = false;
        for j_fallback = (i+2):min(length(s), i + max_deg + 1)
            s_start = s(i);
            s_end = s(j_fallback);
            u_start = u(i);
            u_end = u(j_fallback);
            
            degree = j_fallback - i - 1;
            coeffs = fit_chebyshev_interp(s_start, s_end, u_start, u_end, ...
                                          fcn_arclength, fcn_dsdu, fcn_to_fit, degree);
                                          
            scale = (s_end - s_start) / 2;
            cheb_integral = scale * compute_arc_length(coeffs, 1);
            true_integral = u_end - u_start;
            err = abs(true_integral - cheb_integral);
            
            if(dbg)
             fprintf('Fallback trial j=%d, deg=%d, err=%.3e\n', j_fallback, degree, err);
            end

            if err <= tol
                best = struct('s_start', s_start, 's_end', s_end, ...
                              'u_start', u_start, 'coeffs', coeffs, ...
                              'elements', j_fallback - i + 1);
                j = j_fallback;
                success = true;
                break;
            end
        end

        if ~success
            % Truly fallback to smallest segment with degree 1
            j = i + 1;
            s_start = s(i);
            s_end = s(j);
            u_start = u(i);
            u_end = u(j);
            degree = 1;
            coeffs = fit_chebyshev_interp(s_start, s_end, u_start, u_end, ...
                                          fcn_arclength, fcn_dsdu, fcn_to_fit, degree);
            best = struct('s_start', s_start, 's_end', s_end, ...
                          'u_start', u_start, 'coeffs', coeffs, ...
                          'elements', 1);

            if(dbg)
                fprintf('Fallback to truly minimal segment: i=%d\n', i);
            end
        end
    end

    %u_start = u_start +  scale*compute_arc_length(best.coeffs, 1);
    segments(end+1) = best; %#ok<AGROW>
    i = j;
end
end


