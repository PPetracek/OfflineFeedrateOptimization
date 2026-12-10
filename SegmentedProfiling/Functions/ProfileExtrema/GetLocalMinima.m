function [firstMinVal, lastMinVal, firstMinX, lastMinX] = GetLocalMinima(vals, x, minProminence)
    n = numel(vals);
    
    if nargin < 2 || numel(x) ~= n
        error('x must be provided and must have the same length as vals.');
    end
    
    % Guard against short vectors
    if n < 3
        error('Need at least 3 points to define local minima excluding boundaries.');
    end

    % Find local minima indices (excluding endpoints)
    %localMinIdx = find(vals(2:end-1) < vals(1:end-2) & vals(2:end-1) < vals(3:end)) + 1;
    
    [~, localMinIdx] = findpeaks(-vals, MinPeakProminence=minProminence^2);

    if isempty(localMinIdx)
        % No local minima found: use value at the middle index
        % Find the point of global maximum

        %[M,maxIdx] = max(vals);
        
        %if(~isempty(maxIdx) && maxIdx~=1 && maxIdx~=n)
            
            % firstMinVal = M;
            % lastMinVal = M;
            % firstMinX = x(maxIdx);
            % lastMinX = x(maxIdx);

        %else
            % Select the middle point, the values are flat, either monotone or constant 
            midIdx = floor((n + 1)/2);
            firstMinVal = vals(midIdx);
            lastMinVal  = vals(midIdx);
            firstMinX   = x(midIdx);
            lastMinX    = x(midIdx);
        %end

    elseif isscalar(localMinIdx)
        % Only one local minimum
        idx = localMinIdx(1);
        firstMinVal = vals(idx);
        lastMinVal  = vals(idx);
        firstMinX   = x(idx);
        lastMinX    = x(idx);

    else
        % Two or more local minima
        firstIdx = localMinIdx(1);
        lastIdx  = localMinIdx(end);
        firstMinVal = vals(firstIdx);
        lastMinVal  = vals(lastIdx);
        firstMinX   = x(firstIdx);
        lastMinX    = x(lastIdx);
    end
end
