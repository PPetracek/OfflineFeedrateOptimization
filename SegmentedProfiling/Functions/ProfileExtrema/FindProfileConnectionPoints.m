function [s,val] = FindProfileConnectionPoints(kntVec, ctrlPnts, mode, minSquareProminence, FCmd, endpointOffset)
%FINDPROFILECONNECTIONPOINTS Select either first or last suitable
%connection point from a spline feedrate profile
%Points are either local minima, maxima, or plateaus where value is
%close to programmed feedrate. If none such point can be found, the
%midpoint of the knot vector is selected instead
%% INPUT:
% kntVec
% ctrlPnts
% mode                      - char array. Either 'first' or 'last'
% minSquareProminence       - minimal squared prominence of feed [mm/s]^2
% FCmd                      - commanded feedrate ([mm/s])
% endpointOffset            - offset from kntVec endpoints 
%                             (used in case constraints cause kinks 
%                              in the spline profile near endpoints)
% -------------------------------------------------------------------------
%% OUTPUT:
% s                         - parameter value of selected connection point
% val                       - value of spline at s      
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    if(nargin <6) || isempty(endpointOffset)
        endpointOffset = 0;
    end

    extrema = GetFeedrateProfileLocalMinimaAndMaxima(...
        kntVec,...
        ctrlPnts,...
        minSquareProminence,...
        FCmd,...
        endpointOffset);

    if ~(strcmp(mode, 'first') || strcmp(mode, 'last'))
        error('FindProfileConnectionPoints: The mode parameter must be either: ''first'' or ''last'' ')
    end

    s = []; val = [];
    plateau = [];
    sp = spmak(kntVec(:)', ctrlPnts(:)');
    
    %% FIRST
    if strcmp(mode, 'first')
        
        if ~isempty(extrema.sOffsetIntervals)
            plateau = extrema.sOffsetIntervals(1,1);
        end
        
        if ~isempty(extrema.minS)
            s = extrema.minS(1);
        else
            if ~isempty(extrema.maxS)
                s = extrema.maxS(1);
            end
        end

        if isempty(plateau) && isempty(s)
            warning("No suitable connection point found. Picking segment midpoint\n");
            s = (kntVec(1)+kntVec(end))/2;

        else
            if isempty(s)
                s = plateau;
            elseif ~isempty(plateau) % Both plateau and s are nonempty
                s = min(s, plateau);
            end
        end

        val  = fnval(sp, s);
        return;
    end

    %% LAST
    if strcmp(mode, 'last')

        if ~isempty(extrema.sOffsetIntervals)
            plateau = extrema.sOffsetIntervals(end,2);
        end
        
        if ~isempty(extrema.minS)
            s = extrema.minS(end);
        else
            if ~isempty(extrema.maxS)
                s = extrema.maxS(end);
            end
        end

        if isempty(plateau) && isempty(s)
            warning("No suitable connection point found. Picking segment midpoint\n");
            s = (kntVec(1)+kntVec(end))/2;

        else
            if isempty(s)
                s = plateau;
            elseif ~isempty(plateau) % Both plateau and s are nonempty
                s = max(s, plateau);
            end
        end
        
        val  = fnval(sp, s);
        return;
    end
end

