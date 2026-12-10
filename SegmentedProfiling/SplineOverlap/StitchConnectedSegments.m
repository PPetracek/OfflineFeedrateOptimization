function [CSegment,KSegment] = StitchConnectedSegments(C1,K1,C2,K2,u1_start,u1_end, u2_start,u2_end,degree)
%ExtractSegmentFromConnected - given two splines of same degree where the
%first spline connects to the second at some point, extract a spline
%starting at the first spline at point before the connection point
%and ending at the second spline at a point after the connection point.
%This function assumes that the connection between the curves is C2.
%Knot removal is attempted at the end. The function returns the curve with
%the lowest connection point knot multiplicity possible while preserving
%the curve shape.
%% INPUT:
% C1, K1            - control points and knot vector of the first spline
% C2, K2            - control points and knot vector of the second spline
% u_start           - cut-off point of the first spline
% u_end             - cut-off point of the second spline
% degree            - common degree of both curves
%                   - default value: 3
% -------------------------------------------------------------------------
%% OUTPUT:
% CSegment          - control points of the connecting spline
% KSegment          - knot vector of the connecting spline
% -------------------------------------------------------------------------
%% IMPLEMENTATION:

    % Condition checking
    % if(u_start<K1(1) || u_start>K1(end))
    %     error("ExtractSegmentFromConnected.m:Start point is outside the first spline domain!");
    % end
    % 
    % if(u_end>K2(end))
    %     error("ExtractSegmentFromConnected.m:End point is past the second spline domain!");
    % end
    % 
    % if(u_end<=u_start)
    %     error("ExtractSegmentFromConnected.m:End point is smaller or equal than start point!");
    % end
    % 
    % if(u_end<=K1(end))
    %     error("ExtractSegmentFromConnected.m:End point smaller or equal than connection point!");
    % end
    % 
    % if(~any(K2==K1(end)))
    %     error("ExtractSegmentFromConnected.m:First spline does not end at at knot of second spline!");
    % end
    % 
    % if(K1(end)>=K2(end))
    %     error("ExtractSegmentFromConnected.m:First spline knot vector ends at or beyond knot end of second spline!");
    % end
    % 
    % if(K1(end)<K2(1))
    %     error("ExtractSegmentFromConnected.m:First spline knot vector ends before knot start of second spline!");
    % end

    %% Impl:
    if(nargin == 6)
        degree = 3;
    end

    % First: Insert first knot of curve 2 to the first spline 
    [CStart,KStart] = ExtractSplineSegment(C1,K1,u1_start,u1_end,degree);
    [CEnd,KEnd]     = ExtractSplineSegment(C2,K2,u2_start,u2_end,degree);


    % [CStart,KStart,~,~] = CutSplineAtKnot(C1,K1,u1_end,degree);
    % [~,~,CStart,KStart] = CutSplineAtKnot(CStart,KStart, u1_start,degree);

    % Endpoint of the left segment and starting point of the right segment
    % are doubled
    % This makes the connection point knot have multiplicity=degree
    KSegment = [KStart(1:end-1),KEnd(degree+2:end)];
    CSegment = [CStart(:,1:end-1),CEnd(:,1:end)];

    %% Decrease the multiplicity of the triple knot at the 
    %% connection point 
    % (making sure the curve is C2 continuous at that point) even after
    % the control points are shifted (e.g. by an optimization process)
    % TODO: Remake this part into a single function call 
    
    % Decrease multiplicity to two
    [CSegment2,KSegment2,result2] = RemoveTripleKnotOnce(CSegment,KSegment,KStart(end));
    if(result2)

        % Decrease multiplicity to one
        [CSegment1,KSegment1,result1] = RemoveDoubleKnotOnce(CSegment2,KSegment2,KStart(end));

        if(result1)

            CSegment = CSegment1;
            KSegment = KSegment1;
        else
            % Return result with knot multiplicity two 
            CSegment = CSegment2;
            KSegment = KSegment2;
            warning("Failed to decrease connection knot multiplicity to one!");
        end
    else
        % Return result with multiplicity three
        warning("Failed to decrease connection knot multiplicity to two!");
    end
end