function [SegmentBoundaries, NSegments] = GetSegmentBoundaries(LTot, LSegment, LOverlap, LStart)


    assert(LOverlap<LSegment, "Overlap length must be smaller than segment length!");

    NSegments  = floor((LTot-LOverlap)/(LSegment-LOverlap));
    NSegments = max(NSegments,1); % At least one segment


    SegmentBoundaries = zeros(NSegments,2);


    for iSegment = 1 : NSegments
        if(iSegment<NSegments)

            SegmentBoundaries(iSegment,1) = (iSegment-1)*LSegment - (iSegment-1)*LOverlap;
            SegmentBoundaries(iSegment,2) = (iSegment)*LSegment - (iSegment-1)*LOverlap;

        else
            % Final segment: end at LTot
            SegmentBoundaries(iSegment,1) = (iSegment-1)*LSegment - (iSegment-1)*LOverlap;
            SegmentBoundaries(iSegment,2) = LTot;
        end
    end

    SegmentBoundaries = SegmentBoundaries + LStart;

end