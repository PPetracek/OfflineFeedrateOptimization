function [proj_points, d, seg_indices, t_projections] = ClosestPointPolylineToPolyline(FirstPos, SecondPos)
%CLOSESTPOINTPOLYLINETOPOLYLINE Project each query vertex onto a planar polyline.
%   [P,D,J,T] = ClosestPointPolylineToPolyline(REF,Q) returns the closest
%   point P(i,:) on REF to Q(i,:), its Euclidean distance D(i), the original
%   segment index J(i), and the fraction T(i) along that segment, in [0,1].
%   REF is N-by-2 (N >= 2) and Q is M-by-2 (M >= 1). Coordinates and
%   distances use the same units. Outputs are double precision.
%
%   Segment j joins REF(j,:) to REF(j+1,:). To include a closing segment,
%   repeat the first reference vertex at the end. Repeated consecutive
%   vertices define point segments with T = 0. Equal computed distances
%   select the smallest original segment index, including at a closed seam.
%   Queries are independent. At a crossing, J need not follow traversal order.
%   D is measured at the query vertices only.

    validateattributes(FirstPos, {'numeric'}, {'2d','real','finite','ncols',2}, mfilename, 'FirstPos');
    validateattributes(SecondPos, {'numeric'}, {'2d','real','finite','ncols',2}, mfilename, 'SecondPos');
    if size(FirstPos,1) < 2 || isempty(SecondPos)
        error('ClosestPointPolylineToPolyline:InvalidInput', ...
            'Supply at least two reference vertices and one query vertex.');
    end
    ref = double(FirstPos);
    queries = double(SecondPos);
    a = ref(1:end-1,:);
    b = ref(2:end,:);
    ab = b - a;

    % Scale one factor of the dot product. This avoids squaring tiny segment
    % lengths and keeps exact duplicates as valid point candidates.
    scale = max(abs(ab),[],2);
    isPoint = (scale == 0);
    scale(isPoint) = 1;
    direction = ab ./ scale;
    denominator = sum(ab .* direction,2);
    denominator(isPoint) = 1;

    % A leaf contains consecutive original segments. An internal box encloses
    % both children. This bounds the distance to every segment in its subtree.
    blockSize = 32;
    nSeg = size(a,1);
    nLeaves = ceil(nSeg/blockSize);
    [boxMin, boxMax] = segmentBoxes(a, b, blockSize, nLeaves);
    stackSize = ceil(log2(nLeaves)) + 1;
    stack = zeros(stackSize,1);
    lowerBound = zeros(stackSize,1);

    nQuery = size(queries,1);
    proj_points = zeros(nQuery,2);
    d = zeros(nQuery,1);
    seg_indices = zeros(nQuery,1);
    t_projections = zeros(nQuery,1);
    for i = 1:nQuery
        q = queries(i,:);
        bestDistance = Inf;
        bestIndex = Inf;
        top = 1;
        stack(top) = 1;
        lowerBound(top) = 0;
        while top > 0
            node = stack(top);
            bound = lowerBound(top);
            top = top - 1;
            if bound > bestDistance
                continue
            end
            if node < nLeaves
                children = [2*node; 2*node+1];
                gap = max(0, max(boxMin(children,:) - q, q - boxMax(children,:)));
                bounds = hypot(gap(:,1),gap(:,2));
                % Push the nearer child last so it supplies an early bound.
                if bounds(1) < bounds(2)
                    children = flipud(children);
                    bounds = flipud(bounds);
                end
                stack(top+1:top+2) = children;
                lowerBound(top+1:top+2) = bounds;
                top = top + 2;
                continue
            end

            first = (node - nLeaves)*blockSize + 1;
            ids = first:min(first + blockSize - 1, nSeg);
            t = sum((q - a(ids,:)) .* direction(ids,:),2) ./ denominator(ids);
            t = min(1, max(0, t));
            % Interpolate from the nearer end to retain endpoint precision.
            p = a(ids,:) + t .* ab(ids,:);
            nearEnd = (t > 0.5);
            if any(nearEnd)
                p(nearEnd,:) = b(ids(nearEnd),:) - (1-t(nearEnd)) .* ab(ids(nearEnd),:);
            end
            [candidateDistance, k] = min(hypot(q(1)-p(:,1), q(2)-p(:,2)));
            j = ids(k);
            if candidateDistance < bestDistance || (candidateDistance == bestDistance && j < bestIndex)
                bestDistance = candidateDistance;
                bestIndex = j;
                proj_points(i,:) = p(k,:);
                t_projections(i) = t(k);
            end
        end
        d(i) = bestDistance;
        seg_indices(i) = bestIndex;
    end
end

function [boxMin, boxMax] = segmentBoxes(a, b, blockSize, nLeaves)
    % Leaves occupy nLeaves:2*nLeaves-1 in the binary tree. Padding the last
    % block with its last segment only affects the box construction.
    nSeg = size(a,1);
    ids = reshape(min(1:nLeaves*blockSize, nSeg), blockSize, nLeaves);
    nNodes = 2*nLeaves - 1;
    boxMin = zeros(nNodes,2);
    boxMax = zeros(nNodes,2);
    for dim = 1:2
        lo = min(a(:,dim), b(:,dim));
        hi = max(a(:,dim), b(:,dim));
        boxMin(nLeaves:end,dim) = min(reshape(lo(ids),size(ids)),[],1).';
        boxMax(nLeaves:end,dim) = max(reshape(hi(ids),size(ids)),[],1).';
    end
    for node = nLeaves-1:-1:1
        left = 2*node;
        boxMin(node,:) = min(boxMin(left,:), boxMin(left+1,:));
        boxMax(node,:) = max(boxMax(left,:), boxMax(left+1,:));
    end
end
