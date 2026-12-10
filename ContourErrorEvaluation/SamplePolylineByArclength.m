function [PosSampled, PosSampledArclengths] = SamplePolylineByArclength(Pos, delta)
%SAMPLEPOLYLINEBYARCLENGTH Resample a 2D polyline with respect to arclength
% Duplicate output points are removed.

    if size(Pos,2) ~= 2
        error('Pos must be an Nx2 array.');
    end
    if delta <= 0
        error('delta must be positive.');
    end
    if size(Pos,1) < 2
        PosSampled = Pos;
        PosSampledArclengths = 0;
        return;
    end

    % Remove consecutive duplicate vertices
    dPos = diff(Pos,1,1);
    segLengths = hypot(dPos(:,1), dPos(:,2));
    keepVertex = [true; segLengths > 0];
    Pos = Pos(keepVertex,:);

    if size(Pos,1) < 2
        PosSampled = Pos(1,:);
        PosSampledArclengths = 0;
        return;
    end

    % Segment data
    PolyDirs = diff(Pos,1,1);
    PolyDirLengths = hypot(PolyDirs(:,1), PolyDirs(:,2));
    PolyDirNormalized = PolyDirs ./ PolyDirLengths;

    VertexArclengths = [0; cumsum(PolyDirLengths)];
    LTotal = VertexArclengths(end);
    NPolylines = numel(PolyDirLengths);

    % Uniform arclength samples
    UpsampleArclengths = (0:delta:LTotal).';
    if UpsampleArclengths(end) < LTotal
        UpsampleArclengths(end+1) = LTotal;
    end

    % Assign each sample arclength to a segment
    % segIdx(k) = index of segment containing UpsampleArclengths(k)
    segIdx = discretize(UpsampleArclengths, VertexArclengths);

    % Handle the last point exactly at LTotal
    segIdx(isnan(segIdx)) = NPolylines;

    % Local arclength within each segment
    sLocal = UpsampleArclengths - VertexArclengths(segIdx);

    % Evaluate sampled points vectorized
    UpsamplePoints = Pos(segIdx,:) + sLocal .* PolyDirNormalized(segIdx,:);

    % Merge with original vertices
    ArclengthsComplete = [UpsampleArclengths; VertexArclengths];
    PosComplete = [UpsamplePoints; Pos];

    % Sort by arclength
    [PosSampledArclengths, idx] = sort(ArclengthsComplete, 'ascend');
    PosSampled = PosComplete(idx,:);

    % Remove duplicate arclength entries
    tol = 1e-12;
    keep = [true; diff(PosSampledArclengths) > tol];
    PosSampledArclengths = PosSampledArclengths(keep);
    PosSampled = PosSampled(keep,:);
end

