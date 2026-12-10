function h = plotColorSurface(XY, values, lineWidth, clim)
% plotColorSurface - Plots a 2D path as a colored surface (thin ribbons)
% so that it can link to colorbar properly

    x = XY(:,1);
    y = XY(:,2);
    c = values(:);

    % Create a dummy Z value
    z = zeros(size(x));

    % Create NaN-separated segments for proper color interpolation
    x_seg = [x(1:end-1)'; x(2:end)'];
    y_seg = [y(1:end-1)'; y(2:end)'];
    z_seg = [z(1:end-1)'; z(2:end)'];
    c_seg = [c(1:end-1)'; c(2:end)'];

    h = surface(x_seg, y_seg, z_seg, c_seg, ...
        'EdgeColor', 'interp', ...
        'FaceColor', 'none', ...
        'LineWidth', lineWidth);

    caxis(clim);
end

