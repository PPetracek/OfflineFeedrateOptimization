function fig = PlotColoredPaths(XY1, values1, XY2, values2, fontSize, lineWidth, title1, title2, varLabel)
% plotColoredPaths - Plots two 2D colored paths side by side with shared colorbar
%
% INPUTS:
%   XY1        - [Nx2] matrix of positions for path 1 (X, Y)
%   values1    - [Nx1] scalar values for coloring path 1
%   XY2        - [Mx2] matrix of positions for path 2 (X, Y)
%   values2    - [Mx1] scalar values for coloring path 2
%   fontSize   - Font size for labels and titles
%   lineWidth  - Line width of the paths
%   title1     - Title for subplot 1
%   title2     - Title for subplot 2
%   varLabel   - Label for the colorbar
%
% OUTPUT (optional):
%   fig        - Handle to the created figure

    % Determine common color limits
    allValues = [values1(:); values2(:)];
    clim = [min(allValues), max(allValues)];
   
    % Create fullscreen figure
    fig = figure('Units', 'normalized', 'OuterPosition', [0 0 1 1]);
    set(gca, "FontSize", fontSize);
    set(gca, "LineWidth", lineWidth);
    fontname("Arial")
    % Set up tiled layout
    t = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % First plot
    ax1 = nexttile(t, 1);
    ax1.LineWidth = 4; %2
    ax1.FontSize = fontSize; %22 
    hold(ax1, 'on');
    fontname("Arial")
    xlim([-42,2])
    ylim([-20,20])
    plotColorSurface(XY1, values1, lineWidth, clim);
    title(title1, 'FontSize', fontSize,'FontWeight','Normal');
    xlabel('X [mm]', 'FontSize', fontSize);
    ylabel('Y [mm]', 'FontSize', fontSize);
    axis equal; grid on;

    % Second plot
    ax2 = nexttile(t, 2);
    ax2.LineWidth = 4; 
    ax2.FontSize = fontSize;
    hold(ax2, 'on');
    fontname("Arial")
    hPlot = plotColorSurface(XY2, values2, lineWidth, clim);  % Capture one for colorbar
    title(title2, 'FontSize', fontSize,'FontWeight','Normal');
    xlabel('X [mm]', 'FontSize', fontSize);
    ylabel('Y [mm]', 'FontSize', fontSize);
    axis equal; grid on;

    % Shared colorbar linked to last axis
    cbh = colorbar(ax2);
    cbh.Label.String = varLabel;
    cbh.FontSize = fontSize;
    cbh.Layout.Tile = 'east';
    colormap(turbo);
    caxis(clim);

    % Link axes of both plots
    linkaxes([ax1,ax2],"xy");
end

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

