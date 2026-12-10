function fig = plotShurikenPath(data,folder)
% Journal renderer adapted from figureShurikenToolpathColorComparison.m.
outputFile = fullfile(folder,"fig_shuriken_color_comparison.eps");
Positions_true = data.minimumTime.xy_mm.';
Positions_linear = data.linear.xy_mm.';

figWidth = 7.628; % cm
figHeight = 7.5; % cm
fontName = 'Latin Modern Roman';
fontSize = 4;
legendFontSize = 4;
lineWidth = 1.2;
axisLineWidth = 0.4;
exportPDF = true;

fig = figure;
fig.Units = 'centimeters';
fig.Position(3:4) = [figWidth figHeight];

ax1 = subplot(2,1,1,'Parent',fig);
ax2 = subplot(2,1,2,'Parent',fig);
ax1.LooseInset = ax1.TightInset;
ax2.LooseInset = ax2.TightInset;

p1 = ax1.Position;
p2 = ax2.Position;

shift = 0.025;   % adjust to taste

p1(2) = p1(2) - shift;   % move upper subplot down
p2(2) = p2(2) + shift;   % move lower subplot up

ax1.Position = p1;
ax2.Position = p2;

fig.Units = 'centimeters';

F_linear = data.linear.feed_mm_s*0.06;
F_true = data.minimumTime.feed_mm_s*0.06;

colorTicks = [0,1,2,3,4,5,6,7,8,9,10,11];

Positions_true = Positions_true - Positions_true(:,1);
Positions_linear = Positions_linear - Positions_linear(:,1);

Positions_true(1,:) = Positions_true(1,:) + 20;
Positions_linear(1,:) = Positions_linear(1,:) + 20; 

surface(ax1, ...
    [Positions_linear(1,:); Positions_linear(1,:)], ...
    [Positions_linear(2,:); Positions_linear(2,:)], ...
    zeros(2,numel(Positions_linear(1,:))), ...
    [F_linear(:)'; F_linear(:)'], ...
    'FaceColor', 'none', ...
    'EdgeColor', 'interp', ...
    'LineWidth', lineWidth);

axis(ax1, 'equal');
grid(ax1, 'on');
ax1.LineWidth = lineWidth;
ax1.Layer = 'bottom';
ax1.GridAlpha = 1;
ax1.GridColor = [0.85 0.85 0.85];
ax1.FontSize = fontSize;
xlim(ax1, [-20,20])
ylim(ax1, [-20,20]);
xlabel(ax1, "X [mm]", "Interpreter","latex");
ylabel(ax1, "Y [mm]", "Interpreter","latex");
title(ax1, "Maximize squared-feedrate integral", "Interpreter","latex");

surface(ax2, ...
    [Positions_true(1,:); Positions_true(1,:)], ...
    [Positions_true(2,:); Positions_true(2,:)], ...
    zeros(2,numel(Positions_true(1,:))), ...
    [F_true(:)'; F_true(:)'], ...
    'FaceColor', 'none', ...
    'EdgeColor', 'interp', ...
    'LineWidth', lineWidth);

axis(ax2, 'equal');
grid(ax2, 'on');
xlim(ax2, [-20,20])
ylim(ax2, [-20,20]);
xlabel(ax2, "X [mm]", "Interpreter","latex");
ylabel(ax2, "Y [mm]", "Interpreter","latex");
ax2.Layer = 'bottom';
ax2.GridAlpha = 1;
ax2.LineWidth = lineWidth;
ax2.GridColor = [0.85 0.85 0.85];
ax2.FontSize = fontSize;
title(ax2, "Minimize time", "Interpreter","latex");

cmap = hsv(256);
cmap = cmap(1:188,:);
colormap(fig,cmap);

clim(ax1,[0 11]);
clim(ax2,[0 11]);

drawnow;

ax2.Units = 'normalized';

axPos0   = ax2.Position;
plotPos  = tightPosition(ax2);
labelPos = tightPosition(ax2, 'IncludeLabels',true);

cb = colorbar(ax2,'southoutside');
cb.Ticks = colorTicks;
cb.Label.String = 'Feedrate [m/min]';
cb.Label.Interpreter = 'latex';
cb.Ruler.TickLabelRotation = 0;
cb.Ruler.TickLabelGapOffset = 0;
cb.AxisLocation = "out";
drawnow;

ax2.Position = axPos0;

cb.Units = 'normalized';

barHeight = 0.025;
gap       = 0.01;

cb.Position = [ ...
    plotPos(1), ...                         % same left edge as plot
    labelPos(2) - gap - barHeight, ...     % below axes + labels
    plotPos(3), ...                         % EXACT same visible width
    barHeight];

formatAndExportFigure( ...
    fig, ...
    outputFile, ...
    figWidth, ...
    fontSize, ...
    'HeightCm',figHeight, ...
    'LegendFontSize',legendFontSize, ...
    'Grid',true, ...
    'LineWidth',lineWidth, ...
    'AxesLineWidth',axisLineWidth, ...
    'FontName',fontName, ...
    'ExportPDF',exportPDF);
end
