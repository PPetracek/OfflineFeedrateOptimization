function fig = plotContourPath(data,folder)
% Journal renderer adapted from F120_figureBPillarContourVSTrackingErrorColorComparison.m.
outputFile = fullfile(folder,"fig_f120_bpillar_tracking_vs_contour_color_comparison.eps");
figWidth = 17.5; % cm
figHeight = 14*4/3; % cm
fontName = 'Latin Modern Roman';
fontSize = 9;
legendFontSize = 9;
lineWidth = 3;
axisLineWidth = 1;
exportPDF = true;

fig = figure;
fig.Units = 'centimeters';
fig.Position(3:4) = [figWidth figHeight];

ax1 = subplot(1,2,1,'Parent',fig);
ax2 = subplot(1,2,2,'Parent',fig);
ax1.LooseInset = ax1.TightInset;
ax2.LooseInset = ax2.TightInset;

xy = (data.limited.xy_mm-min(data.limited.xy_mm,[],1)).';
trackingColor = data.limited.trackingNorm_mm;
contourColor = data.limited.contourError_mm;

xTicks = [0,100,200,300,400,500,570];
yTicks = [0,200,400,600,800,1000,1200,1415];

surface(ax1, ...
    [xy(1,:); xy(1,:)], ...
    [xy(2,:); xy(2,:)], ...
    zeros(2,numel(xy(1,:))), ...
    [trackingColor(:)'; trackingColor(:)'], ...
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
xlim(ax1, [0,570]);
ylim(ax1, [0,1415]);
xticks(ax1, xTicks);
yticks(ax1, yTicks);
xlabel(ax1, "X [mm]", "Interpreter","latex");
ylabel(ax1, "Y [mm]", "Interpreter","latex");
title(ax1, "Tracking error magnitude", 'FontSize',fontSize, 'Interpreter','latex');

surface(ax2, ...
    [xy(1,:); xy(1,:)], ...
    [xy(2,:); xy(2,:)], ...
    zeros(2,numel(xy(1,:))), ...
    [contourColor(:)'; contourColor(:)'], ...
    'FaceColor', 'none', ...
    'EdgeColor', 'interp', ...
    'LineWidth', lineWidth);

axis(ax2, 'equal');
grid(ax2, 'on');
xlim(ax2, [0,570])
ylim(ax2, [0,1415]);
xticks(ax2, xTicks);
yticks(ax2, yTicks);
xlabel(ax2, "X [mm]", "Interpreter","latex");
ylabel(ax2, "Y [mm]", "Interpreter","latex");
ax2.Layer = 'bottom';
ax2.GridAlpha = 1;
ax2.LineWidth = lineWidth;
ax2.GridColor = [0.85 0.85 0.85];
ax2.FontSize = fontSize;

tracking_magnitude_limit = sqrt(2)*data.limited.trackingLimit_mm;
tracking_magnitude_limit = round(10*tracking_magnitude_limit)./10;
title(ax2, "Contour error magnitude", 'FontSize',fontSize, 'Interpreter','latex');

cmap = turbo(256);
colormap(fig,cmap);

clim(ax1,[0 tracking_magnitude_limit]);
clim(ax2,[0 tracking_magnitude_limit]);

drawnow;

ax1.Units = 'normalized';
ax2.Units = 'normalized';

plotPos1 = tightPosition(ax1);
plotPos2 = tightPosition(ax2);

currentGap = plotPos2(1) - (plotPos1(1) + plotPos1(3));
targetGap = 0.15;

shift = (currentGap-targetGap)/2;

p1 = ax1.Position;
p2 = ax2.Position;

p1(1) = p1(1) + shift;
p2(1) = p2(1) - shift;

ax1.Position = p1;
ax2.Position = p2;

drawnow;

axPos1 = ax1.Position;
axPos2 = ax2.Position;

plotPos1  = tightPosition(ax1);
plotPos2  = tightPosition(ax2);
labelPos1 = tightPosition(ax1,'IncludeLabels',true);
labelPos2 = tightPosition(ax2,'IncludeLabels',true);

leftEdge  = min(plotPos1(1),plotPos2(1));
rightEdge = max(plotPos1(1)+plotPos1(3), ...
                plotPos2(1)+plotPos2(3));

unionWidth = rightEdge-leftEdge;

bottomEdge = min(labelPos1(2),labelPos2(2));

cb = colorbar(ax2,'southoutside');

cb.Ticks = [0:0.05:tracking_magnitude_limit];
cb.Label.String = 'Error magnitude [mm]';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = fontSize;
cb.Ruler.TickLabelRotation = 0;
cb.Ruler.TickLabelGapOffset = 0;
cb.AxisLocation = 'out';

drawnow;

ax1.Position = axPos1;
ax2.Position = axPos2;

cb.Units = 'normalized';

barHeight = 0.02;
gap = 0.01;

cb.Position = [ ...
    leftEdge, ...
    bottomEdge-gap-barHeight, ...
    unionWidth, ...
    barHeight];

drawnow;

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
