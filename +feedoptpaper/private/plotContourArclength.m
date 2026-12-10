function fig = plotContourArclength(data,folder)
% Journal renderer adapted from F120_figureBPillarTrackingVSContourArclength.m.
outputFile = fullfile(folder,"fig_f120_bpillar_tracking_vs_contour_arclength.eps");
figWidth = 17.5; % cm
figHeight = 8; % cm
fontName = 'Latin Modern Roman';
fontSize = 9;
legendFontSize = 10;
lineWidth = 1;
axisLineWidth = 1.2;
exportPDF = true;

L = data.limited.arclength_mm;
Lend = ceil(data.pathLength_mm);
err_tracking = data.limited.trackingNorm_mm;
err_contour = data.limited.contourError_mm;
tracking_magnitude_limit = sqrt(2)*data.limited.trackingLimit_mm;
y_limit = ceil(20*max([tracking_magnitude_limit;err_tracking;err_contour]))/20;

fig = figure;
fig.Units = 'centimeters';
fig.Position(3:4) = [figWidth figHeight];

ax = axes(fig);
ax.Units = 'normalized';

ax.Position = [0.09 0.12 0.875 0.74];

hold(ax,'on');
grid(ax,'on');

plot(ax,L,err_contour,'LineWidth',lineWidth);
plot(ax,L,err_tracking,'LineWidth',lineWidth);
yline(tracking_magnitude_limit, 'LineStyle','-.','Color', [1,0,0], 'LineWidth',lineWidth);

xlabel(ax,'Toolpath arclength [mm]', ...
    'Interpreter','latex');

ylabel(ax,'Error [mm]', ...
    'Interpreter','latex');

xlim(ax,[0, Lend]);
xticks(ax, [0, 1000, 2000, 3000, Lend])
ylim(ax,[0 y_limit]);
yticks(ax,0:0.05:y_limit);

axPos = ax.Position;

lgd = legend(ax, ...
    {'Contour err.','Tracking err. magnitude', 'Tracking err. magnitude limit'}, ...
    'Interpreter','latex', ...
    'Location','northoutside', ...
    'Orientation','horizontal', ...
    'Box','off');
lgd.FontName = fontName;
lgd.FontSize = legendFontSize;

drawnow;

ax.Position = axPos;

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
