function fig = plotShurikenFeed(data,folder)
% Journal renderer adapted from figureShurikenFeedrateArclength.m.
outputFile = fullfile(folder,"fig_shuriken_feedrate_arclength.eps");
figWidth = 7.628; % cm
figHeight = 6; % cm
fontName = 'Latin Modern Roman';
fontSize = 8;
legendFontSize = 8;
lineWidth = 1.4;
axisLineWidth = 0.6;
exportPDF = true;

fig = figure;
fig.Units = 'centimeters';
fig.Position(3:4) = [figWidth figHeight];

fig.Units = 'centimeters';

F_linear = data.linear.feed_mm_s*0.06;
F_true = data.minimumTime.feed_mm_s*0.06;

hold on
grid on

plot(data.linear.arclength_mm, F_linear, 'LineWidth', lineWidth);
plot(data.minimumTime.arclength_mm, F_true, 'LineWidth', lineWidth);

xlabel('Toolpath arclength [mm]', "Interpreter","latex");
ylabel('Feedrate [m/min]', "Interpreter","latex")

ylim([0, 12]);
set(gca, 'YTick', [0,2,4,6,8,10,12], ...
    'YTickLabel', {'0', '2', '4', '6', '8', '10', '12'});

legend({'Maximize squared feedrate integral', 'Minimize time'}, ...
    "Interpreter","latex", ...
    "Location","northoutside");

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
