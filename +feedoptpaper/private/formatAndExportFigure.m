function formatAndExportFigure(fig, outputFile, widthCm, fontSize, opts)
%FORMATANDEXPORTFIGURE Format and export a MATLAB figure for publication.
%
%   formatAndExportFigure(fig, outputFile, widthCm, fontSize)
%
%   Formats FIG for publication at the requested physical figure width,
%   preserves the current figure aspect ratio, applies consistent
%   typography, and exports the result as tightly cropped vector graphics
%   using EXPORTGRAPHICS.
%
%   Example:
%
%       fig = figure;
%       plot(x, y1, 'LineWidth', 1.1);
%       hold on;
%       plot(x, y2, '--', 'LineWidth', 1.1);
%
%       xlabel('Arclength $s$ [mm]', 'Interpreter', 'latex');
%       ylabel('Feedrate $F$ [mm/s]', 'Interpreter', 'latex');
%       legend('LP', 'NLP', 'Location', 'best');
%
%       formatAndExportFigure( ...
%           fig, ...
%           "figures/feedrate.eps", ...
%           7.628, ...
%           6);
%
%   Name-value options:
%
%       FontName
%           Font used for axes, legends, colorbars, and text.
%           Default: "Times New Roman"
%
%       HeightCm
%           Explicit figure height in cm. If omitted, the current
%           figure aspect ratio is preserved.
%
%       LegendFontSize
%           Legend font size in points.
%           Default: same as fontSize.
%
%       AxesLineWidth
%           Axes border/tick line width.
%           Default: 0.75
%
%       TickDir
%           "in", "out", "both", or "none".
%           Default: "out"
%
%       LineWidth
%           If specified, sets the line width of ordinary Line objects
%           and Surface objects used to render colored curves.
%           Default: NaN (leave unchanged).
%
%       MarkerSize
%           If specified, sets MarkerSize for ordinary Line objects
%           that use markers.
%           Default: NaN.
%
%       Grid
%           true/false. Enables/disables the major grid on all axes.
%           Default: false.
%
%       Box
%           "on", "off", or "preserve".
%           Default: "preserve".
%
%       ExportPDF
%           Also export a tightly cropped vector PDF next to the EPS.
%           Default: false.
%
%   Notes:
%
%   - EPS and PDF are exported using EXPORTGRAPHICS with
%     ContentType="vector".
%
%   - EXPORTGRAPHICS tightly crops the exported graphic around the
%     actual figure contents, including labels, legends and colorbars.
%
%   - In desktop MATLAB R2024a, EXPORTGRAPHICS does not yet provide
%     Width/Height/Padding name-value arguments. WIDTHCM therefore sets
%     the physical size of the MATLAB figure before export. Because the
%     exported graphic is tightly cropped, the EPS bounding-box width can
%     be slightly smaller than WIDTHCM.
%
%   - The figure is left at its final publication dimensions after
%     export to allow visual inspection.

arguments
    fig
    outputFile {mustBeTextScalar}
    widthCm (1,1) double {mustBePositive}
    fontSize (1,1) double {mustBePositive}

    opts.FontName {mustBeTextScalar} = "Times New Roman"
    opts.HeightCm (1,1) double = NaN
    opts.LegendFontSize (1,1) double = NaN
    opts.AxesLineWidth (1,1) double {mustBePositive} = 0.75
    opts.TickDir {mustBeMember(opts.TickDir, ...
        ["in","out","both","none"])} = "out"
    opts.LineWidth (1,1) double = NaN
    opts.MarkerSize (1,1) double = NaN
    opts.Grid (1,1) logical = false
    opts.Box {mustBeMember(opts.Box, ...
        ["on","off","preserve"])} = "preserve"
    opts.ExportPDF (1,1) logical = false
end

%% ------------------------------------------------------------------------
% VALIDATE INPUTS
% -------------------------------------------------------------------------

if ~isgraphics(fig, 'figure')
    error('formatAndExportFigure:InvalidFigure', ...
        'The first input must be a valid MATLAB figure handle.');
end

if ~isnan(opts.HeightCm) && opts.HeightCm <= 0
    error('formatAndExportFigure:InvalidHeight', ...
        'HeightCm must be positive when specified.');
end

if ~isnan(opts.LegendFontSize) && opts.LegendFontSize <= 0
    error('formatAndExportFigure:InvalidLegendFontSize', ...
        'LegendFontSize must be positive when specified.');
end

if ~isnan(opts.LineWidth) && opts.LineWidth <= 0
    error('formatAndExportFigure:InvalidLineWidth', ...
        'LineWidth must be positive when specified.');
end

if ~isnan(opts.MarkerSize) && opts.MarkerSize <= 0
    error('formatAndExportFigure:InvalidMarkerSize', ...
        'MarkerSize must be positive when specified.');
end


%% ------------------------------------------------------------------------
% OUTPUT FILE
% -------------------------------------------------------------------------

outputFile = char(outputFile);

[outputDir, outputName, outputExt] = fileparts(outputFile);

if isempty(outputExt)
    outputExt = '.eps';
    outputFile = fullfile(outputDir, [outputName outputExt]);

elseif ~strcmpi(outputExt, '.eps')
    error('formatAndExportFigure:InvalidExtension', ...
        'outputFile must have the extension .eps (or no extension).');
end

if ~isempty(outputDir) && ~isfolder(outputDir)
    mkdir(outputDir);
end


%% ------------------------------------------------------------------------
% DETERMINE FINAL FIGURE DIMENSIONS
% -------------------------------------------------------------------------

fig.Units = 'centimeters';

pos = fig.Position;

if pos(3) <= 0 || pos(4) <= 0
    error('formatAndExportFigure:InvalidFigureSize', ...
        'The current figure has invalid dimensions.');
end

if isnan(opts.HeightCm)
    aspectRatio = pos(4) / pos(3);
    heightCm = widthCm * aspectRatio;
else
    heightCm = opts.HeightCm;
end

% Keep screen location while changing physical figure dimensions.
fig.Position(3:4) = [widthCm heightCm];


%% ------------------------------------------------------------------------
% FIGURE-LEVEL SETTINGS
% -------------------------------------------------------------------------

fig.Color = 'w';

% Retain Painters for predictable vector rendering where applicable.
fig.Renderer = 'painters';

fig.InvertHardcopy = 'off';


%% ------------------------------------------------------------------------
% AXES
% -------------------------------------------------------------------------

ax = findall(fig, 'Type', 'axes');

for k = 1:numel(ax)

    ax(k).FontName = char(opts.FontName);
    ax(k).FontSize = fontSize;

    ax(k).LineWidth = opts.AxesLineWidth;
    ax(k).TickDir = char(opts.TickDir);

    % Keep grid/ticks behind plotted data.
    ax(k).Layer = 'bottom';

    if opts.Grid
        grid(ax(k), 'on');
    else
        grid(ax(k), 'off');
    end

    if opts.Box ~= "preserve"
        box(ax(k), char(opts.Box));
    end
end


%% ------------------------------------------------------------------------
% COLORBARS
% -------------------------------------------------------------------------

cb = findall(fig, 'Type', 'colorbar');

for k = 1:numel(cb)
    cb(k).FontName = char(opts.FontName);
    cb(k).FontSize = fontSize;
end


%% ------------------------------------------------------------------------
% TEXT OBJECTS
% -------------------------------------------------------------------------

% Includes axis labels, titles, annotations implemented as Text objects,
% and colorbar labels where accessible through the graphics hierarchy.

txt = findall(fig, 'Type', 'text');

for k = 1:numel(txt)
    txt(k).FontName = char(opts.FontName);
    txt(k).FontSize = fontSize;
end


%% ------------------------------------------------------------------------
% LEGENDS
% -------------------------------------------------------------------------

if isnan(opts.LegendFontSize)
    legendFontSize = fontSize;
else
    legendFontSize = opts.LegendFontSize;
end

lgd = findall(fig, 'Type', 'legend');

for k = 1:numel(lgd)
    lgd(k).FontName = char(opts.FontName);
    lgd(k).FontSize = legendFontSize;
    lgd(k).Box = 'off';
end


%% ------------------------------------------------------------------------
% DATA LINE WIDTHS
% -------------------------------------------------------------------------

if ~isnan(opts.LineWidth)

    % Ordinary Line objects.
    ln = findall(fig, 'Type', 'line');

    for k = 1:numel(ln)
        ln(k).LineWidth = opts.LineWidth;
    end

    % Surface objects can be used to render continuously colored lines.
    sf = findall(fig, 'Type', 'surface');

    for k = 1:numel(sf)
        sf(k).LineWidth = opts.LineWidth;
    end
end


%% ------------------------------------------------------------------------
% MARKER SIZES
% -------------------------------------------------------------------------

if ~isnan(opts.MarkerSize)

    ln = findall(fig, 'Type', 'line');

    for k = 1:numel(ln)
        if ~strcmp(ln(k).Marker, 'none')
            ln(k).MarkerSize = opts.MarkerSize;
        end
    end
end


%% ------------------------------------------------------------------------
% EXPORT
% -------------------------------------------------------------------------

% Force all pending graphics/layout updates before determining the
% export bounding box.
drawnow;

% Tight-cropped vector EPS.
exportgraphics( ...
    fig, ...
    outputFile, ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

% Optional tightly cropped vector PDF.
if opts.ExportPDF

    pdfFile = fullfile(outputDir, [outputName '.pdf']);

    exportgraphics( ...
        fig, ...
        pdfFile, ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'white');
end


%% ------------------------------------------------------------------------
% STATUS
% -------------------------------------------------------------------------

fprintf('Saved figure: %s\n', outputFile);

if opts.ExportPDF
    fprintf('Saved PDF:    %s\n', pdfFile);
end

fprintf('Figure size before tight crop: %.3f x %.3f cm\n', ...
    widthCm, heightCm);

fprintf('Base font size: %.1f pt\n', fontSize);

end

