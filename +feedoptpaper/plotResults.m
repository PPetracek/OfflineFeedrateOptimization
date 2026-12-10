function figures = plotResults(data,folder)
%PLOTRESULTS Render exclusively from the saved numerical arrays.
switch data.experiment
    case "shuriken"
        renderers = {@plotShurikenPath,@plotShurikenFeed};
    case "bpillar-jerk"
        renderers = {@plotFagorPath,@plotFagorTime};
    case "bpillar-tracking"
        renderers = {@plotTrackingTime,@plotTrackingPaths,@plotContourPath,@plotContourArclength};
end
figures = gobjects(numel(renderers),1);
for i = 1:numel(renderers)
    figures(i) = renderers{i}(data,folder);
end
end
