function [dataFile, figures] = paperExperiment(experiment, action, resultsDirectory)
%PAPEREXPERIMENT Generate numerical results, save them, and draw the paper figures.
%   paperExperiment("shuriken")
%   paperExperiment("bpillar-jerk")
%   paperExperiment("bpillar-tracking","generate")
%   paperExperiment("bpillar-tracking","plot")
%   The optional third argument selects an alternative results directory.
arguments
    experiment (1,1) string {mustBeMember(experiment,["shuriken","bpillar-jerk","bpillar-tracking"])}
    action (1,1) string {mustBeMember(action,["all","generate","plot"])} = "all"
    resultsDirectory (1,1) string = fullfile(fileparts(mfilename('fullpath')),"PaperResults")
end
root = fileparts(mfilename('fullpath'));
folder = fullfile(resultsDirectory,experiment);
dataFile = fullfile(folder,"results.mat");
figures = gobjects(0);
if action ~= "plot"
    if ~isfolder(folder), mkdir(folder); end
    % Only the numerical generation step needs the research code and MEX.
    previousPath = path;
    restorePath = onCleanup(@() path(previousPath));
    folders = ["Classes","ContourErrorEvaluation","InterpolatedDataProcessing", ...
        "LPOptimization","NLOptimization","SegmentedProfiling","TimeDomain", ...
        "Toolboxes","VelocityProfile","DataOutput"];
    for subdir = folders
        addpath(genpath(fullfile(root,subdir)));
    end
    result = feedoptpaper.generate(root,experiment);
    tmp = [tempname(char(folder)) '.mat'];
    cleanTmp = onCleanup(@() removeTemporaryFile(tmp));
    save(tmp,'result','-v7');
    [ok,message] = movefile(tmp,dataFile,'f');
    if ~ok, error('paperExperiment:SaveFailed','%s',message); end
    fprintf('Saved %s\n',dataFile);
    clear restorePath
end
if action ~= "generate"
    if ~isfile(dataFile)
        error('paperExperiment:MissingResults','Run paperExperiment("%s","generate") first.',experiment);
    end
    saved = load(dataFile,'result');
    assert(saved.result.schemaVersion == 1 && saved.result.experiment == experiment, ...
        'Unexpected result format or experiment in %s.',dataFile);
    figures = feedoptpaper.plotResults(saved.result,folder);
end
end

function removeTemporaryFile(filename)
if isfile(filename), delete(filename); end
end
