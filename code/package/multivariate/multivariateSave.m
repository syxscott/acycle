function [resultDirectory,workbookSaved] = ...
        multivariateSave(run,source,baseName,axisValues,seriesNames,unit,figureHandle,directory)
%MULTIVARIATESAVE Save a complete bundle in the source or selected directory.
%   Stage the required files together. The Excel workbook is optional
%   because the CSV parameter table is always included.

if nargin < 8
    directory = source.directory;
end
if ~isfolder(directory)
    error('Acycle:Multivariate:OutputDirectory','The selected output folder is no longer available.');
end
method = upper(run.method);
temporaryDirectory = tempname(directory);
[ok,message] = mkdir(temporaryDirectory);
if ~ok
    error('Acycle:Multivariate:CreateOutput','Could not create the results folder. %s',message);
end
cleanup = onCleanup(@()removeTemporaryDirectory(temporaryDirectory)); %#ok<NASGU>
[~,uniqueSuffix] = fileparts(temporaryDirectory);
timestamp = char(datetime('now','Format','yyyyMMdd-HHmmss'));
stem = ['MV-' method];
shortSuffix = uniqueSuffix(max(1,numel(uniqueSuffix)-11):end);
resultDirectory = fullfile(directory,sprintf('%s-%s-%s',stem,timestamp,shortSuffix));

n = numel(axisValues);
groups = run.groups;
if isempty(groups)
    groups = ones(n,1);
end
writematrix([axisValues,groups],fullfile(temporaryDirectory,[stem '-groups.txt']),'Delimiter','tab');
writeDistance = n <= 2000;
if writeDistance
    writematrix(run.distanceMatrix,fullfile(temporaryDirectory,[stem '-distance.txt']),'Delimiter','tab');
end
ordination = run.ordinateResult;
writematrix([axisValues,ordination.coordinates], ...
    fullfile(temporaryDirectory,[stem '-PCoA-coordinates.txt']),'Delimiter','tab');
writematrix([ordination.eigenvalues,ordination.proportionExplained,ordination.cumulativeProportion], ...
    fullfile(temporaryDirectory,[stem '-PCoA-eigenvalues.txt']),'Delimiter','tab');

randomSeed = '';
validPermutations = 0;
if run.inputs.permutations > 0
    randomSeed = run.result.randomSeed;
    validPermutations = run.result.validPermutations;
    nullValues = run.result.nullDistribution;
    writematrix([(1:numel(nullValues))',nullValues], ...
        fullfile(temporaryDirectory,[stem '-null.txt']),'Delimiter','tab');
end
file = fopen(fullfile(temporaryDirectory,[stem '-results.txt']),'wt','n','UTF-8');
if file < 0
    error('Acycle:Multivariate:ReportWrite','Could not open the text report for writing.');
end
closeFile = onCleanup(@()fclose(file));
count = fprintf(file,'%s\n',run.report);
[writeMessage,writeError] = ferror(file);
if count < 0 || writeError ~= 0
    error('Acycle:Multivariate:ReportWrite','Could not write the text report. %s',writeMessage);
end
clear closeFile

groupSummary = strjoin(compose("%s=%d",string(run.groupNames(:)),run.groupCounts(:)),', ');
parameters = {
    'Parameter','Value';
    'Method',method;
    'Source folder',source.directory;
    'Source files',strjoin(source.files,', ');
    'Source name',baseName;
    'Variables',strjoin(seriesNames,', ');
    'Coordinate unit',unit;
    'Input rows',source.inputRows;
    'Excluded rows',source.excludedRows;
    'Samples analyzed',n;
    'Distance',run.inputs.metric;
    'Z-score',double(run.inputs.standardize);
    'Group boundaries',run.inputs.boundaries;
    'Group sizes',char(groupSummary);
    'Ordination correction',ordination.correction;
    'Lingoes squared-distance shift',ordination.lingoesShift;
    'Uncorrected negative eigenvalue sum',ordination.uncorrectedNegativeEigenvalueSum;
    'Permutation design',run.inputs.permutationDesign;
    'Requested permutations',run.inputs.permutations;
    'Valid permutations',validPermutations;
    'Random seed',randomSeed;
    'Distance matrix exported',double(writeDistance)};
writecell(parameters,fullfile(temporaryDirectory,[stem '-parameters.csv']));
workbook = fullfile(temporaryDirectory,[stem '-parameters.xls']);
workbookSaved = true;
try
    writecell(parameters,workbook,'Sheet','Multivariate');
catch
    workbookSaved = false;
    if isfile(workbook)
        delete(workbook);
    end
end

savefig(figureHandle,fullfile(temporaryDirectory,[stem '.fig']));
exportgraphics(figureHandle,fullfile(temporaryDirectory,[stem '.pdf']),'ContentType','vector');
if isfolder(resultDirectory) || isfile(resultDirectory)
    error('Acycle:Multivariate:OutputExists','The results path already exists.');
end
[moved,message] = movefile(temporaryDirectory,resultDirectory);
if ~moved
    error('Acycle:Multivariate:FinalizeOutput','Could not finalize the results folder. %s',message);
end
end


function removeTemporaryDirectory(directory)
if isfolder(directory)
    rmdir(directory,'s');
end
end
