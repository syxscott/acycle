function [dataMatrix,axisValues,seriesNames,baseName,errorMessage,source] = ...
        multivariateLoadSelection(context,selectedNames)
%MULTIVARIATELOADSELECTION Load coordinate-aligned numeric tables from Acycle.
%   The first column of each file contains depth or time. The remaining
%   columns are variables. Multiple files must share a coordinate grid.
%   Rows with missing or nonfinite measurements are excluded jointly.

dataMatrix = [];
axisValues = [];
seriesNames = {};
baseName = '';
errorMessage = '';
source = struct();

if nargin < 2 || isempty(selectedNames) || ~iscellstr(selectedNames)
    errorMessage = 'Select one or more numeric data files first.';
    return
end

% Use the folder shown by the browser when available.
directory = ac_working_directory('get',pwd);
if isstruct(context) && isfield(context,'edit_acfigmain_dir') && ...
        isgraphics(context.edit_acfigmain_dir)
    browserDirectory = strtrim(get(context.edit_acfigmain_dir,'String'));
    if isfolder(browserDirectory)
        directory = browserDirectory;
    end
end

referenceAxis = [];
values = cell(1,numel(selectedNames));
names = cell(1,numel(selectedNames));
for k = 1:numel(selectedNames)
    name = selectedNames{k};
    [~,stem] = fileparts(name);
    try
        tableData = readNumericTable(fullfile(directory,name));
        [coordinates,order] = sort(tableData(:,1));
        if numel(selectedNames) > 1 && any(diff(coordinates) == 0)
            error('Acycle:Multivariate:DuplicateCoordinate', ...
                'Duplicate coordinates make alignment between files ambiguous.');
        end
        if k == 1
            referenceAxis = coordinates;
        elseif ~sameGrid(referenceAxis,coordinates)
            error('Acycle:Multivariate:GridMismatch', ...
                'Its depth/time grid differs from the first file ("%s"). Align or interpolate the files to the same grid first.', ...
                selectedNames{1});
        end
        values{k} = tableData(order,2:end);
    catch problem
        errorMessage = sprintf('"%s" — %s',name,problem.message);
        return
    end
    nColumns = size(values{k},2);
    if nColumns == 1
        names{k} = {stem};
    else
        names{k} = arrayfun(@(column)sprintf('%s [column %d]',stem,column), ...
            2:nColumns+1,'UniformOutput',false);
    end
end

samples = [values{:}];
complete = all(isfinite(samples),2);
if nnz(complete) < 2
    errorMessage = 'At least two samples with finite values in every selected variable are required.';
    return
end
dataMatrix = samples(complete,:);
axisValues = referenceAxis(complete);
seriesNames = matlab.lang.makeUniqueStrings([names{:}]);
[~,baseName] = fileparts(selectedNames{1});
source = struct('directory',directory,'files',{selectedNames}, ...
    'inputRows',numel(referenceAxis),'excludedRows',nnz(~complete));
end


function data = readNumericTable(filePath)
if ~isfile(filePath)
    error('Acycle:Multivariate:FileMissing','The selected data file no longer exists.');
end
lines = readlines(filePath,'EmptyLineRule','read','WhitespaceRule','preserve');
trimmed = strip(lines);
comments = startsWith(trimmed,'%') | ~cellfun(@isempty,regexp(cellstr(trimmed),'^#(?:\s|$)','once'));
records = find(~comments & strlength(trimmed)>0);
if isempty(records)
    error('Acycle:Multivariate:TooFewSamples','The selected file contains fewer than two data rows.');
end

% Infer separators separately from record validation. Header detection
% must never discard a malformed or missing-coordinate data record.
outsideQuotes = '(?=(?:[^"]*"[^"]*")*[^"]*$)';
tab = string(char(9));
dataLines = records;
pattern = '[ \t]+';
quotedField = '"(?:[^"]|"")*"';
sample = regexprep(lines(records(1:min(numel(records),32))),quotedField,'""');
sample = regexprep(sample,'[ \t]+%.*$','');
[votes,format] = max([nnz(contains(sample,";")),nnz(contains(sample,",")),nnz(contains(sample,tab))]);
if votes>0 && format<=2
    separators = [';',','];
    pattern = separators(format);
elseif votes>0
    bodyLines = (records(1):records(end))';
    bodyLines = bodyLines(~comments(bodyLines));
    body = regexprep(lines(bodyLines),quotedField,'""');
    body = regexprep(body,'[ \t]+%.*$','');
    emptyTabField = ~cellfun(@isempty,regexp(cellstr(body),'(^[ ]*\t|\t[ ]*\t|\t[ ]*$)','once'));
    if any(emptyTabField)
        % Preserve empty TSV fields. Pure tab padding before or after the
        % table is ignored, as in older Acycle example files.
        pattern = '\t';
        dataLines = bodyLines(strlength(trimmed(bodyLines))>0 | contains(lines(bodyLines),tab));
    end
end
missingTokens = ["","nan","+nan","-nan","na","n/a","#n/a","<missing>"];
data = [];
used = 0;
for k = 1:numel(dataLines)
    lineNumber = dataLines(k);
    record = regexprep(char(lines(lineNumber)),['[ \t]+%' outsideQuotes '.*$'],'');
    if strcmp(pattern,'[ \t]+')
        record = strtrim(record);
    end
    fieldPattern = pattern;
    if contains(record,'"')
        fieldPattern = [pattern outsideQuotes];
    end
    fields = strip(string(regexp(record,fieldPattern,'split')));
    fields = strip(regexprep(fields,'^"([^"]*)"$','$1'));
    numbers = str2double(regexprep(fields,'(?<=[0-9.])[dD](?=[+-]?[0-9])','e'));
    missing = ismember(lower(fields),missingTokens);
    invalid = (isnan(numbers) & ~missing) | imag(numbers)~=0 | contains(fields,',');
    if k==1 && numel(fields)>=2 && all(isnan(numbers)) && any(invalid)
        % Do not treat a record containing only malformed numbers as a header.
        numericStart = ~cellfun(@isempty,regexp(cellstr(fields),'^[+\-.\d]','once'));
        if ~any(numericStart & ~missing)
            continue
        end
    end
    if any(invalid)
        error('Acycle:Multivariate:InvalidField', ...
            'Line %d, column %d must contain a real number or a missing value.', ...
            lineNumber,find(invalid,1));
    end
    if ~isfinite(numbers(1))
        error('Acycle:Multivariate:NonFiniteAxis', ...
            'Line %d has a missing or infinite depth/time coordinate.',lineNumber);
    end
    if used==0
        if numel(fields)<2
            error('Acycle:Multivariate:InvalidFile', ...
                'Line %d must contain depth/time followed by at least one measurement.',lineNumber);
        end
        data = zeros(numel(dataLines)-k+1,numel(fields));
    elseif numel(fields)~=size(data,2)
        error('Acycle:Multivariate:ColumnCount', ...
            'Line %d has %d columns. Expected %d columns.',lineNumber,numel(fields),size(data,2));
    end
    used = used+1;
    data(used,:) = real(numbers);
end
if used<2
    error('Acycle:Multivariate:TooFewSamples','The selected file contains fewer than two data rows.');
end
end


function matches = sameGrid(reference,coordinates)
if numel(reference) ~= numel(coordinates)
    matches = false;
    return
end
spacing = diff(reference);
scale = max([1;abs(reference);abs(coordinates)]);
tolerance = min(min(spacing)/4,max(16*eps(scale),1e-6*median(spacing)));
matches = all(abs(reference-coordinates) <= tolerance);
end
