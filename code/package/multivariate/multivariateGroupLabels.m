function [groupIndex,groupNames,groupCounts] = multivariateGroupLabels(axisValues,boundaries)
%MULTIVARIATEGROUPLABELS Assign depth/time intervals by ascending boundaries.
%   Samples exactly on a boundary enter the interval above it. Group
%   numbers and zero counts remain visible when an interval is empty.

if ~isnumeric(axisValues) || ~isreal(axisValues) || isempty(axisValues) || ~isvector(axisValues)
    error('Acycle:Multivariate:EmptyAxis','Supply a nonempty real depth/time vector.');
end
axisValues = double(axisValues(:));
if any(~isfinite(axisValues))
    error('Acycle:Multivariate:NonFiniteAxis','The depth/time axis contains NaN or Inf.');
end

if ischar(boundaries) || (isstring(boundaries) && isscalar(boundaries))
    tokens = regexp(strtrim(char(boundaries)),'[\s,;]+','split');
    tokens = tokens(~cellfun(@isempty,tokens));
    boundaries = str2double(tokens);
end
if ~isnumeric(boundaries) || ~isreal(boundaries) || ...
        (~isempty(boundaries) && ~isvector(boundaries)) || any(~isfinite(boundaries),'all')
    error('Acycle:Multivariate:InvalidBoundaries', ...
        'Enter finite numeric boundaries separated by spaces, for example 25 40.');
end
boundaries = double(boundaries(:));
if any(diff(boundaries) <= 0)
    error('Acycle:Multivariate:UnsortedBoundaries','Group boundaries must be strictly ascending.');
end

nGroups = numel(boundaries)+1;
groupIndex = discretize(axisValues,[-Inf;boundaries;Inf]);
groupNames = arrayfun(@(k)sprintf('G%d',k),1:nGroups,'UniformOutput',false);
groupCounts = accumarray(groupIndex,1,[nGroups,1]);
end
