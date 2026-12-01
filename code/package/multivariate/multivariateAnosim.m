function result = multivariateAnosim(D,groups,varargin)
%MULTIVARIATEANOSIM Clarke's R using average ranks for tied distances.
%   RESULT = MULTIVARIATEANOSIM(D,GROUPS,'Permutations',N,'RandomSeed',SEED)
%   uses free shuffles of the observed labels, preserving every group size.
%   This test assumes exchangeable samples. Set N to zero for descriptive R.

D = multivariateValidateDistanceMatrix(D);
n = size(D,1);
if numel(groups) ~= n
    error('Acycle:Multivariate:GroupMismatch','Supply one label for each of the %d samples.',n);
end
if ~isnumeric(groups) || ~isreal(groups) || ~isvector(groups) || ...
        any(~isfinite(groups(:)) | groups(:) < 1 | groups(:) ~= fix(groups(:)))
    error('Acycle:Multivariate:InvalidGroups','Group labels must be finite positive integers.');
end
groups = double(groups(:));
[groupNames,~,groupIndex] = unique(groups);
nGroups = numel(groupNames);
if nGroups < 2
    error('Acycle:Multivariate:NeedTwoGroups','ANOSIM needs at least two nonempty groups.');
end
if nGroups == n
    error('Acycle:Multivariate:NeedReplication','ANOSIM needs at least one group with two or more samples.');
end

parser = inputParser;
parser.addParameter('Permutations',999);
parser.addParameter('RandomSeed',[]);
parser.addParameter('ProgressFcn',[],@(f)isempty(f) || isa(f,'function_handle'));
parser.parse(varargin{:});

upper = triu(true(n),1);
[pairI,pairJ] = find(upper);
ranks = multivariateTiedRank(D(upper));
observedWithin = groupIndex(pairI) == groupIndex(pairJ);
meanWithin = mean(ranks(observedWithin));
meanBetween = mean(ranks(~observedWithin));
observed = (meanBetween-meanWithin)/(numel(ranks)/2);

shuffle = @(stream)permutedR(ranks,pairI,pairJ,groupIndex(randperm(stream,n)));
[pValue,nullValues,seed,valid] = multivariatePermutationPvalue(observed,shuffle, ...
    parser.Results.Permutations,parser.Results.RandomSeed,parser.Results.ProgressFcn);

result = struct('statistic',observed,'pValue',pValue,'permutations',numel(nullValues), ...
    'validPermutations',valid,'randomSeed',seed,'meanRankWithin',meanWithin, ...
    'meanRankBetween',meanBetween,'nullDistribution',nullValues, ...
    'groupCounts',[groupNames,accumarray(groupIndex,1)],'nSamples',n, ...
    'nGroups',nGroups,'distanceMatrix',D);
end


function r = permutedR(ranks,pairI,pairJ,permutedGroups)
within = permutedGroups(pairI) == permutedGroups(pairJ);
r = (mean(ranks(~within))-mean(ranks(within)))/(numel(ranks)/2);
end
