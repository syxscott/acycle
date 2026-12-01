function result = multivariatePermanova(D,groups,varargin)
%MULTIVARIATEPERMANOVA Anderson's one-factor pseudo-F from dissimilarities.
%   RESULT = MULTIVARIATEPERMANOVA(D,GROUPS,'Permutations',N,'RandomSeed',SEED)
%   permutes the observed labels, preserving the number of samples per
%   group. Free permutations assume exchangeable samples. Use N = 0 for
%   descriptive pseudo-F and R-squared without a permutation p-value.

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
    error('Acycle:Multivariate:NeedTwoGroups','PERMANOVA needs at least two nonempty groups.');
end
if nGroups == n
    error('Acycle:Multivariate:NoResidualDf', ...
        'PERMANOVA needs residual degrees of freedom. Use fewer groups or more samples.');
end

parser = inputParser;
parser.addParameter('Permutations',999);
parser.addParameter('RandomSeed',[]);
parser.addParameter('ProgressFcn',[],@(f)isempty(f) || isa(f,'function_handle'));
parser.parse(varargin{:});

scale = max(D,[],'all');
if scale == 0
    error('Acycle:Multivariate:ZeroTotalDispersion','PERMANOVA is undefined when all distances are zero.');
end
upper = triu(true(n),1);
[pairI,pairJ] = find(upper);
pairD2 = (D(upper)/scale).^2;
counts = accumarray(groupIndex,1);
normalizers = 1./counts;
dfBetween = nGroups-1;
dfWithin = n-nGroups;
total = sum(pairD2)/n;
[observed,between,within] = computeF(groupIndex,pairI,pairJ,pairD2, ...
    normalizers,total,dfBetween,dfWithin);
ss = ([total,between,within]*scale)*scale;
if any(~isfinite(ss)) || ss(1) == 0
    error('Acycle:Multivariate:SumsOfSquaresRange', ...
        'The sums of squares exceed the numeric range. Rescale the input values.');
end

shuffle = @(stream)computeF(groupIndex(randperm(stream,n)),pairI,pairJ,pairD2, ...
    normalizers,total,dfBetween,dfWithin);
[pValue,nullValues,seed,valid] = multivariatePermutationPvalue(observed,shuffle, ...
    parser.Results.Permutations,parser.Results.RandomSeed,parser.Results.ProgressFcn);

result = struct('fStatistic',observed,'pValue',pValue,'permutations',numel(nullValues), ...
    'validPermutations',valid,'randomSeed',seed,'ssTotal',ss(1), ...
    'ssBetween',ss(2),'ssWithin',ss(3),'dfBetween',dfBetween,'dfWithin',dfWithin, ...
    'msBetween',ss(2)/dfBetween,'msWithin',ss(3)/dfWithin, ...
    'rSquared',between/total,'nullDistribution',nullValues, ...
    'groupCounts',[groupNames,counts],'nSamples',n,'nGroups',nGroups,'distanceMatrix',D);
end


function [f,between,within] = computeF(groups,pairI,pairJ,pairD2,normalizers,total,dfBetween,dfWithin)
firstGroup = groups(pairI);
same = firstGroup == groups(pairJ);
within = sum(pairD2(same).*normalizers(firstGroup(same)));
between = total-within;
if within == 0
    f = Inf;
else
    f = (between/dfBetween)/(within/dfWithin);
end
end
