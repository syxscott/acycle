function [pValue,nullValues,seedUsed,nValid] = ...
        multivariatePermutationPvalue(observed,statisticFcn,nPermutations,randomSeed,progressFcn)
%MULTIVARIATEPERMUTATIONPVALUE One-sided Monte Carlo p-value.
%   STATISTICFCN receives a private RandStream. A zero-argument callback
%   may also use MATLAB's global stream, which is restored after that call.
%   NPERM = 0 returns descriptive results without generating permutations.

if nargin < 3 || isempty(nPermutations)
    nPermutations = 999;
end
if nargin < 4
    randomSeed = [];
end
if nargin < 5
    progressFcn = [];
end
validateattributes(nPermutations,{'numeric'}, ...
    {'real','scalar','finite','integer','nonnegative'},mfilename,'Permutations');
validateattributes(observed,{'numeric'},{'real','scalar','nonnan'},mfilename,'observed');
if ~isempty(randomSeed)
    validateattributes(randomSeed,{'numeric'}, ...
        {'real','scalar','finite','integer','nonnegative','<=',2^32-1},mfilename,'RandomSeed');
end

pValue = NaN;
seedUsed = [];
nValid = 0;
nullValues = zeros(0,1);
if nPermutations == 0
    return
end

if isempty(randomSeed)
    persistent seedStream
    if isempty(seedStream)
        seedStream = RandStream('mt19937ar','Seed','shuffle');
    end
    seedUsed = randi(seedStream,[0 2^32-1]);
else
    seedUsed = double(randomSeed);
end
stream = RandStream('mt19937ar','Seed',seedUsed);
try
    expectsStream = nargin(statisticFcn) > 0;
catch
    expectsStream = false;
end

nullValues = nan(nPermutations,1);
updateEvery = max(1,ceil(nPermutations/100));
for k = 1:nPermutations
    if ~isempty(progressFcn) && mod(k-1,updateEvery) == 0
        progressFcn((k-1)/nPermutations);
    end
    if expectsStream
        nullValues(k) = statisticFcn(stream);
    else
        nullValues(k) = sampleLegacyStatistic(statisticFcn,stream);
    end
end
if ~isempty(progressFcn)
    progressFcn(1);
end

% NaN is undefined. A valid infinite F represents positive between-group
% separation with zero within-group dispersion and belongs in the tail.
valid = ~isnan(nullValues);
nValid = nnz(valid);
if nValid == 0
    error('Acycle:Multivariate:NullUndefined','Every permutation produced an undefined statistic.');
end
threshold = observed;
if isfinite(threshold)
    threshold = threshold - sqrt(eps);
end
pValue = (1 + nnz(nullValues(valid) >= threshold))/(nValid+1);
end


function value = sampleLegacyStatistic(statisticFcn,stream)
previous = RandStream.getGlobalStream;
cleanup = onCleanup(@()RandStream.setGlobalStream(previous)); %#ok<NASGU>
RandStream.setGlobalStream(stream);
value = statisticFcn();
end
