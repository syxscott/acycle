function [D,metricUsed] = multivariateDistanceMatrix(X,metric,standardize,progressFcn)
%MULTIVARIATEDISTANCEMATRIX Symmetric distances between rows of X.
%   Euclidean and Manhattan support column z-scores. Bray-Curtis uses
%   nonnegative abundances. Jaccard uses binary presence (nonzero values).
%   An optional progress callback receives a fraction between zero and one.

if nargin < 2 || isempty(metric)
    metric = 'euclidean';
end
if nargin < 3
    standardize = false;
end
if nargin < 4
    progressFcn = [];
end
if ~isnumeric(X) || ~isreal(X) || ~ismatrix(X) || isempty(X) || size(X,1) < 2
    error('Acycle:Multivariate:TooFewSamples', ...
        'Use a real numeric data matrix with at least two rows and one variable.');
end
X = double(X);
if any(~isfinite(X),'all')
    error('Acycle:Multivariate:NonFiniteData','Samples must have finite values in every variable.');
end
validateattributes(standardize,{'numeric','logical'},{'scalar','real','binary'});
metricUsed = validatestring(lower(strrep(char(metric),'-','')), ...
    {'euclidean','manhattan','braycurtis','jaccard'});

switch metricUsed
    case 'braycurtis'
        if standardize
            error('Acycle:Multivariate:StandardizeBrayCurtis', ...
                'Bray–Curtis uses raw nonnegative values. Turn off z-score standardization.');
        end
        if any(X < 0,'all')
            error('Acycle:Multivariate:NegativeData','Bray–Curtis requires nonnegative values.');
        end
        if nnz(~any(X,2)) > 1
            error('Acycle:Multivariate:UndefinedDistance', ...
                'Bray–Curtis is undefined between two all-zero samples.');
        end
    case 'jaccard'
        if standardize
            error('Acycle:Multivariate:StandardizeJaccard', ...
                'Binary Jaccard uses raw presence or absence. Turn off z-score standardization.');
        end
        X = X ~= 0;
end

if standardize
    spreads = std(X,0,1);
    spreads(spreads == 0) = 1;
    X = (X-mean(X,1))./spreads;
end

n = size(X,1);
D = zeros(n,n);
updateEvery = max(1,ceil(n/100));
for i = 1:n-1
    if ~isempty(progressFcn) && mod(i-1,updateEvery) == 0
        progressFcn((i-1)/(n-1));
    end
    next = X(i+1:end,:);
    switch metricUsed
        case 'euclidean'
            d = vecnorm(next-X(i,:),2,2);
        case 'manhattan'
            d = sum(abs(next-X(i,:)),2);
        case 'braycurtis'
            reference = X(i,:);
            difference = abs(next-reference);
            total = sum(next+reference,2);
            d = sum(difference,2)./total;
            overflow = isinf(total);
            if any(overflow)
                % Binary scaling keeps very large sums finite without
                % rescaling the ordinary pairs used for rank statistics.
                large = next(overflow,:);
                [~,exponent] = log2(max(max(large,[],2),max(reference)));
                scale = pow2(-exponent);
                d(overflow) = sum(difference(overflow,:).*scale,2)./ ...
                    sum(large.*scale+reference.*scale,2);
            end
        case 'jaccard'
            shared = sum(next & X(i,:),2);
            either = sum(next | X(i,:),2);
            d = (either-shared)./max(either,1);
    end
    if any(~isfinite(d))
        error('Acycle:Multivariate:NonFiniteDistance', ...
            'The distance calculation exceeded the numeric range. Rescale the input values.');
    end
    D(i,i+1:end) = d;
    D(i+1:end,i) = d;
end
if ~isempty(progressFcn)
    progressFcn(1);
end
end
