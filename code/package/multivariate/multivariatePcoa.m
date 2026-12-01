function result = multivariatePcoa(D,varargin)
%MULTIVARIATEPCOA Classical principal coordinate analysis of dissimilarities.
%   The default 'cmdscale' uses the positive eigenvalues for the embedding.
%   'lingoes' adds a constant to off-diagonal squared distances when needed.
%   At most 20 axes are returned. Axis percentages use the positive spectrum.

parser = inputParser;
parser.addParameter('Correction','cmdscale',@(c)any(strcmpi(c,{'cmdscale','none','lingoes'})));
parser.parse(varargin{:});
correction = lower(char(parser.Results.Correction));
if strcmp(correction,'none')
    correction = 'cmdscale';
end

D = multivariateValidateDistanceMatrix(D);
n = size(D,1);
scale = max(D,[],'all');
if scale == 0
    scale = 1;
end

Dsq = (D/scale).^2;
rowMean = mean(Dsq,2);
B = -0.5*(Dsq-rowMean-rowMean.'+mean(rowMean));
clear Dsq
B = (B+B.')/2;
[vectors,eigenvalues] = eig(B,'vector');
tolerance = n*eps(max(abs(eigenvalues)));
rawNegative = sum(eigenvalues(eigenvalues < -tolerance));
shift = 0;
if strcmp(correction,'lingoes') && rawNegative < 0
    % Adding 2*c to off-diagonal D^2 adds c*(I-ones(n)/n) to B.
    c = -min(eigenvalues);
    shift = 2*c;
    B = B-c/n;
    diagonal = 1:n+1:n*n;
    B(diagonal) = B(diagonal)+c;
    [vectors,eigenvalues] = eig(B,'vector');
    tolerance = n*eps(max(abs(eigenvalues)));
end
clear B

eigenvalues(abs(eigenvalues) <= tolerance) = 0;
[eigenvalues,order] = sort(eigenvalues,'descend');
positive = max(eigenvalues,0);
componentCount = min(n-1,20);
components = 1:componentCount;
coordinates = vectors(:,order(components)).*(sqrt(positive(components))*scale).';
varianceUnits = ([eigenvalues;rawNegative;shift]*scale)*scale;
if any(~isfinite(varianceUnits)) || any(~isfinite(coordinates),'all')
    error('Acycle:Multivariate:EigenvalueRange','The ordination exceeded the numeric range. Rescale the input values.');
end
percent = zeros(size(positive));
if any(positive > 0)
    percent = 100*positive/sum(positive);
end

result = struct('coordinates',coordinates,'eigenvalues',varianceUnits(components), ...
    'proportionExplained',percent(components),'cumulativeProportion',cumsum(percent(components)), ...
    'allEigenvalues',varianceUnits(1:n),'negativeEigenvalueSum',sum(varianceUnits(eigenvalues < 0)), ...
    'uncorrectedNegativeEigenvalueSum',varianceUnits(n+1),'lingoesShift',varianceUnits(n+2), ...
    'correction',correction,'distanceMatrix',D);
end
