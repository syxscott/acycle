function D = multivariateValidateDistanceMatrix(D,name)
%MULTIVARIATEVALIDATEDISTANCEMATRIX Validate real, finite dissimilarities.
if nargin < 2
    name = 'distance matrix';
end
if ~isnumeric(D) || ~isreal(D) || ~ismatrix(D) || size(D,1) ~= size(D,2)
    error('Acycle:Multivariate:MatrixNotSquare','The %s must be a real square matrix.',name);
end
if size(D,1) < 2
    error('Acycle:Multivariate:TooFewSamples','The %s needs at least two samples.',name);
end
D = double(D);
if any(~isfinite(D),'all')
    error('Acycle:Multivariate:NonFiniteMatrix','The %s contains NaN or Inf.',name);
end
tolerance = 1e-10*max(abs(D),[],'all');
if any(D < -tolerance,'all')
    error('Acycle:Multivariate:NegativeDistance','The %s contains negative distances.',name);
end
if any(abs(diag(D)) > tolerance)
    error('Acycle:Multivariate:NonzeroDiagonal','The %s must have a zero diagonal.',name);
end
if max(abs(D-D.'),[],'all') > tolerance
    error('Acycle:Multivariate:AsymmetricMatrix','The %s must be symmetric.',name);
end
D = max(D/2 + D.'/2,0);
D(1:size(D,1)+1:end) = 0;
end
