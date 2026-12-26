function q = empiricalQuantile(x,probabilities)
%EMPIRICALQUANTILE Toolbox-free linearly interpolated sample quantiles.
x=sort(x(isfinite(x(:)))); q=nan(size(probabilities));
if isempty(x), return; end
n=numel(x);
for j=1:numel(probabilities)
    position=1+(n-1)*probabilities(j); lo=floor(position); hi=ceil(position);
    w=position-lo; q(j)=(1-w)*x(lo)+w*x(hi);
end
end
