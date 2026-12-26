function means = windowMean(time,A,burnFraction,horizonFraction)
%WINDOWMEAN Pathwise trapezoidal occupation means on [bH,H].
% Fractions are relative to time(end); interpolate window endpoints exactly.
if nargin<4 
    horizonFraction=1; 
end
assert(size(A,2)==numel(time) && all(diff(time)>0),'Invalid time mesh.');
assert(burnFraction>=0 && horizonFraction<=1 && horizonFraction>burnFraction, ...
    'Require 0 <= burnFraction < horizonFraction <= 1.');
lo=burnFraction*time(end); 
hi=horizonFraction*time(end);
inside=time>lo & time<hi;
left=interp1(time,A.',lo,'linear').';
right=interp1(time,A.',hi,'linear').';
times=[lo time(inside) hi]; 
values=[left A(:,inside) right];
means=trapz(times,values,2)/(hi-lo);
end
