function [m,w] = meanCI(x)
%MEANCI Mean and normal-approximation 95 percent CI half-width.
x=x(isfinite(x(:))); 
m=mean(x);
if numel(x)<=1
    w=0; 
else 
    w=1.96*std(x,0)/sqrt(numel(x)); 
end
end
