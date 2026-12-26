function Q = pathQuantiles(A,probabilities)
%PATHQUANTILES Toolbox-free quantiles down the path dimension.
A=sort(A,1); 
n=size(A,1); 
Q=zeros(numel(probabilities),size(A,2));
for j=1:numel(probabilities)
    position=1+(n-1)*probabilities(j); 
    lo=floor(position); 
    hi=ceil(position);
    w=position-lo; 
    Q(j,:)=(1-w)*A(lo,:)+w*A(hi,:);
end
end
