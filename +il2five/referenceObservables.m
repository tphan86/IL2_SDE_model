function reference = referenceObservables(time,Z)
%REFERENCEOBSERVABLES Late means of four bounded observables, path-level CIs.
I=il2five.stateMatrix(Z,1); 
C1=il2five.stateMatrix(Z,2);
C2=il2five.stateMatrix(Z,3); 
T=il2five.stateMatrix(Z,4);
phi=cat(3,I./(1+I),C1./(1+C1),C2./(1+C2),T);
means=zeros(1,4); 
widths=means; 
pathValues=zeros(size(I,1),4);
for k=1:4
    pathValues(:,k)=il2five.windowMean(time,phi(:,:,k),0.5,1);
    [means(k),widths(k)]=il2five.meanCI(pathValues(:,k));
end
reference=struct('means',means,...
                 'CIHalfWidth',widths,...
                 'pathMeans',pathValues, ...
                 'burnFraction',0.5);
end
