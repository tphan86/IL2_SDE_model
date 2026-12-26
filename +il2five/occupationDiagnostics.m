function out = occupationDiagnostics(time,Z,groups,reference)
%OCCUPATIONDIAGNOSTICS Bounded observables versus an INDEPENDENT reference.
% Four test functions provide a finite-dimensional convergence diagnostic.
I=il2five.stateMatrix(Z,1); 
C1=il2five.stateMatrix(Z,2);
C2=il2five.stateMatrix(Z,3); 
T=il2five.stateMatrix(Z,4);
phi=cat(3,I./(1+I),C1./(1+C1),C2./(1+C2),T);
curves=zeros(3,numel(time),4); 
distances=zeros(3,numel(time));
for g=1:3
    for k=1:4
        curves(g,:,k)=mean(il2five.runningMean(time,phi(groups.indices{g},:,k)),1);
    end
    difference=squeeze(curves(g,:,:))-reference;
    distances(g,:)=sqrt(sum(difference.^2,2)).';
end
pairwise=zeros(3,numel(time)); 
pairs=[1 2;1 3;2 3];
for k=1:3
    difference=squeeze(curves(pairs(k,1),:,:)-curves(pairs(k,2),:,:));
    pairwise(k,:)=sqrt(sum(difference.^2,2)).';
end
out=struct('boundedOccupationCurves',curves,...
           'reference',reference, ...
           'distanceToIndependentReference',distances,...
           'pairwiseDistances',pairwise);
end
