function distance = occupationHistogramDistance(timeA,C2A,TA,timeB,C2B,TB,horizons,c2Edges,tEdges)
%OCCUPATIONHISTOGRAMDISTANCE Binned distance between occupation measures.
%
% This is a finite-resolution numerical proxy, not total variation between
% the underlying continuous probability laws.

distance=zeros(size(horizons));
for j=1:numel(horizons)
    keepA=timeA<=horizons(j); keepB=timeB<=horizons(j);
    xA=C2A(:,keepA); yA=TA(:,keepA);
    xB=C2B(:,keepB); yB=TB(:,keepB);
    HA=histcounts2(xA(:),yA(:),c2Edges,tEdges, ...
        'Normalization','probability');
    HB=histcounts2(xB(:),yB(:),c2Edges,tEdges, ...
        'Normalization','probability');
    distance(j)=0.5*sum(abs(HA-HB),'all');
end
end
