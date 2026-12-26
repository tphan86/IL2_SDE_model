function out = compactTails(time,Z,center,radii,horizonFractions)
%COMPACTTAILS Occupation outside FIXED compact sets at several horizons.
Y=il2five.compactCoordinates(Z);
distance=max(abs(Y-reshape(center,1,1,4)),[],3);
tail=zeros(numel(horizonFractions),numel(radii));
widths=tail;
for j=1:numel(horizonFractions)
    h=horizonFractions(j);
    for k=1:numel(radii)
        paths=il2five.windowMean(time,double(distance>radii(k)),h/2,h);
        [tail(j,k),widths(j,k)]=il2five.meanCI(paths);
    end
end
out=struct('center',center,...
           'radii',radii,...
           'horizonFractions',horizonFractions, ...
           'horizons',time(end)*horizonFractions,...
           'tailOccupation',tail, ...
           'CIHalfWidth',widths);
end
