function Y = compactCoordinates(Z)
%COMPACTCOORDINATES Log I, log C1, log C2 and logit T, preserving array shape.
I=il2five.stateMatrix(Z,1);
T=il2five.stateMatrix(Z,4);
% Clamp only for evaluating a finite diagnostic when T rounds to an endpoint.
T=min(max(T,1e-12),1-1e-12);
Y=cat(3,log(I),il2five.stateMatrix(Z,2,"stored"), ...
    il2five.stateMatrix(Z,3,"stored"),log(T./(1-T)));
end
