function A = stateMatrix(Z,index,representation)
%STATEMATRIX Convert state-by-path-by-time storage to paths-by-time.
%
% Rows 2 and 3 of Z store log populations.  representation="stored"
% returns those logs; representation="raw" exponentiates them.
if nargin<3 
    representation="raw"; 
end
A=reshape(permute(Z(index,:,:),[2 3 1]),size(Z,2),size(Z,3));
if representation=="raw" && (index==2 || index==3)
    A=exp(A); % exp(-Inf)=0 is intended.
elseif representation~="raw" && representation~="stored"
    error('il2five:BadRepresentation','Use representation raw or stored.');
end
end
