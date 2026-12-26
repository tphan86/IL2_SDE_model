function out = persistenceMasks(p,s,tau1,tau2,M2,Minf,CI2,CIinf)
%PERSISTENCEMASKS All hypotheses of Theorem 2.4 and moment-sign uncertainty.
% Inputs have compatible array sizes. CI inputs are pointwise Monte Carlo
% half-widths for E[T^2], not error bounds for finite-time/discretization bias.
% Codes: 0 outside common hypotheses; 1 inconclusive; 2 PA; 3 PB;
% 4 a possible PA/PB classification is unresolved by the moment intervals.
h0=s./(p.g*p.mu0+s); d1=tau1.^2/2; dinf=tau2.^2/2;
q2=(p.mu2-p.sigma*h0+dinf.*h0.^2)/p.k2;
qinf=(p.mu2-p.sigma+dinf)/p.k2;
zeta1=p.k1-p.mu1-d1; zeta2=p.k2*(1-q2);
lambda12=p.k1*q2-p.mu1-d1.*M2;
lambdaInf=p.k1*qinf-p.mu1-d1.*Minf;
width12=d1.*CI2; widthInf=d1.*CIinf;
common=tau1>0 & tau2>0 & p.mu2>p.sigma+dinf & qinf>0 & qinf<1;
candidateA=common & q2>1 & zeta1>0;
candidateB=common & q2>0 & q2<1 & p.sigma*h0<p.mu2;
LA=nan(size(q2)); keep=q2>1 & qinf<1;
ratio=(q2-1)./(q2-qinf); LA(keep)=ratio(keep);
pointA=candidateA & lambdaInf<0 & LA.*max(-lambdaInf,0)<p.mu0;
pointB=candidateB & lambda12>0 & lambdaInf<0;
supportedA=candidateA & lambdaInf+widthInf<0 & ...
    LA.*max(-(lambdaInf-widthInf),0)<p.mu0;
supportedB=candidateB & lambda12-width12>0 & lambdaInf+widthInf<0;
possibleA=candidateA & lambdaInf-widthInf<0 & ...
    LA.*max(-(lambdaInf+widthInf),0)<p.mu0;
possibleB=candidateB & lambda12+width12>0 & lambdaInf-widthInf<0;
uncertain=(possibleA | possibleB) & ~(supportedA | supportedB);
codes=ones(size(lambda12)); codes(~common)=0;
codes(uncertain)=4; codes(supportedA)=2; codes(supportedB)=3;
out=struct('s',s,'tau1',tau1,'tau2',tau2,'h0',h0,'q2',q2, ...
    'qInfinity',qinf,'zeta1',zeta1,'zeta2',zeta2, ...
    'lambda12',lambda12,'lambdaInfinity',lambdaInf, ...
    'lambda12CI',width12,'lambdaInfinityCI',widthInf,'LA',LA, ...
    'commonHypotheses',common,'pointEstimatePA',pointA,'pointEstimatePB',pointB, ...
    'PA',supportedA,'PB',supportedB,'uncertain',uncertain,'codes',codes, ...
    'ET2Finite',M2,'ET2Infinity',Minf,'CIET2Finite',CI2,'CIET2Infinity',CIinf);
end
