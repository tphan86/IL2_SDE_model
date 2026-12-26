function z = thresholds(p,noise,ET2Finite,ET2Infinity)
%THRESHOLDS Exact finite/saturated boundary quantities and theorem margins.
%
% ET2Finite and ET2Infinity are optional estimates of E[T^2] under nu* and
% nu^infinity.  When supplied, the corresponding Lambda exponents and the
% P_A/P_B logical tests are also returned.

if nargin<3
    ET2Finite = NaN; 
end

if nargin<4 
    ET2Infinity = NaN; 
end

localValidate(p,noise);

z.I0 = p.s/p.mu0;
z.h0 = z.I0/(p.g+z.I0);
z.mu20 = p.sigma*z.h0;
z.d1 = 0.5*noise.tau1^2;
z.dInfinity = 0.5*noise.tau2^2;
z.d2 = z.dInfinity*z.h0^2;

z.zeta0 = z.mu20-p.mu2-z.d2;
z.zeta1 = p.k1-p.mu1-z.d1;
z.zeta2 = p.k2+z.zeta0;
z.q2 = (p.mu2-z.mu20+z.d2)/p.k2;
z.zeta2Infinity = p.k2+p.sigma-p.mu2-z.dInfinity;
z.qInfinity = (p.mu2-p.sigma+z.dInfinity)/p.k2;

z.barZeta1 = p.k1-p.mu1;
z.barZeta2 = p.k2+z.mu20-p.mu2;
z.barQ2 = (p.mu2-z.mu20)/p.k2;
z.barQInfinity = (p.mu2-p.sigma)/p.k2;

z.finiteLawExists = z.zeta2>0 && z.mu20-p.mu2<0 && ...
    z.q2>0 && z.q2<1;
z.saturatedLawExists = z.zeta2Infinity>0 && p.sigma-p.mu2<0 && ...
    z.qInfinity>0 && z.qInfinity<1;
z.meanC2Finite = z.zeta2/(p.a*p.k2);
z.meanTFinite = z.q2;
z.meanC2Infinity = z.zeta2Infinity/(p.a*p.k2);
z.meanTInfinity = z.qInfinity;

z.ET2Finite = ET2Finite;
z.ET2Infinity = ET2Infinity;
z.lambda12 = p.k1*z.q2-p.mu1-z.d1*ET2Finite;
z.lambdaInfinity = p.k1*z.qInfinity-p.mu1-z.d1*ET2Infinity;
z.DInfinity = max(-z.lambdaInfinity,0);

if z.q2>1 && z.qInfinity<1 && z.q2~=z.qInfinity
    z.LA = (z.q2-1)/(z.q2-z.qInfinity);
else
    z.LA = NaN;
end

z.margins = struct;
z.margins.C1Extinction = p.mu1-p.k1;
z.margins.C1Moment = p.mu1-p.k1-z.d1;
z.margins.C2Extinction = p.mu2-p.sigma;
z.margins.C2Moment = p.mu2-p.sigma-z.dInfinity;
z.margins.minusZeta2 = -z.zeta2;
z.margins.zeta2 = z.zeta2;
z.margins.minusLambda12 = -z.lambda12;
z.margins.zeta1 = z.zeta1;
z.margins.lambda12 = z.lambda12;
z.margins.returnInfinity = -z.lambdaInfinity;
z.margins.PACompatibility = p.mu0-z.LA*z.DInfinity;

z.isPA = z.margins.C2Moment>0 && z.q2>1 && ...
    z.qInfinity>0 && z.qInfinity<1 && z.zeta1>0 && ...
    z.lambdaInfinity<0 && z.LA*z.DInfinity<p.mu0;
z.isPB = z.margins.C2Moment>0 && z.q2>0 && z.q2<1 && ...
    z.qInfinity>0 && z.qInfinity<1 && ...
    z.lambda12>0 && z.lambdaInfinity<0;
end

function localValidate(p,noise)
requiredP = {'beta','mu0','s','k1','mu1','k2','sigma','g','mu2','a'};
requiredN = {'tau1','tau2'};
for j=1:numel(requiredP)
    assert(isfield(p,requiredP{j}),'Missing p.%s.',requiredP{j});
    validateattributes(p.(requiredP{j}),{'numeric'}, ...
        {'scalar','real','finite','positive'});
end
for j=1:numel(requiredN)
    assert(isfield(noise,requiredN{j}),'Missing noise.%s.',requiredN{j});
    validateattributes(noise.(requiredN{j}),{'numeric'}, ...
        {'scalar','real','finite','nonnegative'});
end
end
