function sCritical = criticalTreatment(p,tau2)
%CRITICALTREATMENT Smallest admissible treatment satisfying zeta2=0.
d=0.5*tau2^2;
if d==0
    h=(p.mu2-p.k2)/p.sigma;
else
    rootsH=[p.sigma-sqrt(p.sigma^2-4*d*(p.mu2-p.k2)), ...
            p.sigma+sqrt(p.sigma^2-4*d*(p.mu2-p.k2))]/(2*d);
    rootsH=rootsH(rootsH>0 & rootsH<1); 
    h=min(rootsH);
end
assert(h>0 && h<1,'No admissible h in (0,1) gives zeta2=0.');
sCritical=h*p.g*p.mu0/(1-h);
end
