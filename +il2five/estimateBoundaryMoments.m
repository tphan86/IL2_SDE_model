function moments = estimateBoundaryMoments(p,tau2,hValues,sim)
%ESTIMATEBOUNDARYMOMENTS Memory-light invariant moment estimator.
%
% Each h value is one C2--T boundary system. Independent paths are the
% statistical units. Common standardized Brownian increments can be used
% across h values without coupling paths within any one system.

sim=localDefaults(sim);
hValues=hValues(:).'; 
nCases=numel(hValues); 
nPaths=sim.nPaths;
if isscalar(tau2) 
    tau2=repmat(tau2,1,nCases); 
else 
    tau2=tau2(:).'; 
end
assert(numel(tau2)==nCases,'tau2 must be scalar or match hValues.');
zeta=p.k2+p.sigma*hValues-p.mu2-0.5*tau2.^2.*hValues.^2;
q=1-zeta/p.k2;
assert(all(zeta>0 & q>0 & q<1), ...
    'Every requested positive boundary law must satisfy zeta>0 and 0<q<1.');

C2=repelem(zeta/(p.a*p.k2),nPaths);
logC2=log(C2);
T=repelem(q,nPaths);
h=repelem(hValues,nPaths);
tau=repelem(tau2,nPaths);
nSteps=max(1,round(sim.tFinal/sim.dt)); 
dt=sim.tFinal/nSteps;
burnStep=floor(sim.burnFraction*nSteps); 
nKept=nSteps-burnStep;
sumC2=zeros(size(C2)); 
sumT=zeros(size(T)); 
sumTSq=zeros(size(T));
sumPhi=zeros(size(T));

for step=1:nSteps
    oldC2=C2; oldT=T;
    T=localTumorStep(T,C2,p.a,0.5*dt);
    if sim.commonRandomNumbers
        G=repmat(randn(1,nPaths),1,nCases);
    else
        G=randn(1,nCases*nPaths);
    end
    logMultiplier=(p.k2*T+p.sigma*h-p.mu2-0.5*tau.^2.*h.^2)*dt ...
        +tau.*h*sqrt(dt).*G;
    logC2=logC2+logMultiplier;
    if any(logC2>650)
        error('il2five:PopulationOverflow','Boundary moment path overflow.'); 
    end
    C2=exp(logC2);
    T=localTumorStep(T,C2,p.a,0.5*dt);
    if step>burnStep
        sumC2=sumC2+(oldC2+C2)/2; 
        sumT=sumT+(oldT+T)/2;
        sumTSq=sumTSq+(oldT.^2+T.^2)/2;
        sumPhi=sumPhi+(oldC2./(1+oldC2)+oldT+C2./(1+C2)+T)/2;
    end
    if any(~isfinite(C2)) || any(~isfinite(T))
        error('il2five:NonfiniteMomentPath','Nonfinite moment-estimator path at t=%g.',step*dt);
    end
end

pathMeanC2=reshape(sumC2/nKept,nPaths,nCases);
pathMeanT=reshape(sumT/nKept,nPaths,nCases);
pathMeanTSq=reshape(sumTSq/nKept,nPaths,nCases);
pathMeanPhi=reshape(sumPhi/nKept,nPaths,nCases);
moments=struct('h',hValues,'tau2',tau2,'zeta2',zeta,'q',q, ...
    'exactMeanC2',zeta/(p.a*p.k2),'exactMeanT',q, ...
    'meanC2',mean(pathMeanC2,1),'meanT',mean(pathMeanT,1), ...
    'meanTSq',mean(pathMeanTSq,1),'pathMeanC2',pathMeanC2, ...
    'pathMeanT',pathMeanT,'pathMeanTSq',pathMeanTSq, ...
    'pathMeanPhi',pathMeanPhi,'settings',sim, ...
    'actualStep',dt,'actualBurnTime',burnStep*dt, ...
    'quadrature','trapezoidal on every integration step');
moments.CImeanC2=localCIColumns(pathMeanC2);
moments.CImeanT=localCIColumns(pathMeanT);
moments.CImeanTSq=localCIColumns(pathMeanTSq);
end

function widths=localCIColumns(A)
widths=zeros(1,size(A,2));
for j=1:size(A,2)
    [~,widths(j)]=il2five.meanCI(A(:,j)); 
end
end

function sim=localDefaults(sim)
defaults=struct('tFinal',2500,'dt',0.02,'nPaths',96, ...
    'burnFraction',0.5,'commonRandomNumbers',true);
names=fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(sim,names{j}) 
        sim.(names{j})=defaults.(names{j}); 
    end
end
end

function Tnew=localTumorStep(T,C2,a,hstep)
r=1-a*C2; 
Tnew=zeros(size(T)); 
near=abs(r)<=1e-10;
Tnew(near)=T(near)./(1+hstep*T(near));
positive=r>1e-10; 
e=exp(-r(positive)*hstep);
Tnew(positive)=r(positive).*T(positive)./(T(positive)+(r(positive)-T(positive)).*e);
negative=r<-1e-10; 
q=-r(negative); 
e=exp(-min(q*hstep,745));
Tnew(negative)=T(negative).*e./(1+(T(negative)./q).*(1-e));
Tnew=min(max(Tnew,realmin),1);
end
