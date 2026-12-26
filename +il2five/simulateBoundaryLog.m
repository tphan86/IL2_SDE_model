function [time,Z] = simulateBoundaryLog(p,tau2,hValue,y0,sim)
%SIMULATEBOUNDARYLOG Simulate the reduced C2--tumor boundary SDE.
%
% Z has rows [log(C2);T].  Set hValue=h(I0) for nu* and hValue=1 for
% nu^infinity.

sim = localDefaults(sim);
assert(hValue>=0 && hValue<=1,'hValue must lie in [0,1].');
assert(size(y0,1)==2 && (size(y0,2)==1 || size(y0,2)==sim.nPaths), ...
    'y0 must be 2-by-1 or 2-by-nPaths.');
if size(y0,2)==1 
    y0=repmat(y0,1,sim.nPaths); 
end
logC2 = -inf(1,sim.nPaths);
positive = y0(1,:)>0;
logC2(positive)=log(y0(1,positive));
T = y0(2,:);
assert(all(T>0 & T<=1),'Initial T must lie in (0,1].');

nSteps=max(1,round(sim.tFinal/sim.dt));
dt=sim.tFinal/nSteps;
saveSteps=unique([0:sim.saveEvery:nSteps,nSteps]);
time=saveSteps*dt;
Z=zeros(2,sim.nPaths,numel(saveSteps));
Z(:,:,1)=[logC2;T];
pointer=2;
for step=1:nSteps
    C2=localPopulation(logC2);
    T=localTumorStep(T,C2,p.a,0.5*dt);
    logC2=logC2+(p.k2*T+p.sigma*hValue-p.mu2 ...
        -0.5*tau2^2*hValue^2)*dt+tau2*hValue*sqrt(dt)*randn(1,sim.nPaths);
    C2=localPopulation(logC2);
    T=localTumorStep(T,C2,p.a,0.5*dt);
    if pointer<=numel(saveSteps) && step==saveSteps(pointer)
        Z(:,:,pointer)=[logC2;T]; pointer=pointer+1;
    end
    if any(isnan(logC2)) || any(logC2==Inf) || any(~isfinite(T))
        error('il2five:NonfiniteBoundaryPath','Nonfinite boundary state at t=%g.',step*dt);
    end
end
end

function sim=localDefaults(sim)
defaults=struct('tFinal',1000,'dt',0.02,'nPaths',1,'saveEvery',10);
names=fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(sim,names{j}) 
        sim.(names{j})=defaults.(names{j}); 
    end
end
end

function x=localPopulation(logx)
if any(logx>650) 
    error('il2five:PopulationOverflow','Boundary C2 overflow.'); 
end
x=zeros(size(logx)); 
finite=isfinite(logx); 
x(finite)=exp(logx(finite));
end

function Tnew=localTumorStep(T,C2,a,hstep)
r=1-a*C2; 
Tnew=zeros(size(T));
near=abs(r)<=1e-10; 
Tnew(near)=T(near)./(1+hstep*T(near));
positive=r>1e-10; 
e=exp(-r(positive)*hstep);
Tnew(positive)=r(positive).*T(positive)./(T(positive)+(r(positive)-T(positive)).*e);
negative=r<-1e-10; q=-r(negative); 
e=exp(-min(q*hstep,745));
Tnew(negative)=T(negative).*e./(1+(T(negative)./q).*(1-e));
Tnew=min(max(Tnew,realmin),1);
end
