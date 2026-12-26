function [time,Z] = simulateFullLog(p,noise,x0,sim)
%SIMULATEFULLLOG Positivity-preserving four-dimensional SDE simulation.
%
% Z has rows [I; log(C1); log(C2); T]. Immune coordinates are evolved in
% log form, which preserves the exact extinction slopes after C1 or C2 is
% smaller than floating-point range.  A raw zero immune initial condition
% is represented by -Inf and remains on its invariant boundary face.

sim = localDefaults(sim);
validateattributes(x0,{'numeric'},{'2d','real','nonnegative'});
assert(size(x0,1)==4,'x0 must have rows [I;C1;C2;T].');
assert(size(x0,2)==1 || size(x0,2)==sim.nPaths, ...
    'x0 must have one column or sim.nPaths columns.');
assert(all(isfinite(x0([1 4],:)),'all') && all(x0(1,:)>0) ...
    && all(x0(4,:)>0 & x0(4,:)<=1), ...
    'Initial I and T must be finite with I>0 and 0<T<=1.');

if size(x0,2)==1
    x0 = repmat(x0,1,sim.nPaths);
end
I = x0(1,:);
logC1 = localLog(x0(2,:));
logC2 = localLog(x0(3,:));
T = x0(4,:);

nSteps = max(1,round(sim.tFinal/sim.dt));
dt = sim.tFinal/nSteps;
saveSteps = unique([0:sim.saveEvery:nSteps,nSteps]);
time = saveSteps*dt;
% Pre-allocate a vector Z of size 4 x nPaths x Times for solutions
Z = zeros(4,sim.nPaths,numel(saveSteps));
Z(:,:,1) = [I;logC1;logC2;T];
savePointer = 2;

for step=1:nSteps
    [I,T] = localDeterministicHalf(I,T,logC1,logC2,p,0.5*dt);
    h = I./(p.g+I);
    dW1 = sqrt(dt)*randn(1,sim.nPaths);
    dW2 = sqrt(dt)*randn(1,sim.nPaths);
    logC1 = logC1 + (p.k1*T-p.mu1 ...
        -0.5*noise.tau1^2*T.^2)*dt + noise.tau1*T.*dW1;
    logC2 = logC2 + (p.k2*T+p.sigma*h-p.mu2 ...
        -0.5*noise.tau2^2*h.^2)*dt + noise.tau2*h.*dW2;
    [I,T] = localDeterministicHalf(I,T,logC1,logC2,p,0.5*dt);

    if savePointer<=numel(saveSteps) && step==saveSteps(savePointer)
        Z(:,:,savePointer) = [I;logC1;logC2;T];
        savePointer = savePointer+1;
    end
    if any(~isfinite(I)) || any(~isfinite(T)) || any(isnan(logC1)) ...
            || any(isnan(logC2)) || any(logC1==Inf) || any(logC2==Inf)
        error('il2five:NonfiniteFullPath', ...
            'A nonfinite state occurred at t=%g; reduce dt or inspect parameters.',step*dt);
    end
end
end

function sim = localDefaults(sim)
defaults = struct('tFinal',1000,...
                  'dt',0.02,...
                  'nPaths',1,...
                  'saveEvery',10);
names = fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(sim,names{j}) 
        sim.(names{j})=defaults.(names{j}); 
    end
end
validateattributes(sim.tFinal,{'numeric'},{'scalar','positive','finite'});
validateattributes(sim.dt,{'numeric'},{'scalar','positive','finite'});
validateattributes(sim.nPaths,{'numeric'},{'scalar','integer','positive'});
validateattributes(sim.saveEvery,{'numeric'},{'scalar','integer','positive'});
end

function y = localLog(x)
y = -inf(size(x));
positive = x>0;
y(positive) = log(x(positive));
end

function [I,T] = localDeterministicHalf(I,T,logC1,logC2,p,hstep)
C1 = localPopulation(logC1);
C2 = localPopulation(logC2);
decay = exp(-p.mu0*hstep);
I = decay.*I + (p.beta*C1+p.s)/p.mu0*(1-decay);
T = localTumorStep(T,C2,p.a,hstep);
end

function x = localPopulation(logx)
if any(logx>650)
    error('il2five:PopulationOverflow',...
          'An immune log-coordinate exceeded 650.');
end
x = zeros(size(logx));
finite = isfinite(logx);
x(finite) = exp(logx(finite));
end

function Tnew = localTumorStep(T,C2,a,hstep)
r = 1-a*C2;
Tnew = zeros(size(T));
near = abs(r)<=1e-10;
Tnew(near) = T(near)./(1+hstep*T(near));
positive = r>1e-10;
e = exp(-r(positive)*hstep);
Tnew(positive) = r(positive).*T(positive) ./ ...
    (T(positive)+(r(positive)-T(positive)).*e);
negative = r<-1e-10;
q = -r(negative);
e = exp(-min(q*hstep,745));
Tnew(negative) = T(negative).*e ./ ...
    (1+(T(negative)./q).*(1-e));
Tnew = min(max(Tnew,realmin),1);
end
