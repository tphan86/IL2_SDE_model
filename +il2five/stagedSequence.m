function sequence = stagedSequence(caseDef,order,sim)
%STAGEDSEQUENCE Controlled construction of the P_A or P_B invasion route.
%
% order is "C1-first" or "C2-first".  The second immune coordinate is
% exactly zero in stage 1 and is seeded at the deterministic switch time.

if order~="C1-first" && order~="C2-first"
    error('il2five:BadOrder','order must be C1-first or C2-first.');
end
sim=localDefaults(sim,order);
p=caseDef.p; 
noise=caseDef.noise;
if order=="C1-first" 
    first=2; 
    second=3; 
else 
    first=3; 
    second=2; 
end
x0=[p.s/p.mu0;0;0;sim.initialTumor]; 
x0(first)=sim.firstSeed;
s1=struct('tFinal',sim.stage1Duration,...
          'dt',sim.dt,...
          'nPaths',sim.nPaths,...
          'saveEvery',sim.saveEvery);
s2=struct('tFinal',sim.stage2Duration,...
          'dt',sim.dt,...
          'nPaths',sim.nPaths,...
          'saveEvery',sim.saveEvery);
[time1,Z1]=il2five.simulateFullLog(p,noise,x0,s1);
last=Z1(:,:,end);
xSwitch=[last(1,:);exp(last(2,:));exp(last(3,:));last(4,:)];
xSwitch(second,:)=sim.secondSeed;
[time2,Z2]=il2five.simulateFullLog(p,noise,xSwitch,s2);
time=[time1 sim.stage1Duration+time2(2:end)];
Z=cat(3,Z1,Z2(:,:,2:end));
I=il2five.stateMatrix(Z,1); 
T=il2five.stateMatrix(Z,4); 
h=I./(p.g+I);
sequence=struct('caseDefinition',caseDef,...
                'order',order,...
                'time',time,...
                'Z',Z,...
                'switchTime',sim.stage1Duration,...
                'settings',sim, ...
                'logDriftC1',p.k1*T-p.mu1-0.5*noise.tau1^2*T.^2, ...
                'logDriftC2',p.k2*T+p.sigma*h-p.mu2-0.5*noise.tau2^2*h.^2);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function sim=localDefaults(sim,order)
if order=="C1-first" 
    d1=70; 
else 
    d1=180; 
end
defaults=struct('stage1Duration',d1,...
                'stage2Duration',800,...
                'dt',0.02, ...
                'nPaths',96,...
                'saveEvery',10,...
                'firstSeed',1e-3, ...
                'secondSeed',1e-4,...
                'initialTumor',0.99);
names=fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(sim,names{j}) 
        sim.(names{j})=defaults.(names{j}); 
    end
end
end
