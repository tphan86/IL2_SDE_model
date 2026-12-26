function results = figure_3_interpretation21_transition(varargin)
%FIGURE_3_INTERPRETATION21_TRANSITION Sweep through zeta2=0.
%
% The global C1/C2 moment assumptions remain valid throughout.  Thus the
% sweep changes the prediction from m1 attraction to m2 occupation without
% changing the theorem used on either side of the threshold.

thisDir=fileparts(mfilename('fullpath')); 
addpath(thisDir);
cfg=il2five.parseOptions(26003,varargin{:}); 
allCases=il2five.cases;
base=allCases.partial; 
p0=base.p; 
noise=base.noise;
if cfg.Quick
    sValues=logspace(log10(1),log10(15),9);
    sim=struct('tFinal',360,...
               'dt',0.04,...
               'nPaths',20,...
               'saveEvery',10);
    momentSim=struct('tFinal',420,...
                     'dt',0.04,...
                     'nPaths',32,...
                     'burnFraction',0.45, ...
                     'commonRandomNumbers',true);
else
    sValues=logspace(log10(0.8),log10(18),25);
    sim=struct('tFinal',2000,...
               'dt',0.02,...
               'nPaths',100,...
               'saveEvery',25);
    momentSim=struct('tFinal',2500,...
                     'dt',0.02,...
                     'nPaths',100,...
                     'burnFraction',0.5, ...
                     'commonRandomNumbers',true);
end

n=numel(sValues); 
zeta2=zeros(1,n); 
q2=zeros(1,n); 
h0=zeros(1,n);
predC2=zeros(1,n); 
predT=ones(1,n); 
meanC2=zeros(1,n); 
meanT=zeros(1,n);
CIc2=zeros(1,n); 
CIt=zeros(1,n); 
fittedC1=zeros(1,n); 
Ierror=zeros(1,n);
rateQuantiles=zeros(3,n); 
postRate=zeros(1,n); 
burnFractions=[0.4 0.5 0.6 0.75];
burnMeansC2=zeros(numel(burnFractions),n); 
burnMeansT=burnMeansC2;
pathMeansC2=zeros(sim.nPaths,n); 
pathMeansT=pathMeansC2;
for j=1:n
    p=p0; 
    p.s=sValues(j); 
    z=il2five.thresholds(p,noise);
    zeta2(j)=z.zeta2; 
    q2(j)=z.q2; 
    h0(j)=z.h0;
    if z.zeta2>0 
        predC2(j)=z.meanC2Finite; 
        predT(j)=z.q2; 
    end
    x0=[z.I0;0.08;0.06;0.75]; 
    rng(cfg.Seed,'twister');
    [time,Z]=il2five.simulateFullLog(p,noise,x0,sim);
    keep=time>=0.5*time(end); 
    C2=il2five.stateMatrix(Z,3); 
    T=il2five.stateMatrix(Z,4);
    I=il2five.stateMatrix(Z,1); 
    logC1=il2five.stateMatrix(Z,2,"stored");
    pathC2=il2five.windowMean(time,C2,0.5,1);
    pathT=il2five.windowMean(time,T,0.5,1);
    pathMeansC2(:,j)=pathC2; 
    pathMeansT(:,j)=pathT;
    for ib=1:numel(burnFractions)
        burnMeansC2(ib,j)=mean(il2five.windowMean(time,C2,burnFractions(ib),1));
        burnMeansT(ib,j)=mean(il2five.windowMean(time,T,burnFractions(ib),1));
    end
    [meanC2(j),CIc2(j)]=il2five.meanCI(pathC2);
    [meanT(j),CIt(j)]=il2five.meanCI(pathT);
    rates=(logC1(:,end)-logC1(:,1))/time(end);
    fittedC1(j)=median(rates);
    rateQuantiles(:,j)=il2five.pathQuantiles(rates,[0.1 0.5 0.9]);
    first=find(keep,1); 
    postRate(j)=median((logC1(:,end)-logC1(:,first)) ...
        /(time(end)-time(first)));
    Ierror(j)=mean(mean(abs(I(:,keep)-z.I0),2));
end

positive=zeta2>0; ET2=nan(1,n); lambda12=nan(1,n);
if any(positive)
    p=p0; 
    rng(cfg.Seed+1,'twister');
    bm=il2five.estimateBoundaryMoments(p,noise.tau2,h0(positive),momentSim);
    ET2(positive)=bm.meanTSq;
    d1=0.5*noise.tau1^2;
    lambda12(positive)=p.k1*q2(positive)-p.mu1-d1*ET2(positive);
end
predictedC1=zeta2*0+p0.k1-p0.mu1-0.5*noise.tau1^2;
predictedC1(positive)=lambda12(positive);
sCritical=il2five.criticalTreatment(p0,noise.tau2);
zBase=il2five.thresholds(p0,noise);
assert(p0.mu1>p0.k1+zBase.d1 && p0.mu2>p0.sigma+zBase.dInfinity, ...
    'The common global moment assumptions failed.');

convergence=[];
if cfg.RunConvergence
    anchors=[sValues(1),sCritical*1.02,sValues(end)];
    convergence=localAnchorRun(p0,noise,anchors,sim,cfg.Seed+2);
end
results=struct('description',"Interpretation 2.1 across the exact zeta2 threshold.", ...
    'baseParameters',p0,'noise',noise,'sValues',sValues,'criticalTreatment',sCritical, ...
    'zeta2',zeta2,'q2',q2,'h0',h0,'predictedMeanC2',predC2, ...
    'predictedMeanT',predT,'meanC2',meanC2,'meanC2CI',CIc2, ...
    'meanT',meanT,'meanTCI',CIt,'ET2',ET2,'lambda12',lambda12, ...
    'predictedC1Exponent',predictedC1,'fittedC1Exponent',fittedC1, ...
    'meanIError',Ierror,'simulationSettings',sim,'momentSettings',momentSim, ...
    'convergence',convergence,'seed',cfg.Seed, ...
    'pathMeansC2',pathMeansC2,'pathMeansT',pathMeansT, ...
    'burnFractions',burnFractions,'burnSensitivityC2',burnMeansC2, ...
    'burnSensitivityT',burnMeansT,'rateQuantiles',rateQuantiles, ...
    'postBurnC1Exponent',postRate,'burnFraction',0.5);

fprintf('\nFigure 3 -- Interpretation 2.1 transition\n');
fprintf('  critical treatment s*=%.8f; points left/right=%d/%d.\n', ...
    sCritical,nnz(~positive),nnz(positive));

fig=[];
if cfg.MakeFigures
    % Evaluate the explicit theoretical population means on a dense mesh.
    % Joining sparse sweep nodes would shift the apparent kink from s*.
    sTheory=unique([logspace(log10(sValues(1)),log10(sValues(end)),500),sCritical]);
    hTheory=sTheory./(p0.g*p0.mu0+sTheory);
    zTheory=p0.k2+p0.sigma*hTheory-p0.mu2-noise.tau2^2*hTheory.^2/2;
    theoryC2=max(zTheory,0)/(p0.a*p0.k2);
    theoryT=1-max(zTheory,0)/p0.k2;
    fig=figure('Color','w','Position',[80 80 1320 840]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    semilogx(sValues,zeta2,'o-','LineWidth',2,'MarkerFaceColor',[0.18 0.48 0.75]); 
    hold on;
    yline(0,'k:','LineWidth',1.5); 
    xline(sCritical,'r--','\zeta_2=0','LineWidth',1.5); 
    grid on;
    xlabel('IL-2 input s','FontSize',14); 
    ylabel('\zeta_2','FontSize',14);
    title('A. \zeta_2 separates the two regimes','FontSize',18);

    nexttile;
    errorbar(sValues,meanC2,CIc2,'o','LineWidth',1.5,'DisplayName','full SDE'); hold on;
    plot(sTheory,theoryC2,'k-','LineWidth',2,'DisplayName','theorem boundary mean');
    xline(sCritical,'r--','HandleVisibility','off'); 
    set(gca,'XScale','log'); 
    grid on;
    xlabel('IL-2 input s','FontSize',14); 
    ylabel('finite-time occupation mean C_2','FontSize',14);
    title('B. C_2: extinction to positive occupation','FontSize',18); 
    legend('Location','best');

    nexttile;
    errorbar(sValues,meanT,CIt,'o','LineWidth',1.5,'DisplayName','full SDE'); hold on;
    plot(sTheory,theoryT,'k-','LineWidth',2,'DisplayName','m_1 or m_2 prediction');
    xline(sCritical,'r--','HandleVisibility','off'); 
    set(gca,'XScale','log'); 
    grid on; 
    ylim([0 1.03]);
    xlabel('IL-2 input s','FontSize',14); 
    ylabel('finite-time occupation mean T','FontSize',14);
    title('C. Tumor mean follows the boundary law','FontSize',18); 
    legend('Location','best');

    nexttile;
    errorbar(sValues,fittedC1,fittedC1-rateQuantiles(1,:), ...
        rateQuantiles(3,:)-fittedC1,'o','LineWidth',1.5, ...
        'DisplayName','median and 10-90% path rates'); hold on;
    set(gca,'XScale','log');
    semilogx(sValues,predictedC1,'k-','LineWidth',2,'DisplayName','\zeta_1 or \Lambda_{1|2}');
    yline(0,'k:','HandleVisibility','off'); 
    xline(sCritical,'r--','HandleVisibility','off'); 
    grid on;
    xlabel('IL-2 input s','FontSize',14); 
    ylabel('C_1 logarithmic exponent','FontSize',14);
    title('D. C_1 remains extinct in both regimes','FontSize',18);
    legend('Location','best');
    il2five.figureTitle('Interpretation 2.1: extinction to partial persistence',cfg);
end
il2five.saveResults(fig,results,cfg,'figure_3_interpretation21_transition');
end

function out=localAnchorRun(p0,noise,sValues,sim,seed)
out=repmat(struct('s',NaN,'dt',NaN,'meanC2',NaN,'meanT',NaN),1,numel(sValues));
half=sim; 
half.dt=sim.dt/2; 
half.nPaths=min(sim.nPaths,48);
for j=1:numel(sValues)
    p=p0; 
    p.s=sValues(j); 
    z=il2five.thresholds(p,noise);
    rng(seed,'twister'); 
    [time,Z]=il2five.simulateFullLog(p,noise, ...
        [z.I0;0.08;0.06;0.75],half);
    C2=il2five.stateMatrix(Z,3); T=il2five.stateMatrix(Z,4);
    out(j)=struct('s',p.s,'dt',half.dt, ...
        'meanC2',mean(il2five.windowMean(time,C2,0.5,1)), ...
        'meanT',mean(il2five.windowMean(time,T,0.5,1)));
end
end
