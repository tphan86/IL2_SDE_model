function results = figure_S2_theorem22_partial_persistence(varargin)
%FIGURE_S2_THEOREM22_PARTIAL_PERSISTENCE Corroborate Theorem 2.3(ii) (Figure S2).
%
% The full-system occupation measure is compared with the reduced boundary
% law nu*.  No terminal-time law convergence is inferred.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
thisDir=fileparts(mfilename('fullpath')); 
addpath(thisDir);
cfg=il2five.parseOptions(26002,varargin{:}); 
allCases=il2five.cases;
c=allCases.partial; 
p=c.p; 
noise=c.noise; 
z0=il2five.thresholds(p,noise);
assert(p.mu1>p.k1+z0.d1 && p.mu2>p.sigma+z0.dInfinity && z0.zeta2>0, ...
    'The stored partial-persistence case violates Theorem 2.3(ii).');

if cfg.Quick
    sim=struct('tFinal',420,'dt',0.04,'nPaths',48,'saveEvery',5);
else
    sim=struct('tFinal',1000,'dt',0.02,'nPaths',500,'saveEvery',20);
end

boundaryInitial=[z0.meanC2Finite;z0.q2];
rng(cfg.Seed,'twister');
[timeB,ZB]=il2five.simulateBoundaryLog(p,noise.tau2,z0.h0,boundaryInitial,sim);
C2B=exp(il2five.stateMatrix(ZB,1,"stored")); 
TB=il2five.stateMatrix(ZB,2,"stored");
pathET2=il2five.windowMean(timeB,TB.^2,0.5,1); 
ET2=mean(pathET2);
z=il2five.thresholds(p,noise,ET2,NaN);
assert(z.lambda12<0,'Estimated Lambda_1|2 must be negative in this case.');

rng(cfg.Seed+1,'twister'); 
[time,Z]=il2five.simulateFullLog(p,noise,c.x0,sim);
stats=localStatistics(time,Z,z,C2B,TB,timeB);

convergence=[];
if cfg.RunConvergence
    half=sim; half.dt=sim.dt/2; 
    half.nPaths=min(sim.nPaths,96);
    rng(cfg.Seed+2,'twister');
    [tBH,zBH]=il2five.simulateBoundaryLog(p,noise.tau2,z.h0,boundaryInitial,half);
    TBH=il2five.stateMatrix(zBH,2,"stored");
    ET2H=mean(il2five.windowMean(tBH,TBH.^2,0.5,1));
    zH=il2five.thresholds(p,noise,ET2H,NaN);
    rng(cfg.Seed+3,'twister'); 
    [tH,ZH]=il2five.simulateFullLog(p,noise,c.x0,half);
    logC1H=il2five.stateMatrix(ZH,2,"stored");
    convergence=struct('dt',half.dt,...
                       'ET2',ET2H,...
                       'lambda12',zH.lambda12,...
                       'finalMedianC1Slope',median((logC1H(:,end)-logC1H(:,1))/tH(end)));
end

results=struct('description',c.description,...
               'caseDefinition',c,'thresholds',z, ...
               'conditionMargins',[p.mu1-p.k1-z.d1,p.mu2-p.sigma-z.dInfinity, ...
                                   z.zeta2,-z.lambda12], ...
               'time',time,...
               'Z',Z,...
               'boundaryTime',timeB,...
               'boundaryZ',ZB, ...
               'boundaryPathET2',pathET2,...
               'statistics',stats,...
               'simulationSettings',sim, ...
               'convergence',convergence,...
               'seed',cfg.Seed);

fprintf('\nFigure S2 -- Theorem 2.3(ii), partial immune persistence\n');
fprintf('  zeta2=%+.6f, E_nu[T^2]=%.6f, Lambda12=%+.6f, fitted=%+.6f.\n', ...
    z.zeta2,ET2,z.lambda12,stats.finalMedianC1Slope);

fig=[];
if cfg.MakeFigures
    fig=figure('Color','w','Position',[80 80 1450 650]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    ax=nexttile;
    representative=stats.representativePath;
    yyaxis(ax,'left');
    hC1=semilogy(time,max(representative(2,:),realmin),'-','LineWidth',1.8, ...
        'Color',[0.15 0.42 0.78],'DisplayName','C_1(t)');
    ylabel('C_1(t) (log scale)','FontSize',14); 
    ax.YAxis(1).Color=[0.15 0.42 0.78];
    yyaxis(ax,'right');
    hI=plot(time,representative(1,:),'-','LineWidth',1.8, ...
        'Color',[0.45 0.20 0.70],'DisplayName','I(t)'); hold on;
    hC2=plot(time,representative(3,:),'-','LineWidth',1.8, ...
        'Color',[0.14 0.62 0.30],'DisplayName','C_2(t)');
    hT=plot(time,representative(4,:),'-','LineWidth',1.8, ...
        'Color',[0.78 0.25 0.18],'DisplayName','T(t)');
    yline(z.I0,':','I_0','Color',[0.45 0.20 0.70], ...
        'HandleVisibility','off','LabelHorizontalAlignment','right');
    % yline(z.meanC2Finite,':','E_{\nu^*}[C_2]','Color',[0.14 0.62 0.30], ...
    %     'HandleVisibility','off','LabelHorizontalAlignment','right');
    yline(z.meanC2Finite,':','Color',[0.14 0.62 0.30],'LineWidth',1.5);
    % yline(z.q2,':','E_{\nu^*}[T]','Color',[0.78 0.25 0.18], ...
    %     'HandleVisibility','off','LabelHorizontalAlignment','right');
    yline(z.q2,':','Color',[0.78 0.25 0.18],'LineWidth',1.5);
    ylim([0 1]); 
    ylabel('dimensionless I(t), C_2(t), and T(t)','FontSize',14);
    ax.YAxis(2).Color=[0.20 0.20 0.20]; 
    grid on; 
    xlabel('time','FontSize',14);
    title('A. Extinction of C_1 and fluctuations in the m_2 regime','FontSize',18);
    legend([hI,hC1,hC2,hT],{'I(t)','C_1(t)','C_2(t)','T(t)'}, ...
        'Location','west','FontSize',12);

    nexttile; 
    valid=time>0;
    il2five.plotBand(time(valid),stats.C1Slope(:,valid),[0.15 0.42 0.78],'full-system C_1 slope');
    yline(z.lambda12,'k--','\Lambda_{1|2}','HandleVisibility','off','LineWidth',1.8); 
    grid on;
    xlabel('time','FontSize',14); 
    ylabel('[log C_1(t)-log C_1(0)]/t','FontSize',14);
    title('B. C_1 logarithmic extinction rate','FontSize',18);
    legend('Location','southwest','FontSize',12);
    ylim([-0.3,0]);

    % Occupation inset supplies evidence for the measure-valued conclusion.
    il2five.figureTitle('Theorem 2.3(ii): partial immune persistence',cfg);
    drawnow;
    inset=axes('Parent',fig,'Position',[0.72 0.61 0.20 0.22]);
    plot(inset,time,stats.runningC2/z.meanC2Finite,'LineWidth',1.5); 
    hold(inset,'on');
    plot(inset,time,stats.runningT/z.q2,'LineWidth',1.5);
    plot(inset,time,stats.runningTSq/ET2,'LineWidth',1.5);
    yline(inset,1,'k:','HandleVisibility','off'); 
    grid(inset,'on');
    ylim(inset,[0.5 1.6]); 
    title(inset,'Normalized occupation moments','FontSize',10);
    xlabel(inset,'time','FontSize',9);
    legend(inset,{'C_2','T','T^2'},'Location','best','FontSize',8);
end
il2five.saveResults(fig,results,cfg,'figure_S2_theorem22_partial_persistence');
end

function stats=localStatistics(time,Z,z,C2B,TB,timeB)
logC1=il2five.stateMatrix(Z,2,"stored"); 
C2=il2five.stateMatrix(Z,3);
T=il2five.stateMatrix(Z,4); 
I=il2five.stateMatrix(Z,1);
C1=exp(logC1);
slope=(logC1-logC1(:,1))./time; 
slope(:,1)=NaN;
runningC2=mean(il2five.runningMean(time,C2),1);
runningT=mean(il2five.runningMean(time,T),1);
runningTSq=mean(il2five.runningMean(time,T.^2),1);

% Select one reproducible full-system path that is jointly typical for the
% C1 extinction slope and the post-burn-in occupation behavior near m2.
burn=time>=0.5*time(end); 
duration=time(end)-time(find(burn,1,'first'));
pathC2Mean=trapz(time(burn),C2(:,burn),2)/duration;
pathTMean=trapz(time(burn),T(:,burn),2)/duration;
pathTSqMean=trapz(time(burn),T(:,burn).^2,2)/duration;
pathIError=trapz(time(burn),abs(I(:,burn)-z.I0),2)/duration;
features=[slope(:,end),pathC2Mean,pathTMean,pathTSqMean,pathIError];
featureCenter=median(features,1);
featureScale=median(abs(features-featureCenter),1);
featureScale=max(featureScale,1e-12);
representativeScore=sum(abs((features-featureCenter)./featureScale),2);
[~,representativeIndex]=min(representativeScore);
representativePath=[I(representativeIndex,:);C1(representativeIndex,:); ...
    C2(representativeIndex,:);T(representativeIndex,:)];

horizons=time(end)*[0.25 0.50 0.75 1];
c2Max=il2five.empiricalQuantile([C2(:);C2B(:)],0.995);
c2Edges=[-Inf linspace(0,max(c2Max,2*z.meanC2Finite),26) Inf]; 
tEdges=linspace(0,1,26);
distance=il2five.occupationHistogramDistance(time,C2,T,timeB,C2B,TB, ...
    horizons,c2Edges,tEdges);
stats=struct('C1Slope',slope,'finalMedianC1Slope',median(slope(:,end)), ...
    'runningC2',runningC2,'runningT',runningT,'runningTSq',runningTSq, ...
    'IError',mean(abs(I-z.I0),1),'histogramHorizons',horizons, ...
    'histogramDistance',distance,'c2Edges',c2Edges,'tEdges',tEdges, ...
    'representativePathIndex',representativeIndex, ...
    'representativePath',representativePath, ...
    'representativeFeatures',features(representativeIndex,:), ...
    'representativeFeatureCenter',featureCenter);
end
