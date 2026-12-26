function results = figure_S1_theorem22_extinction(varargin)
%FIGURE_S1_THEOREM22_EXTINCTION Corroborate Theorem 2.3(i) (Figure S1).
%
% Tests the exact almost-sure immune extinction slopes, convergence of the
% state to m1=(I0,0,0,1), and transition/occupation proxies against m1.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% create a full path to the current folder
thisDir=fileparts(mfilename('fullpath'));
% add the folder "theorem_five_figures" into MATLAB search path
addpath(thisDir); 
% call function "parseOptions" in the folder "+il2five"
% with default seed 26001 and save it into "cfg"
cfg=il2five.parseOptions(26001,varargin{:});
% Call function "cases" in the folder "+il2five"
allCases=il2five.cases;
% Take the parameter set for immune extinction
c=allCases.extinction; 
p=c.p; 
noise=c.noise;
% Compute all exact finite/saturated boundary rates with
% parameter set p and noise 
z=il2five.thresholds(p,noise);
% Check if the parameter set p and noise satisfies Theorem 2.3(i)
assert(p.mu1>p.k1 && p.mu2>p.sigma && z.zeta2<0, ...
    'The stored extinction case violates Theorem 2.3(i).');

if cfg.Quick % for the preview suite
    sim=struct('tFinal',220,'dt',0.04,'nPaths',48,'saveEvery',5);
else % for the publication design
    sim=struct('tFinal',1000,'dt',0.02,'nPaths',500,'saveEvery',20);
end
% Set the seed as 26001 using Mersenne Twister algorithm for reproducibility
rng(cfg.Seed,'twister'); 
% Run the full SDE system with p and noise
[time,Z]=il2five.simulateFullLog(p,noise,c.x0,sim);
% 
stats=localStatistics(time,Z,z);

convergence=[];
if cfg.RunConvergence
    half=sim; half.dt=sim.dt/2;
    if ~cfg.Quick 
        half.nPaths=min(128,sim.nPaths); 
    end
    rng(cfg.Seed+1,'twister'); 
    [timeHalf,ZHalf]=il2five.simulateFullLog(p,noise,c.x0,half);
    convergence=localFinalSummary(timeHalf,ZHalf,z);
    convergence.dt=half.dt;
end

results=struct('description',c.description,...
               'caseDefinition',c, ...
               'thresholds',z,...
               'conditionMargins',[p.mu1-p.k1,p.mu2-p.sigma,-z.zeta2], ...
               'time',time,...
               'Z',Z,...
               'statistics',stats,...
               'simulationSettings',sim, ...
               'convergence',convergence,...
               'seed',cfg.Seed);

fprintf('\nFigure S1 -- Theorem 2.3(i), immune extinction\n');
fprintf('  zeta1=%+.6f, zeta2=%+.6f; final median slopes=(%+.6f,%+.6f).\n', ...
    z.zeta1,z.zeta2,stats.finalMedianSlopes);

fig=[];
if cfg.MakeFigures
    fig=figure('Color','w','Position',[80 80 1450 610]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

    ax=nexttile;
    representative=stats.representativePath;
    % Immune populations use the logarithmic left y-axis.
    yyaxis(ax,'left');
    hC1=semilogy(ax,time,max(representative(2,:),realmin),'-','LineWidth',1.8, ...
        'Color',[0.15 0.42 0.78],'DisplayName','C_1(t)');
    hold(ax,'on');
    hC2=semilogy(ax,time,max(representative(3,:),realmin),'-','LineWidth',1.8, ...
        'Color',[0.14 0.62 0.30],'DisplayName','C_2(t)');
    ax.YAxis(1).Scale='log';
    ax.YAxis(1).Color=[0.20 0.20 0.20];
    ylabel(ax,'C_1(t) and C_2(t) (log scale)','FontSize',14);

    % IL-2 and tumor populations use the linear right y-axis.
    yyaxis(ax,'right');
    hI=semilogy(ax,time,representative(1,:),'-','LineWidth',1.8, ...
        'Color',[0.45 0.20 0.70],'DisplayName','I(t)');
    hT=semilogy(ax,time,representative(4,:),'-','LineWidth',1.8, ...
        'Color',[0.78 0.25 0.18],'DisplayName','T(t)');
    ax.YAxis(2).Scale='linear';
    ax.YAxis(2).Color=[0.20 0.20 0.20];
    ylabel(ax,'I(t) and T(t) (log scale)','FontSize',14);
    ylim(ax,[0 1.05*max([1,z.I0,representative(1,:),representative(4,:)])]);
    yline(ax,z.I0,':','I_0','Color',[0.45 0.20 0.70], ...
        'HandleVisibility','off','LabelHorizontalAlignment','left');
    yline(ax,1,':','T=1','Color',[0.78 0.25 0.18], ...
        'HandleVisibility','off','LabelHorizontalAlignment','left');
    grid(ax,'on');
    xlabel(ax,'time','FontSize',14);
    title(ax,'A. A representative path approaches (I_0,0,0,1)', 'FontSize',18);
    legend(ax,[hI,hC1,hC2,hT],{'I(t)','C_1(t)','C_2(t)','T(t)'}, ...
        'Location','west','FontSize',12);

    nexttile;
    valid=time>0;
    il2five.plotBand(time(valid),stats.slopeC1(:,valid),[0.15 0.42 0.78],'C_1 slope');
    il2five.plotBand(time(valid),stats.slopeC2(:,valid),[0.14 0.62 0.30],'C_2 slope');
    yline(z.zeta1,'--','\zeta_1','LineWidth',1.8,'Color',[0.15 0.42 0.78], ...
        'HandleVisibility','off');
    yline(z.zeta2,'--','\zeta_2','LineWidth',1.8,'Color',[0.14 0.62 0.30], ...
        'HandleVisibility','off'); 
    grid on;
    xlabel('time','FontSize',14); 
    ylabel('[log C_i(t)-log C_i(0)]/t','FontSize',14);
    title('B. Pathwise logarithmic slopes approach exact rates', 'FontSize',18);
    legend('Location','best','FontSize',12);
    ylim([-0.3 0]);

    il2five.figureTitle('Theorem 2.3(i): immune extinction',cfg);
end
il2five.saveResults(fig,results,cfg,'figure_S1_theorem22_extinction');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local function: localStatistics
function stats=localStatistics(time,Z,z)
I=il2five.stateMatrix(Z,1); % convert I-component into paths-by-time matrix 
logC1=il2five.stateMatrix(Z,2,"stored"); % convert logC1-component into paths-by-time matrix
logC2=il2five.stateMatrix(Z,3,"stored"); % convert logC2-component into paths-by-time matrix
T=il2five.stateMatrix(Z,4); % % convert T-component into paths-by-time matrix
C1=exp(logC1); % exponentiate logC1 to get C1 
C2=exp(logC2); % exponentiate logC2 to get C2
slope1=(logC1-logC1(:,1))./time; % pathwise log slope of C1
slope2=(logC2-logC2(:,1))./time; % pathwise log slope of C2
slope1(:,1)=NaN; % assign the first column of slope1 to be NaN since time(1)=0
slope2(:,1)=NaN; % assign the first column of slope2 to be NaN since time(1)=0
Ierr=abs(I-z.I0)/(1+z.I0); 
C1b=C1./(1+C1); 
C2b=C2./(1+C2);
Terr=abs(1-T); 
distance=(Ierr+C1b+C2b+Terr)/4;
transition=mean(distance,1); 
occupation=mean(il2five.runningMean(time,distance),1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Select one reproducible, non-cherry-picked path: the path whose pair of
% terminal immune slopes is closest to the componentwise ensemble median,
% after scaling each coordinate by its median absolute deviation.
terminalSlopes=[slope1(:,end),slope2(:,end)]; % last column of slope1 and slope2
slopeCenter=median(terminalSlopes,1); % compute median of each column
slopeScale=median(abs(terminalSlopes-slopeCenter),1);
slopeScale=max(slopeScale,1e-12); % avoid divide by zero
representativeScore=sum(abs((terminalSlopes-slopeCenter)./slopeScale),2);
[~,representativeIndex]=min(representativeScore);
representativePath=[I(representativeIndex,:);...
                    C1(representativeIndex,:);...
                    C2(representativeIndex,:);...
                    T(representativeIndex,:)];

stats=struct('slopeC1',slope1,...
             'slopeC2',slope2,...
             'IError',Ierr, ...
             'C1Bounded',C1b,...
             'C2Bounded',C2b,...
             'TError',Terr, ...
             'transitionProxy',transition,...
             'occupationProxy',occupation, ...
             'representativePathIndex',representativeIndex, ...
             'representativePath',representativePath, ...
             'finalMedianSlopes',[median(slope1(:,end)),median(slope2(:,end))], ...
    'slopeErrors',[median(slope1(:,end))-z.zeta1,median(slope2(:,end))-z.zeta2]);
end

function summary=localFinalSummary(time,Z,z)
s=localStatistics(time,Z,z);
summary=struct('finalMedianSlopes',s.finalMedianSlopes, ...
               'slopeErrors',s.slopeErrors,...
               'transitionProxy',s.transitionProxy(end), ...
               'occupationProxy',s.occupationProxy(end));
end
