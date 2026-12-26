function results = figure_5_noise_persistence_regimes(varargin)
%FIGURE_5_NOISE_PERSISTENCE_REGIMES Two noise/input maps and their rate cuts.
% Uses only reduced stationary boundary simulations to evaluate sufficient
% conditions. No cell is classified from finite-time full-system survival.
thisDir=fileparts(mfilename('fullpath')); 
addpath(thisDir);
cfg=il2five.parseOptions(26005,varargin{:}); 
cases=il2five.cases;
p=cases.map.p; 
fixedTau1=0.30; 
fixedTau2=0.10; 
cutS=15;
if cfg.Quick
    ns=25; 
    n1=29; 
    n2=19;
    sim=struct('tFinal',600,...
               'dt',0.04,...
               'nPaths',40, ...
               'burnFraction',0.5,...
               'commonRandomNumbers',true);
else
    ns=61; 
    n1=57; 
    n2=41;
    sim=struct('tFinal',3000,...
               'dt',0.02,...
               'nPaths',100, ...
               'burnFraction',0.5,...
               'commonRandomNumbers',true);
end
% Positive noise grids respect the hypotheses of the stochastic theorem.
% The exactly zero-noise model is a separate deterministic comparison.
s=unique([logspace(log10(0.03),log10(150),ns),2,cutS]);
tau1=unique([linspace(0.01,0.70,n1),fixedTau1]);
tau2=unique([linspace(0.005,0.36,n2),fixedTau2]);
fprintf('\nFigure 5: estimating saturated environments for %d tau2 values...\n',numel(tau2));
qinf=(p.mu2-p.sigma+tau2.^2/2)/p.k2;
eligible=p.mu2>p.sigma+tau2.^2/2 & qinf>0 & qinf<1;
Minf=nan(size(tau2)); 
CIinf=Minf;
rng(cfg.Seed,'twister');
im=il2five.estimateBoundaryMoments(p,tau2(eligible),ones(1,nnz(eligible)),sim);
Minf(eligible)=im.meanTSq; 
CIinf(eligible)=im.CImeanTSq;
[S,T2]=meshgrid(s,tau2); H=S./(p.g*p.mu0+S);
Q2=(p.mu2-p.sigma*H+T2.^2.*H.^2/2)/p.k2;
finite=eligible(:) & Q2>0 & Q2<1 & p.sigma*H<p.mu2;
M2=nan(size(S)); 
CI2=M2;
fprintf('Figure 5: estimating %d finite boundary environments...\n',nnz(finite));
rng(cfg.Seed+1,'twister');
fm=il2five.estimateBoundaryMoments(p,T2(finite),H(finite),sim);
M2(finite)=fm.meanTSq; 
CI2(finite)=fm.CImeanTSq;
[~,jFixed]=min(abs(tau2-fixedTau2));
[S1,T1]=meshgrid(s,tau1);
map1=il2five.persistenceMasks(p,S1,T1,fixedTau2, ...
    repmat(M2(jFixed,:),numel(tau1),1),Minf(jFixed), ...
    repmat(CI2(jFixed,:),numel(tau1),1),CIinf(jFixed));
map2=il2five.persistenceMasks(p,S,fixedTau1,T2,M2, ...
    repmat(Minf(:),1,numel(s)),CI2,repmat(CIinf(:),1,numel(s)));
[~,iA]=min(abs(s-2)); [~,iB]=min(abs(s-cutS));
[~,iFixed]=min(abs(tau1-fixedTau1));
assert(map1.PA(iFixed,iA) && map1.PB(iFixed,iB) && ...
    map2.PA(jFixed,iA) && map2.PB(jFixed,iB), ...
    'The Figure 4 anchors must pass both maps, including interval checks.');

% Same-horizon dt/2 checks and a separate 2H check at four mechanism anchors.
convergence=[];
if cfg.RunConvergence
    anchors=[2 .30 .10;15 .30 .10;15 .12 .10;15 .30 .16];
    half=sim; half.dt=sim.dt/2; half.nPaths=min(sim.nPaths,48);
    longer=sim; longer.tFinal=2*sim.tFinal; longer.nPaths=min(sim.nPaths,48);
    convergence=struct('anchors',anchors,'columns',{{'s','tau1','tau2'}}, ...
        'base',localAnchors(p,anchors,sim,cfg.Seed+2), ...
        'halfStep',localAnchors(p,anchors,half,cfg.Seed+3), ...
        'doubleHorizon',localAnchors(p,anchors,longer,cfg.Seed+4), ...
        'halfStepSettings',half,'doubleHorizonSettings',longer);
end
results=struct('description','Noise-dependent sufficient persistence regimes.', ...
    'parameters',p,'fixedTau1',fixedTau1,'fixedTau2',fixedTau2,'cutS',cutS, ...
    's',s,'tau1',tau1,'tau2',tau2,'mapTau1',map1,'mapTau2',map2, ...
    'finiteBoundaryMoments',fm,'finiteMomentGridMask',finite, ...
    'infinityBoundaryMoments',im,'infinityMomentGridMask',eligible, ...
    'simulationSettings',sim,'convergence',convergence,'seed',cfg.Seed, ...
    'anchorIndices',[iFixed jFixed iA iB], ...
    'codeLabels',{{'outside common hypotheses','inconclusive','P_A','P_B','MC unresolved'}});
fprintf('Figure 5: tau1 map PA/PB/unresolved=%d/%d/%d; tau2 map=%d/%d/%d.\n', ...
    nnz(map1.PA),nnz(map1.PB),nnz(map1.uncertain), ...
    nnz(map2.PA),nnz(map2.PB),nnz(map2.uncertain));
fig=[];
if cfg.MakeFigures
    fig=figure('Color','w','Position',[40 40 1520 980]);
    layout=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    ax=nexttile; 
    localMap(ax,s,tau1,map1,results.codeLabels);
    ylabel(ax,'C_1 noise intensity \tau_1','FontSize',14);
    title(ax,'A. Vary \tau_1 and input s; \tau_2 = 0.10','FontSize',16);
    localContour(ax,log10(s),tau1,map1.lambda12,'--');
    yline(ax,sqrt(2*(p.k1-p.mu1)),':','\zeta_1=0', ...
        'LineWidth',1.5,'LabelHorizontalAlignment','left');
    xline(ax,log10(il2five.criticalTreatment(p,fixedTau2)),':','\zeta_2=0', ...
        'LineWidth',1.5,'LabelVerticalAlignment','bottom');
    localAnchorsOnMap(ax,fixedTau1);

    ax=nexttile; 
    localMap(ax,s,tau2,map2,results.codeLabels);
    ylabel(ax,'C_2 noise intensity \tau_2','FontSize',14);
    title(ax,'B. Vary \tau_2 and input s; \tau_1 = 0.30','FontSize',16);
    localContour(ax,log10(s),tau2,map2.zeta2,':');
    localContour(ax,log10(s),tau2,map2.lambda12,'--');
    localContour(ax,log10(s),tau2,map2.lambdaInfinity,'-');
    localAnchorsOnMap(ax,fixedTau2);
    cb=colorbar(ax); cb.Layout.Tile='east'; cb.Ticks=0:4;
    cb.TickLabels=results.codeLabels; cb.FontSize=10;
    ax=nexttile; localRateCut(ax,tau1,map1,iB,false);
    xlabel(ax,'C_1 noise intensity \tau_1','FontSize',14);
    title(ax,'C. Invasion versus return at s = 15, \tau_2 = 0.10','FontSize',16);
    ax=nexttile; localRateCut(ax,tau2,map2,iB,true);
    xlabel(ax,'C_2 noise intensity \tau_2','FontSize',14);
    title(ax,'D. Changing the boundary environments at s = 15, \tau_1 = 0.30','FontSize',16);
    title(layout,'Noise-dependent sufficient persistence regimes','FontSize',16,'FontWeight','bold');
    if cfg.Quick
        subtitle(layout,'QUICK PREVIEW - pointwise Monte Carlo uncertainty; finite-time bias remains', ...
            'FontSize',11);
    % else
    %     subtitle(layout,'Colors evaluate Theorem 2.4; unclassified cells do not imply extinction','FontSize',11);
    end
end
il2five.saveResults(fig,results,cfg,'figure_5_noise_persistence_regimes');
end

function output=localAnchors(p,anchors,sim,seed)
s=anchors(:,1).'; t1=anchors(:,2).'; t2=anchors(:,3).';
h=s./(p.g*p.mu0+s); q=(p.mu2-p.sigma*h+t2.^2.*h.^2/2)/p.k2;
rng(seed,'twister'); im=il2five.estimateBoundaryMoments(p,t2,ones(size(t2)),sim);
M=nan(size(s)); C=M; good=q>0 & q<1;
rng(seed+100,'twister'); fm=il2five.estimateBoundaryMoments(p,t2(good),h(good),sim);
M(good)=fm.meanTSq; C(good)=fm.CImeanTSq;
output=il2five.persistenceMasks(p,s,t1,t2,M,im.meanTSq,C,im.CImeanTSq);
output.finiteMomentCheck=fm; output.infinityMomentCheck=im;
end

function localMap(ax,s,tau,map,labels)
% Display node classifications in midpoint cells on the actual log-s mesh.
% Vector polyshapes merge identical adjacent cells, avoiding PDF seams.
colors=[.64 .67 .71;.91 .92 .93;.96 .65 .19;.20 .64 .43;.66 .46 .75];
x=log10(s); xe=[x(1),(x(1:end-1)+x(2:end))/2,x(end)];
ye=[tau(1),(tau(1:end-1)+tau(2:end))/2,tau(end)];
hold(ax,'on');
for code=0:4
    region=polyshape;
    for j=1:numel(tau)
        changes=diff([false map.codes(j,:)==code false]);
        first=find(changes==1); last=find(changes==-1)-1;
        for k=1:numel(first)
            rect=polyshape([xe(first(k)) xe(last(k)+1) xe(last(k)+1) xe(first(k))], ...
                [ye(j) ye(j) ye(j+1) ye(j+1)]);
            region=union(region,rect);
        end
    end
    if ~isempty(region.Vertices)
        plot(ax,region,'FaceColor',colors(code+1,:),'FaceAlpha',1, ...
            'EdgeColor','none','DisplayName',labels{code+1});
    end
end
colormap(ax,colors); clim(ax,[-.5 4.5]);
xlim(ax,[x(1) x(end)]); ylim(ax,[tau(1) tau(end)]);
ticks=[.03 .1 .3 1 3 10 30 150];
xticks(ax,log10(ticks)); xticklabels(ax,string(ticks));
xlabel(ax,'IL-2 input s (log scale)','FontSize',14); 
box(ax,'on');
end

function localContour(ax,x,y,z,style)
finite=z(isfinite(z));
if ~isempty(finite) && min(finite)<0 && max(finite)>0
    contour(ax,x,y,z,[0 0],['k' style],'LineWidth',1.5,'HandleVisibility','off');
end
end

function localAnchorsOnMap(ax,y)
plot(ax,log10(2),y,'ko','MarkerFaceColor','w','MarkerSize',6,'HandleVisibility','off');
plot(ax,log10(15),y,'ks','MarkerFaceColor','w','MarkerSize',6,'HandleVisibility','off');
text(ax,log10(2),y,'  A','VerticalAlignment','bottom','FontWeight','bold');
text(ax,log10(15),y,'  B','VerticalAlignment','bottom','FontWeight','bold');
end

function localRateCut(ax,tau,map,j,showZeta2)
hold(ax,'on'); 
colors=[.17 .43 .75;.86 .39 .13;.46 .27 .66;.12 .57 .36];
z1=map.zeta1; 
if isscalar(z1), z1=repmat(z1,numel(tau),1); else, z1=z1(:,j); end
plot(ax,tau,z1,'Color',colors(1,:),'LineWidth',1.8,'DisplayName','\zeta_1');
if showZeta2
    plot(ax,tau,map.zeta2(:,j),'Color',colors(4,:),'LineWidth',1.8,'DisplayName','\zeta_2');
end
l12=map.lambda12(:,j); w12=map.lambda12CI(:,j);
li=map.lambdaInfinity; wi=map.lambdaInfinityCI;
if size(li,2)>1, li=li(:,j); wi=wi(:,j); end
localBand(ax,tau,l12,w12,colors(2,:)); localBand(ax,tau,li,wi,colors(3,:));
plot(ax,tau,l12,'Color',colors(2,:),'LineWidth',1.8,'DisplayName','\Lambda_{1|2}');
plot(ax,tau,li,'Color',colors(3,:),'LineWidth',1.8,'DisplayName','\Lambda_{1,\infty}');
yline(ax,0,'k:','HandleVisibility','off'); 
grid(ax,'on');
ylabel(ax,'logarithmic exponent'); xlim(ax,[tau(1) tau(end)]);
legend(ax,'Location','best','FontSize',12);
end

function localBand(ax,x,y,w,color)
x=x(:).'; y=y(:).'; w=w(:).'; good=isfinite(y) & isfinite(w);
x=x(good); y=y(good); w=w(good);
if numel(x)>1
    fill(ax,[x fliplr(x)],[y-w fliplr(y+w)],color, ...
        'FaceAlpha',.13,'EdgeColor','none','HandleVisibility','off');
end
end
