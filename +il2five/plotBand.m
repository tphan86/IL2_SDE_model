function plotBand(time,A,color,label,probabilities)
%PLOTBAND Plot pathwise median with an ensemble quantile envelope.
if nargin<5 
    probabilities=[0.10 0.50 0.90]; 
end
Q=il2five.pathQuantiles(A,probabilities);
fill([time fliplr(time)],[Q(1,:) fliplr(Q(3,:))],color, ...
    'FaceAlpha',0.14,'EdgeColor','none','HandleVisibility','off'); 
hold on;
plot(time,Q(2,:),'Color',color,'LineWidth',2,'DisplayName',label);
end
