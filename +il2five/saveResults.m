function saveResults(fig,results,cfg,stem)
%SAVERESULTS Save MAT data, vector PDF, and 300-dpi PNG.
if ~isempty(fig) 
    il2five.styleFigure(fig); 
    drawnow; 
end
if ~cfg.SaveResults 
    return; 
end
if ~isfolder(cfg.OutputDir) 
    mkdir(cfg.OutputDir); 
end
save(fullfile(cfg.OutputDir,[stem '.mat']),'results','-v7.3');
if isempty(fig) 
    return; 
end
drawnow;
axesHandles=findall(fig,'Type','axes');
for j=1:numel(axesHandles)
    if isprop(axesHandles(j),'Toolbar') && ~isempty(axesHandles(j).Toolbar)
        axesHandles(j).Toolbar.Visible='off';
    end
end
exportgraphics(fig,fullfile(cfg.OutputDir,[stem '.pdf']),'ContentType','vector');
exportgraphics(fig,fullfile(cfg.OutputDir,[stem '.png']),'Resolution',300);
end
