function figureTitle(label,cfg)
%FIGURETITLE Explicitly distinguish a fast preview from the full experiment.
if cfg.Quick 
    label=[label ' [QUICK PREVIEW]']; 
end
sgtitle(label,'FontSize',24,'FontWeight','bold');
end
