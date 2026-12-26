function outputs = run_all_five_figures(varargin)
%RUN_ALL_FIVE_FIGURES Generate Figures S1, S2, 3, 4, and 5 of the paper.
% Seeds BaseSeed+1,...,BaseSeed+5 equal the default seeds of the drivers.
% Preview: outputs=run_all_five_figures('Quick',true);
% Publication design: outputs=run_all_five_figures;
thisDir=fileparts(mfilename('fullpath')); addpath(thisDir);
ip=inputParser;
addParameter(ip,'Quick',false,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'MakeFigures',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'SaveResults',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'RunConvergence',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'OutputDir',fullfile(thisDir,'results'),@(x)ischar(x)||isstring(x));
addParameter(ip,'BaseSeed',26000,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x));
parse(ip,varargin{:}); cfg=ip.Results;
if cfg.Quick && any(strcmp(ip.UsingDefaults,'OutputDir'))
    cfg.OutputDir=fullfile(thisDir,'quick_results');
end
common={'Quick',cfg.Quick,'MakeFigures',cfg.MakeFigures, ...
    'SaveResults',cfg.SaveResults,'RunConvergence',cfg.RunConvergence, ...
    'OutputDir',cfg.OutputDir};
drivers={@figure_S1_theorem22_extinction,@figure_S2_theorem22_partial_persistence, ...
    @figure_3_interpretation21_transition,@figure_4_theorem23_two_routes, ...
    @figure_5_noise_persistence_regimes};
names={'figureS1','figureS2','figure3','figure4','figure5'};
outputs=struct;
for j=1:numel(drivers)
    fprintf('\nGenerating %s (%d of %d)...\n',names{j},j,numel(drivers));
    outputs.(names{j})=drivers{j}(common{:},'Seed',cfg.BaseSeed+j);
    drawnow;
end
end
