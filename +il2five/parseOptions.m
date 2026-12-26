function cfg = parseOptions(defaultSeed,varargin)
%PARSEOPTIONS Common options; previews are kept separate from full runs.
suiteDir=fileparts(fileparts(mfilename('fullpath')));
ip=inputParser;
addParameter(ip,'Quick',false,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'MakeFigures',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'SaveResults',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'RunConvergence',true,@(x)islogical(x)&&isscalar(x));
addParameter(ip,'OutputDir',fullfile(suiteDir,'results'),@(x)ischar(x)||isstring(x));
addParameter(ip,'Seed',defaultSeed,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x));
parse(ip,varargin{:}); 
cfg=ip.Results;
if cfg.Quick && any(strcmp(ip.UsingDefaults,'OutputDir'))
    cfg.OutputDir=fullfile(suiteDir,'quick_results');
end
cfg.OutputDir=char(cfg.OutputDir);
end
