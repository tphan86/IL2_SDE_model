function c = cases
%CASES Dimensionless parameters for the theorem-focused five-figure manuscript.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% baseline drift parameter set
base=struct('beta',1.6,... % production rate of IL-2 by CD4+
            'mu0',35,...   % degradation rate of IL-2
            's',2,...      % IL-2 treatment term
            'k1',0.30,...  % stimulation rate of CD4+ by tumor
            'mu1',0.35,... % clearance rate of CD4+
            'k2',0.10,...  % stimulation rate of CD8+ by tumor
            'sigma',0.80,... % max strength of IL-2 enhancing CD8+
            'g',0.015,...    % concentration of IL-2 at which enhancement strength of IL-2 achieves sigma/2
            'mu2',0.83,...   % clearance rate of CD8+
            'a',5);          % immune killing rate of tumor
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Noise intensities
noise=struct('tau1',0.20,...  % CD4+ induced noise
             'tau2',0.10);    % CD8+/IL-2 induced noise
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Immune extinction case (Figure S1)
c.extinction=localCase("extinction",...  % case name
                        base,...         % baseline drift parameter set
                        noise,...        % noise intensities
                        [0.20;0.12;0.10;0.45]); % initial value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Partial immune persistence case (Figure S2)
p=base; 
p.s=10;
c.partial=localCase("partial",...   % case name
                    p,...           % drift parameter set
                    noise,...       % noise intensities
                    [0.05;0.12;0.08;0.65]); % initial value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% For Figure 3, we allow IL-2 treatment term s to vary and
% so the drift parameter set is (1.6,35,s,0.3,0.35,0.1,0.8,0.015,0.83,5)
% and the noise parameter is (0.2,0.1). The initial value is
% (s/35,0.08,0.06,0.75)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% For Figure 4, we take the following parameter sets:
% PA: (1.6,35,2,0.3,0.16,0.1,0.8,0.015,0.85,5) for drift parameters
%     (0.3,0.1) for noise parameters
% PB: (1.6,35,15,0.3,0.16,0.1,0.8,0.015,0.85,5) for drift parameters
%     (0.3,0.1) for noise parameters
% Un-staged initial values:
% (I_0,1E-4,1E-2,0.99) - near tumor-only
% (I_0,0.05,0.05,0.5)  - moderate interior
% (max(1,5I_0),0.4,0.2,0.15) - large immune
% Staged initial values:
% PA: (I_0,1E-3,0,0.99) then C2 is seeded at 1E-2 at time 110
% PB: (I_0,0,1E-3,0.99) then C1 is seeded at 1E-4 at time 500 (time 300 in Quick mode)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% persistence map case (Figure 5)
route=base; 
route.mu1=0.16; 
route.mu2=0.85;
routeNoise=struct('tau1',0.30,...
                  'tau2',0.10);
route.s=2;
c.routeA=localCase("P_A",...
                    route,...           % drift parameters
                    routeNoise,...      % noise parameters
                    [route.s/route.mu0;1e-4;1e-2;0.99]); % initial values
route.s=15;
c.routeB=localCase("P_B",...         
                   route,...            % drift parameters
                   routeNoise,...       % noise parameters
                   [route.s/route.mu0;1e-4;1e-4;0.99]); % initial values
c.map=c.routeA; 
c.map.name="persistence_map";
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Local function
function s=localCase(name,p,noise,x0)
s=struct('name',name,...
         'p',p,...
         'noise',noise,...
         'x0',x0, ...
         'description',"Dimensionless theorem experiment.");
end
