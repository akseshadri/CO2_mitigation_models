% Figs2_3.m
% =========================================================================
% Generates: Figures 2 and 3
% Paper: Seshadri (2015), Ecological Economics 114, 47-57
%
% CO2 and BC concentration trajectories, temperature response, and cost
% tradeoffs for different mitigation scenarios using the two-box model.
% Dependencies: co2conc.m, bcconc.m, twoboxmodel2f.m, co2.txt, histF.txt, RFother.txt
% =========================================================================

clear, close all

global RFflag F01 x01 taux1 m01 gr taum1 x1_PI x2_PI cs cd beta epsilon gamma tbc x1 tco2 x2 thist Fhist t45 F45 t85 F85

RFflag = 1;

%% economy parameters
gr = 0.03; 

%% emission parameters (CO2)
taux2 = 150; % years
x02 = 400; % ppm
m0 = 4.7; % ppm
x2_PI = 285; % ppm

%% emissions parameters (BC)
taux1 = 10/365; % 10 days, in years
x01 = 200e6; % kg 
m01 = 8.6e9; % kg/year  
x1_PI = 32e6; 
F01 = 1; % W/m^2

%% 2-box model parameters
maxtime = 500;

cs = 4 * 3.48 / 1.5; % W*yr / m^2.K

cd = 43*cs; 

gamma = 1; % W/m^2.K

epsilon = 1.3; % efficiency of heat uptake

DeltaTECS = 3; % K
beta = 5.35*log(2)/DeltaTECS; % W/m^2.K

tlist = linspace(0,250,1000); 

Ts0 = 0.0; Td0 = 0; 

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e6,'MaxStep',1.0);
optionst = odeset('RelTol',1e-4,'AbsTol',[1e-2 1e-2],'MaxStep',1.0);

%% Load historical RF
[thist,Fhist] = textread('histF.txt');
mintime = min(thist); maxtime = max(thist);

%% Load RF scenarios
[t45,F45,t85,F85] = textread('RFother.txt');


%% Loop

taum1list = cat(2,linspace(2,200,50)); 
taum2list = cat(2,linspace(2,100,50));


%Tspeakmat = NaN(numel(taum1list),numel(taum2list));

count = 0;
for n = 1:numel(taum1list)*numel(taum2list)
    [i, j] = ind2sub([numel(taum1list) numel(taum2list)],n);
    
    taum1 = taum1list(i)
    
    taum2 = taum2list(j);
    
    % concentrations
    [tbcfine,x1fine] = ode45(@bcconc,[0 2500-2014], x01, optionsc);
    tbcfine = tbcfine + 2014;
    
    tbc = min(tbcfine):max(tbcfine);
    x1 = interp1(tbcfine,x1fine,tbc);
    
    [tco2,x2] = co2conc(gr,taum2);
    
    % solve 2-box model
    [t,Y] = ode45(@twoboxmodel2f,[mintime 2500],[Ts0 Td0],optionst);
    
    Tsij = Y(:,1); [Tsijmax,indexmax] = max(Tsij);
    Tspeakmat(n) = Tsijmax;
    
    Tdij = Y(:,2);
    
end

Tspeakmat = reshape(Tspeakmat,[numel(taum1list) numel(taum2list)]);

vplot = cat(2,[1.6:0.2:2.4],2.5,[2.6:0.2:3.6]);


figure(2), [cnts, cnth] = contour(taum1list, taum2list, Tspeakmat',vplot'); colorbar,...
    clabel(cnts,cnth),...
    xlabel('E-folding mitigation timescale \tau_m_1 for black-carbon (years)'),...
    ylabel('E-folding mitigation timescale \tau_m_2 for CO_2 (years)'), title('peak temperature (K)')



%% min delta K contour identify
figure, [C2k, h2k] = contour(taum1list, taum2list, Tspeakmat',[2,2]);
taum12k = C2k(1,2:size(C2k,2)); 
taum22k = C2k(2,2:size(C2k,2));

taum12kf = linspace(min(taum12k),max(taum12k),1000);
taum22kf = interp1(taum12k,taum22k,taum12kf); 

ratiocostlist = [0.1 0.5 2.0 10];
mintaum1 = NaN(size(ratiocostlist)); 
mintaum2 = NaN(size(ratiocostlist));

for i = 1:numel(ratiocostlist)
    ri = ratiocostlist(i);
    Cilist = 1./taum12kf + ri./taum22kf; 
    [minCi,indexmini] = min(Cilist); 
    mintaum1(i) = taum12kf(indexmini); 
    mintaum2(i) = taum22kf(indexmini);
end

MinC = 1./mintaum1 + ratiocostlist./mintaum2; 
MinC = spa_sf(MinC,2); %% 2 significant figures

%% max delta K contour identify
figure, [C2k, h2k] = contour(taum1list, taum2list, Tspeakmat',[3,3]);
taum12k = C2k(1,2:size(C2k,2)); 
taum22k = C2k(2,2:size(C2k,2));

taum12kf = linspace(min(taum12k),max(taum12k),1000);
taum22kf = interp1(taum12k,taum22k,taum12kf); 

ratiocostlist = [0.1 0.5 2.0 10];
mintaum1 = NaN(size(ratiocostlist)); 
mintaum2 = NaN(size(ratiocostlist));

for i = 1:numel(ratiocostlist)
    ri = ratiocostlist(i);
    Cilist = 1./taum12kf + ri./taum22kf; 
    [minCi,indexmini] = min(Cilist); 
    mintaum1(i) = taum12kf(indexmini); 
    mintaum2(i) = taum22kf(indexmini);
end

MaxC = 1./mintaum1 + ratiocostlist./mintaum2; 
MaxC = spa_sf(MaxC,2); %% 2 significant figures

%% 2.5 K contour identify
figure, [C2k, h2k] = contour(taum1list, taum2list, Tspeakmat',[2.5,2.5]);
taum12k = C2k(1,2:size(C2k,2)); 
taum22k = C2k(2,2:size(C2k,2));

taum12kf = linspace(min(taum12k),max(taum12k),1000);
taum22kf = interp1(taum12k,taum22k,taum12kf); 

ratiocostlist = [0.1 0.5 2.0 10];
mintaum1 = NaN(size(ratiocostlist)); 
mintaum2 = NaN(size(ratiocostlist));

for i = 1:numel(ratiocostlist),
    ri = ratiocostlist(i);
    Cilist = 1./taum12kf + ri./taum22kf; 
    [minCi,indexmini] = min(Cilist); 
    mintaum1(i) = taum12kf(indexmini); 
    mintaum2(i) = taum22kf(indexmini);
end

MedC = 1./mintaum1 + ratiocostlist./mintaum2; 
MedC = spa_sf(MedC,2); %% 2 significant figures

%% Plot 2.5 K contour and cost curves
taum1mat = repmat(taum1list,[numel(taum2list),1]); taum2mat = repmat(taum2list',[1 numel(taum1list)]);
ratiocostlist = [0.10 0.5 2.0 10];
textlist = {'(a)', '(b)', '(c)', '(d)','(e)', '(f)','(g)','(h)', '(i)' };

for i = 1:4
    rci = ratiocostlist(i);
    TC = 1./taum1mat + rci./taum2mat;
    figure(1000), subplot(2,2,i),...
        plot(taum12kf,taum22kf,'r','LineWidth',2),...
        hold on, ...
        vploti = [MaxC(i) MinC(i)];%linspace(MaxC(i),MinC(i),5);
    [cnts, cnth] = contour(taum1list, taum2list, TC, vploti,'k'); caxis([min(MaxC) max(MinC)]), %colorbar,...
    clabel(cnts,cnth),...
    if i > 2
        xlabel('\tau_m_1 (years)'),
    end
    
    if i==1 | i==3
        ylabel('\tau_m_2 (years)')
    end
    xlim([0 200]), ylim([0 100])
    title(strcat('r_c = ',num2str(rci,2)));
    
    %% Plot optimal cost curve
    figure, [C2k, h2k] = contour(taum1list, taum2list, TC,[MedC(i) MedC(i)]);
    taum12kc = C2k(1,2:size(C2k,2)); 
    taum22kc = C2k(2,2:size(C2k,2));

    taum12kfc = linspace(min(taum12kc),max(taum12kc),1000);
    taum22kfc = interp1(taum12kc,taum22kc,taum12kfc); 
    
    figure(1000), subplot(2,2,i),...
        plot(taum12kfc,taum22kfc,'b','LineWidth',2),...
        
    %% Plot vertical and horizontal dashed lines to optimal solution
    taum1si = mintaum1(i); taum2si = mintaum2(i);
    plot([taum1si,taum1si],[0,taum2si],'k:','LineWidth',1.5), % vertical line
    plot([0,taum1si],[taum2si,taum2si],'k:','LineWidth',1.5), % horizontal line
    
    %% Plot box labels
    xl = xlim; yl = ylim; 
    xp = min(xl) + 0.9*(max(xl)-min(xl)); 
    yp = min(yl) + 0.9*(max(yl)-min(yl)); 
    text(xp,yp,textlist(i))
end
