% Fig6.m
% =========================================================================
% Generates: Figure 6
% Paper: Seshadri (2015), Ecological Economics 114, 47-57
%
% Effect of black carbon forcing on temperature response and cost ratios.
% Dependencies: co2conc.m, bcconc.m, twoboxmodel2f.m, co2.txt, histF.txt, RFother.txt
% =========================================================================


clear, close all

global RFflag F01 x01 taux1 m01 gr taum1 x1_PI x2_PI cs cd beta epsilon gamma tbc x1 tco2 x2 thist Fhist t45 F45 t85 F85

%% flags

RFflag = 1;
flag1 = 1; flag2 = 1; flag3 = 1;

s10 = sqrt(10);

%% ylimits
ylimstau = [1e0 1e2];


%% Load historical RF
[thist,Fhist] = textread('histF.txt');
mintime = min(thist); maxtime = max(thist);

%% Load RF scenarios
[t45,F45,t85,F85] = textread('RFother.txt');

%% ODE options
optionsc = odeset('RelTol',1e-2,'AbsTol',1e6,'MaxStep',1.0);
optionst = odeset('RelTol',1e-4,'AbsTol',[1e-2 1e-2],'MaxStep',1.0);



%% Fbc %%%%%%%%%%%%%%%%%%%%%%%%%

%% economy parameters
gr = 0.03;


Fbclist =  linspace(0.2,2.0,10);

for mainctr = 1:numel(Fbclist)
    Fbc = Fbclist(mainctr);
    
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
    F01 = 1*Fbc; % W/m^2
    
    
    %% 2-box model parameters
    maxtime = 500;
    
    cs = 4 * 3.48 / 1.5; % W*yr / m^2.K
    
    cd = 43*cs;
    
    gamma = 1; % W/m^2.K
    
    epsilon = 1.3; % efficiency of heat uptake
    
    DeltaTECS = 3; % K
    beta = 5.35*log(2)/DeltaTECS; % W/m^2.K
    
    tlist = linspace(0,250,1000);
    
    Ts0 = 0.8; Td0 = 0;
    
    
    %% Loop
    
    taum1list = cat(2,linspace(2,200,50));
    taum2list = cat(2,linspace(2,100,50));
    
    Tspeakmat = NaN(numel(taum1list),numel(taum2list));
    
    count = 0;
    for i = 1:numel(taum1list)
        count = count + 1
        taum1 = taum1list(i);
        [tbcfine,x1fine] = ode45(@bcconc,[0 2500-2014], x01, optionsc);
        tbcfine = tbcfine + 2014;
        
        tbc = min(tbcfine):max(tbcfine);
        x1 = interp1(tbcfine,x1fine,tbc);
        for j = 1:numel(taum2list)
            taum2 = taum2list(j);
            [tco2,x2] = co2conc(gr,taum2);
            
            % solve 2-box model
            [t,Y] = ode45(@twoboxmodel2f,[mintime 2500],[Ts0 Td0],optionst);
            
            Tsij = Y(:,1); [Tsijmax,indexmax] = max(Tsij);
            Tspeakmat(i,j) = Tsijmax;
            
            Tdij = Y(:,2);
            
        end
    end
    
    
    %% 2.5 K
    figure(999), [C2k, h2k] = contour(taum1list, taum2list, Tspeakmat',[2.0,2.0]);
    taum12k = C2k(1,2:size(C2k,2));
    taum22k = C2k(2,2:size(C2k,2));
    
    taum12kf = linspace(min(taum12k),max(taum12k),1000);
    taum22kf = interp1(taum12k,taum22k,taum12kf);
    
    ratiocostlist = [0.10 1.0 10];
    mintaum1 = NaN(size(ratiocostlist));
    mintaum2 = NaN(size(ratiocostlist));
    
    for i = 1:numel(ratiocostlist)
        ri = ratiocostlist(i);
        Cilist = 1./taum12kf + ri./taum22kf;
        [minCi,indexmini] = min(Cilist);
        mintaum1(i) = taum12kf(indexmini);
        mintaum2(i) = taum22kf(indexmini);
    end
    
    if mainctr == 1
        MinTau1Mat = mintaum1;
        MinTau2Mat = mintaum2;
        
    else
        MinTau1Mat = cat(1,MinTau1Mat,mintaum1);
        MinTau2Mat = cat(1,MinTau2Mat,mintaum2);
    end
end

%% Plot mitigation timescale
figure(6),
subplot(2,1,1), semilogy(Fbclist,MinTau1Mat(:,3),'rs-'), hold on,...
    semilogy(Fbclist,MinTau2Mat(:,3),'bo-','LineWidth',1.0), ylabel('\tau^{*}'),...
title(strcat('r_c = ',num2str(ratiocostlist(3),2))),...
    ylim(ylimstau),
xlim([min(Fbclist) max(Fbclist)]),...
    grid off,
xl = xlim; yl = ylim;
xp = min(xl) + 0.1*(max(xl)-min(xl));
yp = min(yl) + 0.1*(max(yl)-min(yl));
text(xp,yp,'(a)')
legend('\tau_1','\tau_2','Location','NorthEast'), legend('boxoff'),...
    

%% Plot cost

figure(6),

subplot(2,1,2), semilogy(Fbclist,1./s10./MinTau1Mat(:,3),'rs-'), hold on,...
    semilogy(Fbclist,s10*1./MinTau2Mat(:,3),'bo-','LineWidth',1.0), xlabel('F_1(0)'), ylabel('cost'),...
xlim([min(Fbclist) max(Fbclist)]),...
    grid off,
xl = xlim; yl = ylim;
xp = min(xl) + 0.1*(max(xl)-min(xl));
yp = min(yl) + 0.1*(max(yl)-min(yl));
text(xp,yp,'(b)')

%%