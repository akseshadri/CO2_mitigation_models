% Fig1.m
% =========================================================================
% Generates: Figure 1
% Paper: Seshadri (2015), Ecological Economics 114, 47-57
%
% Peak concentration and time-to-peak for the single-box model as a
% function of mitigation timescale.
% Dependencies: calcx.m
% =========================================================================

clear, close all
pal = {'r','g','b','c','m'};

%% short lived forcers
taux = 10/365; % 10 days, in years
x0 = 200e6; % kg 
m0 = 8.6e9; % kg/year  
x1_PI = 32e6; 
taum_min = 10;
taum_max = 100;
taumlist = logspace(log10(taum_min),log10(taum_max),20);
xnpeaklist = NaN(size(taumlist));
tmax = taum_max; 

% estimate of xp
Tp_est = taux*log(taumlist./taux*(1-(x0-x1_PI)/m0/taux));
xp_est = (x0-taux*m0)*exp(-Tp_est./taux)+taux*m0*exp(-Tp_est./taumlist)+x1_PI;
xpn_est = xp_est/x0;

counti = 0; countpi = 0;
for i = 1:numel(taumlist)
    counti = counti + 1;
    taum = taumlist(i);
    [t,x,tpeak,xpeak] = calcx(tmax,x0,taux,m0,taum,x1_PI);
    xn = x/x0; xnpeak = xpeak/x0;
    
    %% timeseries
    if mod(i,4) == 0
        countpi = countpi + 1;
        subplot(2,2,1),
        plot(t,xn, char(pal(countpi)),'LineWidth',2), hold on, xlabel('t (years)'), ylabel('x(t) / x_0'), xlim([0 40]), ylim([0.5 1.3])
    end

    xnpeaklist(i) = xnpeak; 
    
end
title(strrep('BC:$\tau_x$=$0.0275$year','$',' '))
xlim([-2 40]), ylim([0.8 1.4])
subplot(2,2,3),
plot(taumlist,xnpeaklist,'k'), hold on, xlabel('\tau_m (years)'), ylabel('x_p / x_0')
plot(taumlist,xpn_est,'k+')
xlim([10 100])
ylim([1.32 1.337])

%% long lived forcers
taux = 150; % years
x0 = 400; % ppm
m0 = 4.7; % ppm
x2_PI = 285; % ppm
taum_min = 10;
taum_max = 40;
taumlist = logspace(log10(taum_min),log10(taum_max),20);
xnpeaklist = NaN(size(taumlist));
tmax = 10000; 

% estimate of xp
xp_est = x0+taumlist.*(m0*(1-taumlist./taux)-(x0-x2_PI)/taux);
xpn_est = xp_est/x0;

counti = 0; countpi = 0;

for i = 1:numel(taumlist)
    counti = counti + 1;
    taum = taumlist(i);
    [t,x,tpeak,xpeak] = calcx(tmax,x0,taux,m0,taum,x2_PI);
    xn = x/x0; xnpeak = xpeak/x0;
    
    %% timeseries
    if mod(i,4) == 0
        countpi = countpi + 1;
        subplot(2,2,2),
        plot(t,xn, char(pal(countpi)),'LineWidth',2), xlabel('t (years)'), hold on, xlim([0 250]), 
    end

    xnpeaklist(i) = xnpeak; 
     
end
title(strrep('CO_2:$\tau_x$=$150$years','$',' '))

subplot(2,2,4),
plot(taumlist,xnpeaklist,'k'), hold on, xlabel('\tau_m (years)'), 
plot(taumlist,xpn_est,'k+')
xlim([10 40])

%% Legends
subplot(2,2,3), legend('exact','approx','Location','SouthEast'), legend('boxoff')
subplot(2,2,4), legend('exact','approx','Location','SouthEast'), legend('boxoff')
