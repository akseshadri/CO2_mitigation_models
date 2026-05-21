% Fig1_2_3_4_5.m
% =========================================================================
% Generates: Figures 1-5 (and Figure 6, last line)
% Paper: Seshadri (2016), Global and Planetary Change 146, 22-29
%
% Sweeps emissions growth rate, stabilization time, and mitigation
% timescale to compute the time-delay between peak emissions and peak
% concentrations, and verifies the analytical approximations.
% Dependencies: co2conc_co2only.m, getnpointavg.m, co2.txt
% =========================================================================

clear, close all

global mu3 mu4 tau3
RFflag = 2;

palpoint = {'r.','g.','b.','c.','m.','k.'};
palline = {'r','g','b','c','m','k'};

%% conversion factor
cfp = 1/(3.67*1e9*120/9.5e14)/1e3;

%% inputs for CO2 cycle parameters
tau3 = 390; tau2 = 40;
r  = 1;

%% inputs for emissions parameters
grlist = linspace(0.01,0.03,5);
tglist = linspace(20,60,3);
taumlist = linspace(20,120,6);

%% fixed CO2 cycle parameters (CO2)
x1_PI = 285; % ppm

mu30 = 0.224;
mu40 = 0.297;

musum = mu30 + mu40;

%% calculate mu3 and mu4
mu4 = musum / (r+1);
mu3 = musum - mu4;
mu2 = (1-musum)/2;

mp_av_i_list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
mp_av_d_list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
mp_i_list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
mp_d_list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

mprlist = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
mpr2list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

t1list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
t2list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

grmat = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
tgmat = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
taummat = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

umaxlist = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

l1list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
l2list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
r1list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);
r2list = NaN(numel(grlist)*numel(tglist)*numel(taumlist),1);

for count = 1:numel(grlist)*numel(tglist)*numel(taumlist)
    [k,j,i] = ind2sub([numel(taumlist) numel(tglist) numel(grlist)] ,count);
    gr = grlist(i);
    tg = tglist(j);
    taum = taumlist(k);
    
    %% CO2 concentration and forcing
    [tabs,u,m11] = co2conc_co2only(gr,tg,taum);
    m = diff(m11);
    tabsu = getnpointavg(tabs,2); % corresponding to m
    
    %% rate of change of emissions
    mp = diff(m)./diff(tabsu);
    tabsuu = getnpointavg(tabsu,2);
    
    % relative t, t1, t2
    t = tabs - min(tabs);
    tu = tabsu - min(tabsu); % corresponding to m
    tuu = tabsuu - min(tabsu); % corresponding to mp
    
    [mmax,immax] = max(m);
    t1 = tu(immax);
    
    [umax,iumax] = max(u);
    t2 = t(iumax);
    
    %% Calculate mp_av_i mp_av_d mp_i and mp_d
    tuulin = linspace(min(tuu),max(tuu),1000);
    mplin = interp1(tuu,mp,tuulin);
    
    i1 = tuulin <= t1;
    i2 = tuulin >= t1 & tuulin <= t2;
    
    tuulin1 = tuulin(i1); mplin1 = mplin(i1);
    tuulin2 = tuulin(i2); mplin2 = mplin(i2);
    
    dt = tuulin(2) - tuulin(1);
    
    mp_av_i = sum(mplin1.*exp(tuulin1/tau3)*dt)/(exp(t1/tau3)-1)/tau3;
    mp_av_d = sum(mplin2.*exp(tuulin2/tau3)*dt)/(exp(t2/tau3)-exp(t1/tau3))/tau3;
    
    mp_i = sum(mplin1*dt)/(t1-0);
    mp_d = sum(mplin2*dt)/(t2-t1);
    
    %% Outputs
    mp_av_i_list(count) = mp_av_i;
    mp_av_d_list(count) = mp_av_d;
    
    mp_i_list(count) = mp_i;
    mp_d_list(count) = mp_d;
    
    mprlist(count) = mp_av_i/mp_av_d;
    mpr2list(count) = mp_i/mp_d;
    t1list(count) = t1; 
    t2list(count) = t2; 
    
    grmat(count) = gr; 
    tgmat(count) = tg; 
    taummat(count) = taum; 
    
    umaxlist(count) = umax;
    
    %% Fig 1 quantities
    l1 = mu3*tau3*exp(-t2/tau3)*(mp_av_i-(mp_av_i-mp_av_d)*exp(t1/tau3));
    l2 = -mu4*mp_d*t2;
    r1 = mu3*tau3*mp_av_d;
    r2 = mu4*(mp_i-mp_d)*t1;
    
    l1list(count) = l1; 
    l2list(count) = l2; 
    r1list(count) = r1; 
    r2list(count) = r2;
    
    %% Plot emissions and concentrations
    figure(1), subplot(2,2,1), plot(tabsu,m*cfp,char(palline(k)), 'LineWidth',0.25),...
        hold on, xlabel('year'), ylabel('emissions (PgC year^{-1})'),xlim([1950 2500]),%ylim([0 18]),...
        subplot(2,2,2), plot(tabs,u*cfp,char(palline(k)), 'LineWidth',0.25),...
        hold on, xlabel('year'), ylabel('concentrations (PgC)'),xlim([1950 2500]),%ylim([260 1300]),...
        subplot(2,2,3), plot((l1+l2)*cfp,(r1+r2)*cfp,char(palpoint(k))), hold on,...
        subplot(2,2,4), plot(l1*cfp,l2*cfp,char(palpoint(k))), hold on,...
        
    figure(2), plot(mprlist(count),t2-t1,char(palpoint(k))), hold on,
    
    %% Quantities for Fig. 5
    upeak = max(u);
    fup1 = (mu2*tau2)*(m(iumax)- tau3*mp(iumax));% ;
    fup2 = (mu3+mu4)*tau3*m(iumax);
    fup3 = mu4*m11(iumax);
    fup = 0*fup1 + fup2 + fup3 + x1_PI; 
    fupa = fup3;
    
    figure(5), subplot(1,2,1), plot(upeak*cfp,fup*cfp,char(palpoint(k))), hold on, grid on, xlim(cfp*[400 1200]), ylim(cfp*[400 1200]), ...
        xlabel('peak concentration (PgC)'), ylabel('approximation of eq. (30) (PgC)')
        subplot(1,2,2), plot((upeak-x1_PI)*cfp,fupa*cfp,char(palpoint(k))), hold on, grid on, xlim(cfp*[400 1200]), ylim(cfp*[300 800]), ...
        xlabel('peak concentration (PgC)'), ylabel('second term in eq. (30) (PgC)')
   % subplot(1,3,3), plot(taum,upeak*cfp,char(palpoint(k))), hold on, grid on, ylim(cfp*[400 1200]), ...
    %    ylabel('peak concentration (PgC)'), xlabel('mitigation timescale \tau_m (years)')
    
    
    
end

figure(1), subplot(2,2,3), xlabel('LHS of equation (13) (PgC year^{-1})'), ylabel('RHS of equation (13)  (PgC year^{-1})'),hold on,...
    plot([min(cfp*(r1list+r2list)) max(cfp*(r1list+r2list))],[min(cfp*(r1list+r2list)) max(cfp*(r1list+r2list))],'k--'), grid on,...
    xlim([min(cfp*(r1list+r2list)) max(cfp*(r1list+r2list))]), ylim([min(cfp*(r1list+r2list)) max(cfp*(r1list+r2list))]),...
    subplot(2,2,4), plot([-min(cfp*l2list) -max(cfp*l2list)],[min(cfp*l2list) max(cfp*l2list)],'k--'), grid on,...
    xlim([-max(cfp*l2list) -min(cfp*l2list)]), ylim([min(cfp*l2list) max(cfp*l2list)]),...
    xlabel('first term of LHS, f_1 (PgC year^{-1})'),  ylabel('second term of LHS, f_2 (PgC year^{-1})'),
figure(2), xlabel('ratio m''_a_v_,_i / m''_a_v_,_d' ), ylabel('time delay \deltat (years)'),...
    xlim([min(mprlist) max(mprlist)]), ylim([min(t2list-t1list) max(t2list-t1list)]),...
    leg = strcat('\tau_m=',num2str(taumlist')); legend(leg,'Location','NorthEast'), legend boxoff, grid on
figure(3), subplot(1,2,1), plot(mp_i_list*cfp,mp_av_i_list*cfp, 'k.'), hold on, ...
    xlabel('m''_i (PgC year^{-2})'), ylabel('m''_a_v_,_i (PgC year^{-2})'),...
    plot([min(cfp*(mp_av_i_list)) max(cfp*(mp_av_i_list))],[min(cfp*(mp_av_i_list)) max(cfp*(mp_av_i_list))],'k--'),...
    xlim([min(cfp*mp_av_i_list) max(cfp*mp_av_i_list)]), ylim([min(cfp*mp_av_i_list) max(cfp*mp_av_i_list)]),...
    subplot(1,2,2), plot(cfp*mp_d_list,cfp*mp_av_d_list, 'k.'), hold on, ...
    xlabel('m''_d (PgC year^{-2})'), ylabel('m''_a_v_,_d (PgC year^{-2})'),...
    plot([min(cfp*mp_d_list) max(cfp*mp_d_list)],[min(cfp*mp_d_list) max(cfp*mp_d_list)],'k--'),...
    xlim([min(cfp*mp_d_list) max(cfp*mp_d_list)]), ylim([min(cfp*mp_d_list) max(cfp*mp_d_list)])
figure(4), subplot(1,2,1), plot(taummat,mprlist, 'k.'), xlabel('mitigation timescale \tau_m (years)'), ylabel('ratio m''_a_v_,_i / m''_a_v_,_d'), ...
    xlim([18 122]), ylim([-1.3 -0.2]),...
    subplot(1,2,2), plot(taummat,t2list-t1list,'k.'), xlabel('mitigation timescale \tau_m (years)'), ylabel('time-delay \deltat (years)'), ...
xlim([18 122]),

figure(5), subplot(1,2,1), plot([1000 2500],[1000 2500],'k--')

%%
figure(10), plot(100./taummat,t2list-t1list,'k+'), xlabel('decarbonization rate (% year^{-1})'), ylabel('time-delay \deltat (years)'), xlim([0.5 5.1])...