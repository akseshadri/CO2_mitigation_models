% Fig6.m
% =========================================================================
% Generates: Figure 6 (sensitivity to CO2 cycle parameters)
% Paper: Seshadri (2016), Global and Planetary Change 146, 22-29
%
% Varies tau3 (slow CO2 timescale) and mu4/mu3 ratio to examine
% sensitivity of the emissions-concentration time-delay.
% Dependencies: co2conc_co2only.m, getnpointavg.m, co2.txt
% =========================================================================

clear, close all

global mu3 mu4 tau3
RFflag = 2;

%% inputs for CO2 cycle parameters
tau3list = linspace(300,800,6);
rlist  = linspace(0.7,1.3,7);

%% inputs for emissions parameters
gr = 0.015;
tg = 60;
taum = 50;

%% fixed CO2 cycle parameters (CO2)
x1_PI = 285; % ppm

mu30 = 0.224;
mu40 = 0.297;

musum = mu30 + mu40;

%% initialize
mp_av_i_list = NaN(numel(tau3list)*numel(rlist),1);
mp_av_d_list = NaN(numel(tau3list)*numel(rlist),1);
mp_i_list = NaN(numel(tau3list)*numel(rlist),1);
mp_d_list = NaN(numel(tau3list)*numel(rlist),1);

mprlist = NaN(numel(tau3list)*numel(rlist),1);
mpr2list = NaN(numel(tau3list)*numel(rlist),1);

t1list = NaN(numel(tau3list)*numel(rlist),1);
t2list = NaN(numel(tau3list)*numel(rlist),1);

tau3mat = NaN(numel(tau3list)*numel(rlist),1);
rmat = NaN(numel(tau3list)*numel(rlist),1);

umaxlist = NaN(numel(tau3list)*numel(rlist),1);

%% main
for count = 1:numel(tau3list)*numel(rlist)
    [i,j] = ind2sub([numel(tau3list) numel(rlist)],count);
    tau3 = tau3list(i);
    r = rlist(j);
       
    %% calculate mu3 and mu4
    mu3 = musum / (r+1);% r = mu4/mu3; r+1 = (mu4+mu3)/mu3; mu3 = musum/(r+1)
    mu4 = musum - mu3;
    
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
    
    tau3mat(count) = tau3; 
    rmat(count) = r; 
        
    umaxlist(count) = umax;
end

%% Plot
deltalist = t2list - t1list; 
deltalist = reshape(deltalist, [numel(tau3list) numel(rlist)]);

figure(6), subplot(1,2,1), plot(rlist,deltalist, '.-'), xlabel('\mu_4 / \mu_3' ), ylabel('time delay \deltat (years)'), xlim([0.69 1.31])
subplot(1,2,2), plot(tau3list,deltalist', '.-') , xlabel('\tau_3 (years)' ), ylabel('time delay \deltat (years)'), xlim([300 800])

figure(10), contour(rlist,tau3list,deltalist), colorbar