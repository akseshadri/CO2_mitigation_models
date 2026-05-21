% Fig0_historicalrun.m
% =========================================================================
% Generates: Historical validation run (Fig 0 / supplementary)
% Paper: Seshadri (2015), Ecological Economics 114, 47-57
%
% Validates the two-box energy balance model against historical forcing.
% Dependencies: twoboxmodel2f_hist.m, histF.txt
% =========================================================================
%% "Economic tradeoffs in mitigation, due to different atmospheric lifetimes of CO2 and black carbon"
%% Ashwin K Seshadri
%% Figure 0: historical run

clear all, close all

global cs cd beta epsilon gamma thist Fhist

%% 2-box model parameters
cs = 4 * 3.48 / 1.5; % W*yr / m^2.K

cd = 100*cs; 

gamma = 1; % W/m^2.K

epsilon = 1.3; % efficiency of heat uptake

DeltaTECS = 3; % K   
beta = 5.35*log(2)/DeltaTECS; % W/m^2.K

tlist = linspace(0,250,1000); 

%% ODE options
options = odeset('RelTol',1e-5,'AbsTol',[1e-3 1e-3],'MaxStep',1);

%% Load historical RF
[thist,Fhist] = textread('histF.txt');
mintime = min(thist); maxtime = max(thist);

%% Integrate for Historical forcing
[t,Y] = ode45(@twoboxmodel2f_hist,[mintime maxtime],[0 0],options);
      
N = numel(t);
Ts0 = Y(N,1);
Td0 = Y(N,2);

%% Save

save IC Ts0 Td0


       
