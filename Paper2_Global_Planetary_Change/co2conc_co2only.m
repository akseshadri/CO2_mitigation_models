% co2conc_co2only - CO2 concentration from parameterized emissions pathway
% Projects emissions as GDP growth * exponential mitigation decay, then
% convolves with a 4-component impulse response function.
% Reads co2.txt for historical emissions.
% Used by Fig1_2_3_4_5.m and Fig6.m.
function [timp,xco2,m1] = co2conc_co2only(gr,tstab,taum2)

global mu3 mu4 tau3

[tpast,mpast] = textread('co2.txt');

mpast = mpast*3.67*1e9; % kg CO2
mpast = mpast*120/9.5e14; % ppmv CO2

tpast = tpast - max(tpast);

tfuture = linspace(1,1000,1000)';
m0 = mpast(numel(mpast));

gdp = (1 + gr).^min(tfuture,tstab);
mfuture = m0*gdp.*exp(-tfuture/taum2);

t = [tpast; tfuture];

m = [mpast; mfuture];
m1 = cumsum(m);

timp = linspace(0,1500,1501);

imp = 0.276*exp(-timp/4.30)+0.282*exp(-timp/36.5)+mu3*exp(-timp/tau3)+mu4;

timp = timp + 1751; 

%% concentration
xco2 = conv(m,imp) + 285; % ppm

%% output
timp = timp(1:1250);
xco2 = xco2(1:1250);
m1 = m1(1:1250)';
