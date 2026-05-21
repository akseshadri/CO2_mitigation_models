% calcx - Analytical solution for single-box concentration model
% Computes concentration trajectory, peak value, and time to peak.
% Used by Fig1.m.
function [t,x,tpeak,xpeak] = calcx(tmax,x0,taux,m0,taum,x_PI)

t = linspace(0,tmax,1000);
x = x0*exp(-t./taux) + m0*taum*taux/(taux-taum)*(exp(-t./taux)-exp(-t./taum))+x_PI*(1-exp(-t./taux)); 
[xpeak,ipeak] = (max(x));
tpeak = t(ipeak);



