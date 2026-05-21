% twoboxmodel2f_hist - Two-box model driven by historical forcing only
% Simplified version of twoboxmodel2f for historical validation.
% Reads histF.txt via global variables.
% Used by Fig0_historicalrun.m via ode45.
function dy = twoboxmodel2f_hist(t,y)

global cs cd beta epsilon gamma thist Fhist


F = interp1(thist,Fhist,t);

dy = zeros(2,1);    % a column vector
dy(1) = -(beta+epsilon*gamma)/cs*y(1) + epsilon*gamma/cs*y(2) + F/cs;
dy(2) = gamma/cd*y(1) - gamma/cd*y(2);

