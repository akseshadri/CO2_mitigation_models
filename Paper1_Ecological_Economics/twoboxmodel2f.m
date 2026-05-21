% twoboxmodel2f - Two-box energy balance model with radiative forcing
% ODE right-hand side for surface (y(1)) and deep ocean (y(2)) temperature.
% Computes forcing from BC concentration, CO2 concentration, and other RF.
% Reads histF.txt and RFother.txt via global variables.
% Used by Figs2_3.m, Figs4_5.m, Fig6.m via ode45.
function dy = twoboxmodel2f(t,y)

global RFflag F01 x01 x2_PI cs cd beta epsilon gamma tbc x1 tco2 x2 thist Fhist t45 F45 t85 F85

% concentration at time t
if t <= 2014,
    F = interp1(thist,Fhist,t);
else
    % concentration at time t
    x1_t = interp1(tbc,x1,t);
    x2_t = interp1(tco2,x2,t);
    
    % radiative forcing at time t
    F2_t = 5.35*log(x2_t/x2_PI);
    F1_t = F01*x1_t/x01;
    
    if RFflag == 1,
        Fothers_t = interp1(t45,F45,t);
    else
        Fothers_t = interp1(t85,F85,t);
    end
    
    F = F1_t + F2_t + Fothers_t; 
end



dy = zeros(2,1);    % a column vector
dy(1) = -(beta+epsilon*gamma)/cs*y(1) + epsilon*gamma/cs*y(2) + F/cs;
dy(2) = gamma/cd*y(1) - gamma/cd*y(2);

%figure(1), plot(t,y(1), '.'), hold on
