% to use this, you will need mach number, characterisitc length, and altitude
in2m = 0.0254;
feet2m = in2m*12;

%%% Enter here
bodylength = 206 * in2m; % characteristic length of object (i.e. airfoil mean aerodynamic chord or length of rocket)
alt = 10000* feet2m;
mach = 1.8;
r = 1.2; % growth rate for boundary layers. 1.2 is pretty standard
k = 5e-5; % roughness height (5e-5 = 50 microns ~ regular paint)
y_plus = 1; % y+ is a nondimensional distance from the wall (relative to freestream)
%%%


[rho, a] = atmo(alt);
vel = mach*a;
function [rho, a] = atmo(alt)
    % Constants
    P0 = 101325;    % Sea level pressure (Pa)
    T0 = 288.15;    % Sea level temp (K) - Standard Atmosphere
    L  = 0.0065;    % Temperature lapse rate (K/m)
    R  = 287.05;    % Gas constant for air (J/kg*K)
    g  = 9.80665;   % Gravity
    gamma = 1.4;    % Ratio of specific heats

    % Current Temperature (Standard Lapse Model)
    temp = T0 - L * alt;
    temp = max(temp, 216.65); % Floor at Tropopause temp to prevent errors
    a = sqrt(gamma * R * temp);
    pressure = P0 * (1 - L*alt/T0)^(g/(L*R));
    rho = pressure / (R * temp);
end

Re = rho*vel*bodylength / 1.789e-5; 

if(mach<1)
    Re_cutoff = 38.21*(bodylength/(k))^1.053;
else
    Re_cutoff = 44.62*(bodylength/k)^1.053 * mach^1.16;
end

Re_cfd = min(Re, Re_cutoff);
C_f_cfd = 0.455/(log10(Re_cfd)^2.58*(1+0.144*mach^2)^0.65);
delta_Y = y_plus * 1.789e-5 / rho / sqrt(0.5*vel^2*C_f_cfd)
BL_height = 0.37*bodylength/(Re_cfd^0.2)
N = log(1 - (BL_height * (1 - r) / delta_Y)) / log(r)

