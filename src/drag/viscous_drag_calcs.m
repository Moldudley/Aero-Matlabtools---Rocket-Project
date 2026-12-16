clear; clc; close all;

%viscous (skin-friction) drag on blunt spike rocket, no fins

%Mach ranges for drag impulse and energy loss: one row per range, [M_min M_max].
%Only time steps with M_min <= M <= M_max count. Use Inf for "up to max Mach".
%Add or remove rows to change which ranges are reported.
M_ranges = [0    0.9;
            1.1  Inf];

%spike on/off: true = blunt spike on the nose, false = plain nose cone (no spike)
use_spike = true;

%inputs (in)
spk_len = 0;
spk_di = 0;
nc_len = 40;
body_len = 153;
bt_len = 15;
aft_di = 5.24;
diam = 8.4;

use_spike = use_spike && spk_len > 0 && spk_di > 0;   % a zero-size spike counts as no spike
if ~use_spike
    spk_di = 0;     % full nose cone, nothing cut off at the tip
end

%wetted area (in^2)
wa_spk_tip = use_spike * 2*pi*(spk_di/2)^2;   % zero when there is no spike
wa_spk = use_spike * pi*spk_di*spk_len;
wa_body = pi*diam*body_len;
wa_bt = pi*(diam/2 + aft_di/2)*sqrt(bt_len^2 + (diam/2 - aft_di/2)^2);

r = diam/2;
x = linspace(0,nc_len,1000);
theta = acos(1 - 2*x/nc_len);
y = (r/sqrt(pi))*sqrt(theta - sin(2*theta)/2);   % LD-Haack (Von Karman) nose cone
idx = 2*y >= spk_di;                             % nose cone truncated where spike attaches
x_cut = x(idx);
y_cut = y(idx);
dydx = gradient(y_cut,x_cut);
wa_nc = trapz(x_cut,2*pi*y_cut.*sqrt(1 + dydx.^2));

wa = wa_spk_tip + wa_spk +wa_nc+wa_body+wa_bt;

% Skin friction is calculated separately for two components, each treated as
% its own flat plate with its own length. The spike's boundary layer separates
% at the spike, so the main body's boundary layer starts fresh at the nose.
%   column 1 = spike (tip + cylinder), column 2 = main body (nose cone + body + boattail)
S_c = [wa_spk_tip + wa_spk, wa_nc + wa_body + wa_bt] * 0.0254^2;   % wetted area (m^2)
L_c = [spk_len, nc_len + body_len + bt_len] * 0.0254;              % plate length (m)
S_wet = sum(S_c);                                                  % total wetted area (m^2)

%surface roughness
k_rough = 1.2e-3;                       % roughness height (in)
k_rough = k_rough * 0.0254;             % in -> m

% ork time v air temp v air density v mach number (Re is calculated below, not read)
data_file = 'ork_time_temp_rho_mach_re.csv';   % in data/examples/
col_t   = 1;
col_T   = 2;
col_rho = 3;
col_M   = 4;


%Gas properties (dry air, calorically perfect)
gam = 1.4;           % ratio of specific heats
R_air = 287.05;      % J/(kg K)
Pr = 0.71;           % Prandtl number
r_rec = Pr^(1/3);    % turbulent recovery factor (~0.89), White, Viscous Fluid Flow

% Sutherland's viscosity law (only the RATIO mu_e/mu* is used)
mu_ref = 1.716e-5;   % Pa s
T_mu_ref = 273.15;   % K
S_suth = 110.4;      % K

% validity lims
Re_min_valid = 5e5;  % Prandtl-Schlichting fit is for turbulent flow, roughly 5e5 < Re < 1e9
Re_max_valid = 1e9;
M_max_valid = 4;     % reference-temperature method checked vs. Van Driest II well past M = 4;

%load open rocket
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % repo root
data_path = fullfile(root, 'data', 'examples', data_file);   % CSV lives in data/examples/
raw = readmatrix(data_path);
raw = raw(all(isfinite(raw), 2), :);   % drop OpenRocket '# Event' lines (read in as NaN rows)

t   = raw(:,col_t);
T   = (raw(:,col_T) - 32)*5/9 + 273.15;         % deg F -> K
rho = raw(:,col_rho) * 0.028349523125/0.0254^3; % oz/in^3 -> kg/m^3 (x 1729.99)
M   = raw(:,col_M);

%find apogee: last point before Mach starts rising again after peak Mach
[~, iMmax] = max(M);
i_apo = iMmax + find(diff(M(iMmax:end)) > 0, 1) - 1;
t = t(1:i_apo); rho = rho(1:i_apo); M = M(1:i_apo); T = T(1:i_apo);

% Airspeed from Mach (includes wind, consistent with OpenRocket's Re).
a = sqrt(gam*R_air*T);               % speed of sound (m/s)
V = M .* a;                          % airspeed (m/s)

% SKIN RFRITION COEFF: text is from chat
% Incompressible turbulent flat plate (Prandtl-Schlichting):
%   Cf_inc = 0.455 / (log10(Re_L))^2.58
% Source: Schlichting, Boundary-Layer Theory; White, Viscous Fluid Flow.
% Average Cf over a plate of length L, fully turbulent from x = 0.
%
% Compressibility: Eckert reference-temperature method
%   (Eckert, J. Aeronautical Sciences 22(8), 1955; White, Viscous Fluid Flow, Ch. 7)
%   The incompressible formula is evaluated with gas properties at a
%   reference temperature T* inside the boundary layer:
%     T_aw = T_e*(1 + r*(gam-1)/2*M^2)                 adiabatic-wall temperature
%     T*   = T_e + 0.5*(T_w - T_e) + 0.22*(T_aw - T_e)
%     Re*  = Re_e * (rho*/rho_e)*(mu_e/mu*) = Re_e * (T_e/T*)*(mu_e/mu*)
%     Cf*  = 0.455/(log10 Re*)^2.58
%     Cf   = Cf* * (rho*/rho_e) = Cf* * (T_e/T*)       (referenced to freestream q)
%   (pressure is constant across the boundary layer, so rho ~ 1/T)
% Assumptions: flat plate, zero pressure gradient, perfect gas, Sutherland
%   viscosity, the rocket body treated as a flat plate of length L (body
%   transverse curvature neglected; valid since boundary layer << body radius).
% Range: subsonic through supersonic; agrees with Van Driest II within a few
%   percent for adiabatic walls up to at least M ~ 4-5 (Hopkins & Inouye 1971).
%   At M -> 0 it reduces exactly to the incompressible formula.
%
% Transonic note: these flat-plate corrections are smooth through M = 1 (skin
% friction depends on M only through the temperature rise in the boundary
% layer). The real error near M = 1 comes from shocks on the nose/boattail
% shoulders and shock / boundary-layer interaction, which can locally
% thicken or separate the boundary layer, so results for 0.8 <= M <= 1.2
% are less reliable.

% Adiabatic wall: Tw = T_aw (insulated, thermally equilibrated skin), the
% standard assumption behind published supersonic skin-friction correlations.
% Real skin lags behind T_aw and stays cooler, which gives a slightly HIGHER Cf.
T_aw = T .* (1 + r_rec*(gam - 1)/2 .* M.^2);
Tw = T_aw;

T_star  = T + 0.5*(Tw - T) + 0.22*(T_aw - T);
mu_e    = mu_ref*(T/T_mu_ref).^1.5*(T_mu_ref + S_suth)./(T + S_suth);   % freestream viscosity (Sutherland)
mu_star =mu_ref*(T_star/T_mu_ref).^1.5*(T_mu_ref + S_suth)./(T_star + S_suth);

% Reynolds number for each component, Re = rho*V*L/mu, using its own length.
% Re, Re_star, Cf, Re_cut below are N x 2 matrices: one column per component.
Re = rho .* V ./ mu_e .* L_c;
Re_star = Re .* (T./T_star) .* (mu_e./mu_star);

% currently asumming no laminar to turblenet transitions but theretically
% flow is laminar on nc
Cf_star = 0.455 ./ (log10(Re_star)).^2.58;
Cf_smooth = Cf_star .* (T./T_star);

% Surface roughness: cutoff Reynolds number (Raymer, Aircraft Design, eqs.
% 12.28-12.29, from USAF DATCOM; same approach as OpenRocket). Above Re_cut
% the roughness elements stick out of the viscous sublayer and Cf stops
% falling with Re, so Cf is evaluated at Re_cut instead of the flight Re.
%   subsonic:              Re_cut = 38.21*(L/k)^1.053
%   transonic/supersonic:  Re_cut = 44.62*(L/k)^1.053*M^1.16
% The larger of the two is used, which switches smoothly at M ~ 0.875 where
% they are equal. The rough Cf uses Raymer's compressibility factor, which
% matches the Eckert smooth result within ~2% over this flight.
% Cf = max(smooth, rough): the rough value only governs when Re > Re_cut.
Re_cut = max(38.21*(L_c/k_rough).^1.053, 44.62*(L_c/k_rough).^1.053 .* M.^1.16);
Cf_rough = 0.455 ./ (log10(Re_cut)).^2.58 ./ (1 + 0.144*M.^2).^0.65;
Cf = max(Cf_smooth, Cf_rough);

% Validity check per component (no extrapolation). Missing/NaN values fail
% these comparisons automatically.
valid_c = Re_star >= Re_min_valid & Re_star <= Re_max_valid & Re_cut >= Re_min_valid;
% A time step is used only if the data is good and the MAIN BODY is in range.
use = rho > 0 & M > 0 & M <= M_max_valid & valid_c(:,2);
if ~all(use)
    warning('%d points with bad data or main body outside the valid range were excluded.', nnz(~use));
end
% The 8 in spike is too short for the turbulent correlation below about
% Mach 1.05: its roughness cutoff Re_cut = 38.21*(L/k)^1.053 ~ 4e5 is under
% the 5e5 limit. Its friction is left OUT at those points rather than
% extrapolated. Above Mach ~1.05 (so the whole M > 1.1 range) it is included.
spike_out = use_spike & use & ~valid_c(:,1);
Cf(~use, :) = NaN;
Cf(spike_out, 1) = 0;

% dynamic pressure eq
q = 0.5 * rho .* V.^2;           % Pa
%skin drag eq, per component then total: D = q * sum(Cf_i * S_i)
D_c = q .* Cf .* S_c;            % N, column 1 = spike, column 2 = main body
D_f = sum(D_c, 2);               % N

%Results: drag impulse and energy loss for each Mach range. Drag is zeroed
% outside the range rather than dropping those points, so a range the rocket
% passes through twice (up and down, e.g. 0-0.9) adds both passes without
% bridging the gap between them.
% Energy lost: work = force * distance, and distance through the air
% ds = V dt, so E = integral(D_f * V dt). V is the airspeed from Mach.
I_sum = 0;  E_sum = 0;   % running total over all ranges
for k = 1:size(M_ranges, 1)
    M_min = M_ranges(k,1);
    M_max = M_ranges(k,2);
    in_range = use & M >= M_min & M <= M_max;

    D_range = D_f;   D_range(~in_range) = 0;
    I_range = trapz(t, D_range);            % N s
    E_range = trapz(t, D_range .* V);       % J

    fprintf('Mach %.2f to %.2f: drag impulse = %.1f N s, energy loss = %.0f J\n', ...
        M_min, min(M_max, max(M)), I_range, E_range);
    I_sum = I_sum + I_range;
    E_sum = E_sum + E_range;
end
fprintf('Total of these ranges: drag impulse = %.1f N s, energy loss = %.0f J\n', I_sum, E_sum);
