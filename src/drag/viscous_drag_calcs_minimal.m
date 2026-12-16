clear; clc; close all;

%skin-friction drag on blunt spike rocket, no fins

%Mach ranges [M_min M_max], Inf = up to max Mach
M_ranges = [0    0.9;
            0.9  1.1;
            1.1  Inf];

%Mach number to output skin-friction Cd at
M_cd = 1.1;

use_spike = true;

%inputs (in)
spk_len = 0;
spk_di = 0;
nc_len = 40;
body_len = 160;
bt_len = 12;
aft_di = 5.24;
diam = 8.4;

use_spike = use_spike && spk_len > 0 && spk_di > 0;
if ~use_spike
    spk_di = 0;
end

%wetted area (in^2)
wa_spk_tip = use_spike * 2*pi*(spk_di/2)^2;
wa_spk = use_spike * pi*spk_di*spk_len;
wa_body = pi*diam*body_len;
wa_bt = pi*(diam/2 + aft_di/2)*sqrt(bt_len^2 + (diam/2 - aft_di/2)^2);

r = diam/2;
x = linspace(0,nc_len,1000);
theta = acos(1 - 2*x/nc_len);
y = (r/sqrt(pi))*sqrt(theta - sin(2*theta)/2);   % LD-Haack nose cone
idx = 2*y >= spk_di;
x_cut = x(idx);
y_cut = y(idx);
dydx = gradient(y_cut,x_cut);
wa_nc = trapz(x_cut,2*pi*y_cut.*sqrt(1 + dydx.^2));

wa = wa_spk_tip + wa_spk +wa_nc+wa_body+wa_bt;

%components: column 1 = spike, column 2 = main body
S_c = [wa_spk_tip + wa_spk, wa_nc + wa_body + wa_bt] * 0.0254^2;   % m^2
L_c = [spk_len, nc_len + body_len + bt_len] * 0.0254;              % m
S_wet = sum(S_c);

%surface roughness
%spike = machined aluminum (Ra ~1.6 um = 63 uin), main body = 1.2e-3 in
k_rough = [63e-6, 1.2e-3] * 0.0254;   % in -> m, [spike, main body]

%open rocket file: time, temp (F), density (oz/in^3), Mach
data_file = 'ork_time_temp_rho_mach.csv';   % in data/examples/
col_t   = 1;
col_T   = 2;
col_rho = 3;
col_M   = 4;

%gas properties
gam = 1.4;
R_air = 287.05;
Pr = 0.71;
r_rec = Pr^(1/3);

%Sutherland
mu_ref = 1.716e-5;
T_mu_ref = 273.15;
S_suth = 110.4;

%validity lims
Re_min_valid = 5e5;
Re_max_valid = 1e9;
M_max_valid = 4;

%load open rocket
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % repo root
data_path = fullfile(root, 'data', 'examples', data_file);
raw = readmatrix(data_path);
raw = raw(all(isfinite(raw), 2), :);

t   = raw(:,col_t);
T   = (raw(:,col_T) - 32)*5/9 + 273.15;         % K
rho = raw(:,col_rho) * 0.028349523125/0.0254^3; % kg/m^3
M   = raw(:,col_M);

%apogee
[~, iMmax] = max(M);
i_apo = iMmax + find(diff(M(iMmax:end)) > 0, 1) - 1;
t = t(1:i_apo); rho = rho(1:i_apo); M = M(1:i_apo); T = T(1:i_apo);

%airspeed
a = sqrt(gam*R_air*T);
V = M .* a;

%skin friction coeff (Eckert reference temp, adiabatic wall, fully turbulent)
T_aw = T .* (1 + r_rec*(gam - 1)/2 .* M.^2);
Tw = T_aw;

T_star  = T + 0.5*(Tw - T) + 0.22*(T_aw - T);
mu_e    = mu_ref*(T/T_mu_ref).^1.5*(T_mu_ref + S_suth)./(T + S_suth);
mu_star =mu_ref*(T_star/T_mu_ref).^1.5*(T_mu_ref + S_suth)./(T_star + S_suth);

Re = rho .* V ./ mu_e .* L_c;
Re_star = Re .* (T./T_star) .* (mu_e./mu_star);

Cf_star = 0.455 ./ (log10(Re_star)).^2.58;
Cf_smooth = Cf_star .* (T./T_star);

%roughness cutoff Re (Raymer)
Re_cut = max(38.21*(L_c./k_rough).^1.053, 44.62*(L_c./k_rough).^1.053 .* M.^1.16);
Cf_rough = 0.455 ./ (log10(Re_cut)).^2.58 ./ (1 + 0.144*M.^2).^0.65;
Cf = max(Cf_smooth, Cf_rough);

%validity checks
valid_c = Re_star >= Re_min_valid & Re_star <= Re_max_valid & Re_cut >= Re_min_valid;
use = rho > 0 & M > 0 & M <= M_max_valid & valid_c(:,2);
if ~all(use)
    warning('%d points with bad data or main body outside the valid range were excluded.', nnz(~use));
end
spike_out = use_spike & use & ~valid_c(:,1);
Cf(~use, :) = NaN;
Cf(spike_out, 1) = 0;

%drag
q = 0.5 * rho .* V.^2;           % Pa
D_c = q .* Cf .* S_c;            % N
D_f = sum(D_c, 2);               % N

%skin-friction Cd, ref area = body cross-section
A_ref = pi*(diam*0.0254)^2/4;    % m^2
Cd_f = sum(Cf .* S_c, 2) / A_ref;

%results
I_sum = 0;  E_sum = 0;
for k = 1:size(M_ranges, 1)
    M_min = M_ranges(k,1);
    M_max = M_ranges(k,2);
    in_range = use & M > M_min & M <= M_max;   % > so shared edges aren't counted twice

    D_range = D_f;   D_range(~in_range) = 0;
    I_range = trapz(t, D_range);            % N s
    E_range = trapz(t, D_range .* V);       % J

    fprintf('Mach %.2f to %.2f: drag impulse = %.1f N s, energy loss = %.0f J\n', ...
        M_min, min(M_max, max(M)), I_range, E_range);
    I_sum = I_sum + I_range;
    E_sum = E_sum + E_range;
end
fprintf('Total of these ranges: drag impulse = %.1f N s, energy loss = %.0f J\n', I_sum, E_sum);

%Cd at M_cd, on the way up (to max Mach) and the way down (to apogee)
if M_cd > max(M)
    fprintf('Mach %.2f is above max Mach (%.2f), no Cd output\n', M_cd, max(M));
else
    [M_up, i_up] = unique(M(1:iMmax));     % unique: OpenRocket rounds Mach
    [M_dn, i_dn] = unique(M(iMmax:end));
    Cd_up = Cd_f(1:iMmax);
    Cd_dn = Cd_f(iMmax:end);
    fprintf('Skin-friction Cd at Mach %.2f: %.4f accelerating, %.4f decelerating\n', M_cd, ...
        interp1(M_up, Cd_up(i_up), M_cd), interp1(M_dn, Cd_dn(i_dn), M_cd));
end
