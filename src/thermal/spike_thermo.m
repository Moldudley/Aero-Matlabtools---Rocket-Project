%% SPIKE_THERMO  Aerodynamic heating of the 7075 blunt aerospike
% Copy of tip_thermo.m for the blunt spike: a cylinder with a hemispherical
% tip sticking out ahead of the nose cone (same geometry as viscousdragclacs.m).
%
% Reads an OpenRocket flight-data CSV export and computes:
%   1. Hemisphere tip  - stagnation-point heating (Sutton-Graves), driven by
%                        the stagnation temperature T0
%   2. Spike shaft     - turbulent heating along the cylinder, from the same
%                        Eckert reference-temperature skin friction as
%                        viscousdragclacs.m, turned into heating with the
%                        Reynolds analogy, driven by the recovery temperature T_aw
%   3. Net heat into the spike
%   4. Temperatures (tip region and shaft), no radiation/conduction losses.
%      Heating is q = h*(T_air - T_metal), so the spike also COOLS once it is
%      hotter than the air (after the rocket slows down).
%   5. ANSYS convection tables (film coefficient + ambient temperature vs
%      time), one for the tip face and one for the shaft
%
% Why not one lumped temperature for the whole spike: heat only diffuses
% about sqrt(alpha*t) ~ 1 in along aluminum in a ~15 s burn, so a 9 in rod
% does NOT heat evenly. Averaging the heat over the whole spike mass would
% badly UNDER-predict the tip temperature. Instead:
%   - tip region = hemisphere + the length of shaft heat has diffused into
%   - shaft      = thin rod heated over its side (radially uniform, since
%                  r^2/alpha ~ 2 s), temperature independent of its length
%
% OpenRocket export columns (any order/unit if "Include field descriptions"
% is checked): Time, Altitude, Total velocity, Air temperature, Air pressure,
% Air density, Speed of sound, Mach number. Headerless files are matched by
% column count using `layouts` below.

clear; clc; close all;

%% ======================= USER INPUTS =======================
csvFile = 'ork_time_temp_rho_mach.csv';    % OpenRocket export: time, air temp, air density, Mach

% --- Headerless-export layouts (by number of columns); '' = ignore column ---
layouts = {
    8, {'time','alt','vel','temp','pres','rho','a','mach'}
    5, {'time','temp','rho','mach',''}            % ork_time_temp_rho_mach_re.csv: Re column ignored
    4, {'time','temp','rho','mach'}               % ork_time_temp_rho_mach.csv (same order as viscousdragclacs.m)
};
% --- Units used when the file has no header (OpenRocket imperial defaults) ---
defUnits = struct('time','s','alt','ft','vel','ft/s','temp','F','pres','mbar', ...
                  'rho','oz/in3','a','ft/s','mach','');

% --- Spike geometry (in): hemisphere tip + cylinder, as in viscousdragclacs.m ---
spk_len = 9;               % exposed cylinder length ahead of the nose cone
spk_di  = 0.8;            % spike diameter (hemisphere tip radius = spk_di/2)

% --- Material: aluminum 7075-T6 ---
rho_al  = 2810;            % density, kg/m^3
cp_al   = 960;             % specific heat, J/kg-K
k_al    = 130;             % thermal conductivity, W/m-K
Tmelt_K = 750;             % solidus (start of melting), K  (~477 C)

% --- Heating model ---
kSG      = 1.7415e-4;      % Sutton-Graves constant for air, kg^0.5/m  (q = k*sqrt(rho/Rn)*V^3, W/m^2)
useAirspeed = true;        % true: V = Mach * speed of sound (air-relative); false: OpenRocket total velocity
cp_air   = 1005;           % J/kg-K
Pr       = 0.71;           % Prandtl number
Re_floor = 5e5;            % turbulent Cf is held at its Re = 5e5 value below this (still > laminar -> conservative)

% --- ANSYS output ---
ansysDt   = 0.05;          % resample step for ANSYS tables, s ([] = keep raw OpenRocket time steps)
ansysTEnd = [];            % stop the tables at this time, s ([] = apogee)
writeFluxTables = false;   % also write the old cold-wall heat-flux tables

%% ======================= READ FLIGHT DATA =======================
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % repo root
if ~isfile(csvFile), csvFile = fullfile(root, 'data', 'examples', csvFile); end
scriptDir = fullfile(root, 'results');   % output folder
if ~isfolder(scriptDir), mkdir(scriptDir); end
[d, u] = readOpenRocket(csvFile, layouts, defUnits);
fld = @(f) isfield(d,f);

t = d.time(:);
if fld('alt'),  alt = toSI(d.alt,  u.alt);   end
if fld('vel'),  Vtot = toSI(d.vel, u.vel);   end
if fld('temp'), Tinf = toSI(d.temp, u.temp); end
if fld('pres'), pinf = toSI(d.pres, u.pres); end
if fld('rho'),  rho  = toSI(d.rho,  u.rho);  end
if fld('a'),    a    = toSI(d.a,    u.a);    end
if fld('mach'), M    = d.mach(:);            end

gam = 1.4;  Rgas = 287.05;
if ~exist('Tinf','var')
    if exist('a','var'),        Tinf = a.^2/(gam*Rgas);
    elseif exist('alt','var'),  [Tinf,~,~] = isa1976(alt);
    else,                       Tinf = nan(size(t));
    end
end
if ~exist('rho','var')
    if exist('pinf','var') && all(isfinite(Tinf)), rho = pinf./(Rgas*Tinf);
    elseif exist('alt','var'),  [~,~,rho] = isa1976(alt);
    else, error('Need air density, pressure+temperature, or altitude.');
    end
end
if ~exist('a','var') && all(isfinite(Tinf)), a = sqrt(gam*Rgas*Tinf); end
if ~exist('M','var')
    if exist('a','var') && exist('Vtot','var'), M = Vtot./a;
    else, error('Need Mach number, or total velocity plus speed of sound/temperature.'); end
end
if useAirspeed && exist('a','var')
    V = M.*a;
elseif exist('Vtot','var')
    V = abs(Vtot);
else
    error('No velocity available.');
end
if ~all(isfinite(Tinf))
    error('Shaft heating needs air temperature (or speed of sound / altitude) in the export.');
end

% apogee: max altitude, or (no altitude column) the last point before Mach
% starts rising again after peak Mach, same as viscousdragclacs.m
[~, iMmax] = max(M);
if exist('alt','var')
    [~, iApo] = max(alt);
else
    iApo = iMmax + find(diff(M(iMmax:end)) > 0, 1) - 1;
    if isempty(iApo), iApo = numel(t); end
end

%% ======================= GEOMETRY =======================
in = 0.0254;
L   = spk_len*in;                    % cylinder length, m
Rn  = spk_di/2*in;                   % tip / shaft radius, m
A_hemi  = 2*pi*Rn^2;                 % hemisphere tip area
A_shaft = 2*pi*Rn*L;                 % cylinder side area
V_hemi  = 2/3*pi*Rn^3;
V_shaft = pi*Rn^2*L;
m_spike = rho_al*(V_hemi + V_shaft);
alpha   = k_al/(rho_al*cp_al);       % thermal diffusivity, m^2/s

%% ======================= HEATING =======================
% Both surfaces are treated as convection:  q = h * (T_drive - T_wall)
%   tip  : h_s  from Sutton-Graves, driven by the stagnation temperature T0
%   shaft: h_sh from Eckert Cf + Reynolds analogy, driven by the recovery temperature T_aw
% Heat flows IN while the air is hotter than the metal and OUT (the metal
% cools) once the metal is hotter than the air.
% Sutton-Graves q = k*sqrt(rho/Rn)*V^3 is rewritten as k*sqrt(rho/Rn)*V * 2*cp*(T0 - Tw).
% That is identical to the usual form when Tw = T_inf, because cp*(T0 - T_inf) = V^2/2.
Tinit = Tinf(1);                     % spike starts at launch air temperature

% 1. hemisphere tip: stagnation point
T0     = Tinf.*(1 + (gam-1)/2*M.^2);                 % stagnation temperature, K
h_s    = 2*kSG*cp_air*sqrt(rho/Rn).*V;               % W/m^2-K
q_s_cw = kSG*sqrt(rho/Rn).*V.^3;                     % classic cold-wall Sutton-Graves, W/m^2

% 2. shaft: Eckert reference-temperature Cf (as viscousdragclacs.m) + Reynolds analogy
mu  = @(T) 1.716e-5*(T/273.15).^1.5*(273.15 + 110.4)./(T + 110.4);   % Sutherland
T_aw   = Tinf.*(1 + Pr^(1/3)*(gam-1)/2*M.^2);        % turbulent recovery temperature
T_star = Tinf + 0.5*(Tinit - Tinf) + 0.22*(T_aw - Tinf);
Re     = rho.*V.*L./mu(Tinf);
Re_star = max(Re.*(Tinf./T_star).*(mu(Tinf)./mu(T_star)), Re_floor);
Cf     = 0.455./log10(Re_star).^2.58 .* (Tinf./T_star);
Ch     = Cf/2 * Pr^(-2/3);                           % Stanton number (Reynolds analogy)
h_sh   = Ch.*rho.*V.*cp_air;                         % W/m^2-K, length-averaged over the shaft

% 3. step through the flight (no re-radiation, no conduction into the nose cone)
%   shaft      : thin rod heated over its side, dT/dt = 2*q/(Rn*rho*cp)
%   tip region : hemisphere + the length of shaft heat has diffused into, ell = sqrt(alpha*t).
%                Shaft metal joining the region as ell grows brings the shaft's temperature with it.
n   = numel(t);
ell = min(L, sqrt(alpha*t));
T_tipreg = Tinit*ones(n,1);  T_shaft = Tinit*ones(n,1);
q_s = zeros(n,1);  q_sh = zeros(n,1);                % actual heat flux into the metal, W/m^2
Q_tip = zeros(n,1);  Q_shaft = zeros(n,1);           % net heat in, J
E_reg = 0;                                           % heat stored in tip region above Tinit, J
for i = 1:n
    q_s(i)  = h_s(i) *(T0(i)   - T_tipreg(i));
    q_sh(i) = h_sh(i)*(T_aw(i) - T_shaft(i));
    if i == n, break; end
    dt = t(i+1) - t(i);
    q_reg_side = h_sh(i)*(T_aw(i) - T_tipreg(i));    % shaft-side flux on the (hotter) tip region
    E_reg = E_reg + (A_hemi*q_s(i) + 2*pi*Rn*ell(i)*q_reg_side)*dt ...
                  + rho_al*cp_al*pi*Rn^2*(ell(i+1) - ell(i))*(T_shaft(i) - Tinit);
    T_tipreg(i+1) = Tinit + E_reg/(rho_al*cp_al*(V_hemi + pi*Rn^2*ell(i+1)));
    T_shaft(i+1)  = T_shaft(i) + 2*q_sh(i)*dt/(Rn*rho_al*cp_al);
    Q_tip(i+1)    = Q_tip(i)   + A_hemi*q_s(i)*dt;
    Q_shaft(i+1)  = Q_shaft(i) + A_shaft*q_sh(i)*dt;
end
Q_total = Q_tip + Q_shaft;
T_avg   = Tinit + Q_total/(m_spike*cp_al);           % whole-spike average (for reference only)

k = 1:iApo;                                          % launch to apogee
[qCwMax, iCw]  = max(q_s_cw(k));
[qMax, iMax]   = max(q_s(k));
[qShMax, iSh]  = max(q_sh(k));
[TtipMax, iT]  = max(T_tipreg(k));
[TshMax, iTs]  = max(T_shaft(k));
[QMax, iQ]     = max(Q_total(k));

%% ======================= REPORT =======================
[~, base, ext] = fileparts(csvFile);
fprintf('==== Blunt aerospike (7075) - aerodynamic heating ====\n');
fprintf('File: %s  (%d rows, apogee at %.2f s)\n', [base ext], numel(t), t(iApo));
fprintf('Spike: %.2f in cylinder, %.3f in dia, hemispherical tip R_n = %.3f in, mass %.1f g\n', ...
        spk_len, spk_di, spk_di/2, m_spike*1e3);
fprintf('Max Mach                    : %.3f  at t = %.2f s\n', M(iMmax), t(iMmax));
fprintf('\n-- Hemisphere tip (stagnation point) --\n');
fprintf('Max heat transfer coeff h   : %.0f W/m^2-K\n', max(h_s(k)));
fprintf('Max heat flux, cold wall    : %.2f W/cm^2  at t = %.2f s  (classic Sutton-Graves)\n', qCwMax/1e4, t(iCw));
fprintf('Max heat flux, actual       : %.2f W/cm^2  at t = %.2f s  (wall warming included)\n', qMax/1e4, t(iMax));
fprintf('Net heat into hemisphere    : %.0f J at apogee\n', Q_tip(iApo));
fprintf('\n-- Shaft (turbulent) --\n');
fprintf('Max heat transfer coeff h   : %.0f W/m^2-K\n', max(h_sh(k)));
fprintf('Max heat flux, actual       : %.2f W/cm^2  at t = %.2f s\n', qShMax/1e4, t(iSh));
fprintf('Net heat into shaft         : %.0f J at apogee\n', Q_shaft(iApo));
fprintf('\n-- Temperatures (no radiation or conduction losses) --\n');
fprintf('Start temperature           : %.1f K (%.1f C)\n', Tinit, Tinit-273.15);
fprintf('Max stagnation temp T0      : %.1f K (%.1f C)   <- tip cannot exceed this\n', max(T0(k)), max(T0(k))-273.15);
fprintf('Max recovery temp T_aw      : %.1f K (%.1f C)   <- shaft cannot exceed this\n', max(T_aw(k)), max(T_aw(k))-273.15);
fprintf('Tip region (hemi + %.2f in) : %.1f K (%.1f C) at t = %.2f s\n', ell(iT)/in, TtipMax, TtipMax-273.15, t(iT));
fprintf('Shaft                       : %.1f K (%.1f C) at t = %.2f s\n', TshMax, TshMax-273.15, t(iTs));
fprintf('Whole-spike average         : %.1f K (%.1f C) at t = %.2f s (reference only)\n', ...
        T_avg(iQ), T_avg(iQ)-273.15, t(iQ));
fprintf('Peak heat stored in spike   : %.0f J at t = %.2f s (conducts toward the nose-cone joint)\n', QMax, t(iQ));
fprintf('Melt margin (tip, solidus)  : %.1f K\n', Tmelt_K - TtipMax);

%% ======================= ANSYS TABLES =======================
% Convection loads (recommended): in Transient Thermal add a Convection load,
% set Film Coefficient and Ambient Temperature to Tabular (time), and paste:
%   *_tip_convection.csv   -> hemisphere face   (h_s,  T0)
%   *_shaft_convection.csv -> cylinder side face (h_sh, T_aw)
% Initial temperature = start temperature printed above.
% Optional cold-wall heat-flux tables (writeFluxTables = true) are the old,
% more conservative input that never lets the spike cool.
if isempty(ansysTEnd), ansysTEnd = t(iApo); end
[tu, iu] = unique(t);
if isempty(ansysDt), tA = tu(tu <= ansysTEnd); else, tA = (0:ansysDt:ansysTEnd)'; end
rs = @(y) interp1(tu, y(iu), tA, 'linear', 'extrap');
outTipC   = fullfile(scriptDir, [base '_spike_tip_convection.csv']);
outShaftC = fullfile(scriptDir, [base '_spike_shaft_convection.csv']);
writeConv(outTipC,   tA, rs(h_s),  rs(T0)   - 273.15);
writeConv(outShaftC, tA, rs(h_sh), rs(T_aw) - 273.15);
fprintf('\nANSYS convection tables (%d rows, 0 to %.2f s, start temp %.1f C):\n  %s\n  %s\n', ...
        numel(tA), ansysTEnd, Tinit-273.15, outTipC, outShaftC);
if writeFluxTables
    outTip   = fullfile(scriptDir, [base '_spike_tip_heatflux.csv']);
    outShaft = fullfile(scriptDir, [base '_spike_shaft_heatflux.csv']);
    writeTable(outTip,   tA, max(rs(q_s_cw), 0));
    writeTable(outShaft, tA, max(rs(h_sh.*(T_aw - Tinit)), 0));
    fprintf('Cold-wall heat-flux tables:\n  %s\n  %s\n', outTip, outShaft);
end

%% ======================= PLOTS =======================
figure('Name','Spike heating','Color','w');
tiledlayout(2,2,'TileSpacing','compact');
nexttile; plot(t(k), q_s(k)/1e4, t(k), q_sh(k)/1e4, 'LineWidth',1.2); hold on;
plot(t(k), q_s_cw(k)/1e4, ':'); yline(0,'k-');
xlabel('t (s)'); ylabel('q (W/cm^2)'); title('Heat flux (negative = cooling)'); grid on;
legend('hemisphere tip','shaft (average)','tip, cold-wall S-G','Location','best');
nexttile; plot(t(k), Q_tip(k), t(k), Q_shaft(k), t(k), Q_total(k), 'LineWidth',1.2);
xlabel('t (s)'); ylabel('Q (J)'); title('Net heat stored in spike'); grid on;
legend('tip','shaft','total','Location','best');
nexttile; plot(t(k), T_tipreg(k)-273.15, t(k), T_shaft(k)-273.15, 'LineWidth',1.2); hold on;
plot(t(k), T0(k)-273.15, '--', t(k), T_aw(k)-273.15, ':');
xlabel('t (s)'); ylabel('T (C)'); title('Temperature'); grid on;
legend('tip region','shaft','T_0 (tip ceiling)','T_{aw} (shaft ceiling)','Location','best');
nexttile; plot(t(k), M(k),'LineWidth',1.2); xlabel('t (s)'); ylabel('Mach'); grid on;
if exist('alt','var'), yyaxis right; plot(t(k), alt(k)/0.3048); ylabel('Altitude (ft)'); end
title('Flight');

% stagnation temperature (tip ceiling) vs tip-region temperature
figure('Name','Tip temperature vs stagnation temperature','Color','w');
plot(t(k), T0(k)-273.15, 'Color',[0.93 0.49 0.13], 'LineWidth',1.5); hold on;
plot(t(k), T_tipreg(k)-273.15, 'Color',[0.00 0.45 0.74], 'LineWidth',1.5);
xlabel('t (s)'); ylabel('Temperature (C)'); grid on;
title('Spike tip temperature');
legend('Stagnation temperature T_0', 'Tip region', 'Location','best');

%% ======================= FUNCTIONS =======================
function writeTable(file, tA, qA)
    fid = fopen(file, 'w');
    fprintf(fid, 'Time [s],Heat Flux [W/m^2]\n');
    fprintf(fid, '%.4f,%.6g\n', [tA qA]');
    fclose(fid);
end

function [d, u] = readOpenRocket(file, layouts, defUnits)
% Read numeric data, skipping OpenRocket '#' comment/event lines.
    raw = readmatrix(file, 'CommentStyle', '#', 'FileType', 'text');
    raw = raw(all(isfinite(raw(:,1)),2), :);
    nCol = size(raw, 2);
    % look for a "# Time (s),..." field-description line
    names = {}; units = {};
    txt = splitlines(fileread(file));
    for k = 1:min(numel(txt), 50)
        ln = strtrim(txt{k});
        if startsWith(ln,'#') && contains(lower(ln),'time') && contains(ln,',')
            parts = strsplit(strtrim(ln(2:end)), ',');
            if numel(parts) == nCol
                for p = 1:nCol
                    tok = regexp(parts{p}, '^\s*(.*?)\s*\((.*)\)\s*$', 'tokens', 'once');
                    if isempty(tok), tok = {strtrim(parts{p}), ''}; end
                    names{p} = mapName(tok{1}); units{p} = tok{2}; %#ok<AGROW>
                end
                break
            end
        end
    end
    if isempty(names)
        row = find([layouts{:,1}] == nCol, 1);
        if isempty(row), error('No layout defined for %d columns - add one to "layouts".', nCol); end
        names = layouts{row,2};
        units = cell(size(names));
        for p = 1:nCol
            if ~isempty(names{p}), units{p} = defUnits.(names{p}); end
        end
    end
    d = struct(); u = struct();
    for p = 1:nCol
        if isempty(names{p}), continue; end
        d.(names{p}) = raw(:,p); u.(names{p}) = units{p};
    end
    if ~isfield(d,'time'), error('No time column found.'); end
end

function f = mapName(s)
    s = lower(s);
    keys = {'time','time'; 'altitude','alt'; 'total velocity','vel'; 'air temperature','temp';
            'air pressure','pres'; 'air density','rho'; 'speed of sound','a'; 'mach','mach'};
    f = '';
    for k = 1:size(keys,1)
        if contains(s, keys{k,1}), f = keys{k,2}; return; end
    end
end

function x = toSI(x, unit)
    x = x(:);
    switch lower(strrep(strrep(unit,' ',''),'³','3'))
        case {'','s','m','m/s','k','pa','kg/m3'}               % already SI
        case 'ft',      x = x*0.3048;
        case 'in',      x = x*0.0254;
        case 'km',      x = x*1000;
        case 'mi',      x = x*1609.344;
        case 'ft/s',    x = x*0.3048;
        case 'mph',     x = x*0.44704;
        case 'km/h',    x = x/3.6;
        case 'kt',      x = x*0.514444;
        case {'°f','f'},x = (x-32)*5/9 + 273.15;
        case {'°c','c'},x = x + 273.15;
        case 'mbar',    x = x*100;
        case 'bar',     x = x*1e5;
        case 'kpa',     x = x*1e3;
        case 'atm',     x = x*101325;
        case 'psi',     x = x*6894.757;
        case 'inhg',    x = x*3386.389;
        case 'mmhg',    x = x*133.3224;
        case 'oz/in3',  x = x*1729.994;
        case 'lb/in3',  x = x*27679.90;
        case 'lb/ft3',  x = x*16.01846;
        case 'g/cm3',   x = x*1000;
        case 'slug/ft3',x = x*515.3788;
        otherwise, error('Unknown unit "%s" - add it to toSI().', unit);
    end
end

function [T, p, rho] = isa1976(h)
% Standard atmosphere, 0-20 km (geometric ~ geopotential at these heights).
    T = 288.15 - 0.0065*min(h,11000);
    p = 101325*(T/288.15).^5.2559;
    hi = h > 11000;
    p(hi) = 22632*exp(-9.80665*(h(hi)-11000)/(287.05*216.65));
    rho = p./(287.05*T);
end

function writeConv(file, tA, h, Tamb)
    fid = fopen(file, 'w');
    fprintf(fid, 'Time [s],Film Coefficient [W/m^2-C],Ambient Temperature [C]\n');
    fprintf(fid, '%.4f,%.6g,%.4f\n', [tA h Tamb]');
    fclose(fid);
end
