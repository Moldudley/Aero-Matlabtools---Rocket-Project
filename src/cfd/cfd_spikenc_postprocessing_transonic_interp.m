% cfd_spikenc_postprocessing_transonic_interp.m
% Computes drag force over a flight using CFD-derived Cd(Mach) data and
% an OpenRocket (.ork) simulation export containing time, velocity,
% air density, and Mach number.
%
% This is the "no excluded timesteps" version of cfd_spikenc_postprocessing.m:
% the transonic gap is bridged with a straight line instead of being dropped.
%
% Workflow:
%   1. Load CFD results from one file: one Cd value per Mach number you
%      simulated, subsonic (Mach <= 1) and supersonic (Mach > 1) together.
%   2. Load the .ork export (time, velocity, air density, Mach).
%   3. Subsonic: fit OpenRocket's subsonic pressure-drag relationship to
%      the subsonic CFD points and evaluate it over Mach 0-0.9.
%      Supersonic: interpolate the supersonic CFD points (pchip) from
%      Mach 1.1 up to the highest CFD Mach.
%      Transonic (0.9 to 1.1): linearly interpolate between the subsonic
%      fit's Cd at Mach 0.9 and the supersonic Cd at Mach 1.1. This is an
%      ESTIMATE, not CFD data, and it cannot capture the drag peak that
%      usually sits near Mach 1, so it likely underestimates drag there.
%   4. Drag(t) = Cd(t) * 0.5 * rho(t) * v(t)^2 * A_ref, for every timestep
%      from Mach 0 up to the highest CFD Mach (only timesteps above the CFD
%      data, or after apogee when ascent_only is on, are excluded).

clear; clc;

%% ~~~~~~ USER INPUT ~~~~~~

% CFD results: two columns, Mach and Cd, one row per simulated point (no
% header). Include at least 2 subsonic points (Mach <= 1) and at least 2
% supersonic points (Mach > 1) in the same file.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));   % repo root
data_dir = fullfile(root, "data", "examples");
out_dir  = fullfile(root, "results");
if ~isfolder(out_dir), mkdir(out_dir); end
cfd_file = fullfile(data_dir, "cfd_results_0.csv");

% OpenRocket export: columns are time [s], total velocity [ft/s],
% air density [oz/in^3], Mach (no header) — converted to SI below
ork_file = fullfile(data_dir, "ork_time_vel_rho_mach.csv");

% Reference area used to convert Cd into a drag force [m^2].
% Set this to whatever area your CFD Cd values were normalized against
% (usually the rocket's max cross-sectional area).
in_to_m = 0.0254;
rocket_diam = 8 * in_to_m;       % rocket diameter [m]
A_ref = pi * (rocket_diam/2)^2;    % max cross-sectional area [m^2]

%% ~~~~~~ SETTINGS ~~~~~~

sub_mach_max   = 0.9;              % subsonic fit is used up to this Mach
super_mach_min = 1.1;              % supersonic interpolation starts here
sub_mach_step  = 0.05;             % Mach spacing of the subsonic output table
ascent_only    = true;             % true = ignore everything after apogee

%% ~~~~~~ LOAD DATA ~~~~~~

cfd_data = readmatrix(cfd_file);
cfd_mach = cfd_data(:,1);
cfd_cd   = cfd_data(:,2);

% interp1 requires strictly increasing x — sort in case CFD runs weren't
% simulated in Mach order
[cfd_mach, sort_idx] = sort(cfd_mach);
cfd_cd = cfd_cd(sort_idx);

% drop duplicate Mach points (interp1 errors on repeated x values) —
% keeps the last Cd entered for any repeated Mach
[cfd_mach, unique_idx] = unique(cfd_mach, 'last');
cfd_cd = cfd_cd(unique_idx);

% split into subsonic points (for the OpenRocket fit) and supersonic
% points (for interpolation)
is_sub    = cfd_mach <= 1;
sub_mach  = cfd_mach(is_sub);
sub_cd    = cfd_cd(is_sub);
sup_mach  = cfd_mach(~is_sub);
sup_cd    = cfd_cd(~is_sub);

if numel(sub_mach) < 2
    error('Need at least 2 distinct subsonic CFD points (Mach <= 1) — got %d.', numel(sub_mach));
end
if numel(sup_mach) < 2
    error('Need at least 2 distinct supersonic CFD points (Mach > 1) — got %d.', numel(sup_mach));
end

ork_data = readmatrix(ork_file);
time     = ork_data(:,1);
velocity = ork_data(:,2);
rho      = ork_data(:,3);
mach     = ork_data(:,4);

% convert the OpenRocket export from its units to SI so the drag force
% comes out in N and the energy in J
ft_to_m       = 0.3048;
oz_to_kg      = 0.028349523125;
in3_to_m3     = 0.0254^3;
velocity = velocity * ft_to_m;                 % ft/s -> m/s
rho      = rho * oz_to_kg / in3_to_m3;         % oz/in^3 -> kg/m^3

%% ~~~~~~ SUBSONIC PRESSURE Cd (OpenRocket relationship, Mach 0-0.9) ~~~~~~

% Below Mach 1, OpenRocket builds every non-fin pressure-drag term from two
% curves (BarrowmanDragCalculator.calculateBaseCD / calculateStagnationCD):
%   base curve        b(M) = 0.12 + 0.13*M^2          (bases, boattails)
%   stagnation curve  s(M) = 0.85*(1 + M^2/4 + M^4/40) (steps, blunt faces)
% The finless body's pressure Cd is modelled as a mix of the two:
%   Cdp(M) = A*b(M) + B*s(M)
% With 2 subsonic CFD points A, B are solved exactly; with more they are a
% least-squares fit. A ~ effective base area / A_ref, B ~ effective blunt
% area / A_ref.
%
% Note: OpenRocket reports base drag separately from "pressure Cd". If your
% CFD pressure Cd includes the base face, the fit includes base drag too.

or_base_cd = @(M) 0.12 + 0.13 .* M.^2;
or_stag_cd = @(M) 0.85 .* (1 + M.^2 ./ 4 + M.^4 ./ 40);

sub_system = [or_base_cd(sub_mach), or_stag_cd(sub_mach)];
if cond(sub_system) > 1e8
    error('Subsonic CFD Mach values are too close together to fit.');
end
sub_coeffs = sub_system \ sub_cd;
A_base = sub_coeffs(1);
B_stag = sub_coeffs(2);
sub_cd_fit = @(M) A_base .* or_base_cd(M) + B_stag .* or_stag_cd(M);

% pressure Cd table over Mach 0-0.9
sub_mach_v = (0:sub_mach_step:sub_mach_max)';
sub_cdp_v  = sub_cd_fit(sub_mach_v);

% Sanity check: the fit is ~ Cdp(0)*(1 + k*M^2). OpenRocket's curves only
% allow k between 0.25 (all stagnation-type) and ~1.083 (all base-type),
% i.e. A >= 0 and B >= 0.
cdp_0   = 0.12 * A_base + 0.85 * B_stag;
k_ratio = (0.13 * A_base + 0.85/4 * B_stag) / cdp_0;

fprintf('Subsonic pressure Cd fit (OpenRocket relationship), from %d CFD points:\n', numel(sub_mach));
fprintf('  A (base-curve weight)       = %.5f\n', A_base);
fprintf('  B (stagnation-curve weight) = %.5f\n', B_stag);
fprintf('  Cdp(M=0) = %.5f, k = %.3f  (OpenRocket range 0.25 - 1.083)\n', cdp_0, k_ratio);
if A_base < 0 || B_stag < 0
    warning(['Fit needs a negative curve weight (k = %.3f outside 0.25 - 1.083): ' ...
        'the CFD trend is not one OpenRocket''s subsonic curves can produce exactly. ' ...
        'Treat the curve with caution.'], k_ratio);
end

subsonic_results = table(sub_mach_v, sub_cdp_v, 'VariableNames', {'mach', 'Cd_pressure'});
disp(subsonic_results);
writetable(subsonic_results, fullfile(out_dir, 'subsonic_pressure_cd.csv'));

%% ~~~~~~ Cd AT EACH TIMESTEP ~~~~~~

sup_mach_lo = max(super_mach_min, min(sup_mach));
sup_mach_hi = max(sup_mach);

% Cd at the two ends of the transonic gap: the subsonic fit at sub_mach_max
% and the supersonic interpolation at sup_mach_lo
cd_gap_lo = sub_cd_fit(sub_mach_max);
cd_gap_hi = interp1(sup_mach, sup_cd, sup_mach_lo, 'pchip');

fprintf('Transonic gap Mach %.2f - %.2f: Cd interpolated linearly from %.4f to %.4f (estimate, not CFD)\n', ...
    sub_mach_max, sup_mach_lo, cd_gap_lo, cd_gap_hi);

% subsonic fit below sub_mach_max, linear bridge across the transonic gap,
% supersonic interpolation from sup_mach_lo up. Only timesteps above the
% highest CFD Mach are excluded (no data to base a Cd on).
in_sub   = mach >= 0 & mach <= sub_mach_max;
in_trans = mach > sub_mach_max & mach < sup_mach_lo;
in_sup   = mach >= sup_mach_lo & mach <= sup_mach_hi;
in_mach_range = in_sub | in_trans | in_sup;

% Mach comes from total velocity (a magnitude), so a falling rocket looks
% like a rising one. Apogee is taken as the slowest point after peak
% velocity; everything after it is excluded when ascent_only is true.
[~, i_vmax] = max(velocity);
[~, i_rel]  = min(velocity(i_vmax:end));
i_apogee    = i_vmax + i_rel - 1;
t_apogee    = time(i_apogee);
if ascent_only
    in_flight = (1:numel(time))' <= i_apogee;
    fprintf('Apogee detected at t = %.2f s (minimum speed after peak velocity); later timesteps excluded\n', t_apogee);
else
    in_flight = true(size(time));
end

in_range = in_mach_range & in_flight;

cd_interp = nan(size(mach));
cd_interp(in_sub)   = sub_cd_fit(mach(in_sub));
cd_interp(in_trans) = interp1([sub_mach_max, sup_mach_lo], [cd_gap_lo, cd_gap_hi], mach(in_trans), 'linear');
cd_interp(in_sup)   = interp1(sup_mach, sup_cd, mach(in_sup), 'pchip');

if any(~in_mach_range)
    fprintf('%d of %d timesteps have Mach above the highest CFD point (%.3f) — excluded from drag calc\n', ...
        sum(~in_mach_range), numel(mach), sup_mach_hi);
end
range_label = sprintf('Mach 0-%.2f (transonic %.2f-%.2f interpolated)', sup_mach_hi, sub_mach_max, sup_mach_lo);

%% ~~~~~~ DRAG FORCE (CFD-covered ranges plus the interpolated transonic gap) ~~~~~~

q = 0.5 * rho .* velocity.^2;      % dynamic pressure [Pa]
drag_force = nan(size(mach));
drag_force(in_range) = cd_interp(in_range) .* q(in_range) * A_ref;   % [N]

% trimmed vectors covering only the valid timesteps, for output
time_v     = time(in_range);
mach_v     = mach(in_range);
cd_v       = cd_interp(in_range);
rho_v      = rho(in_range);
velocity_v = velocity(in_range);
drag_v     = drag_force(in_range);
trans_v    = double(in_trans(in_range));   % 1 where Cd is the transonic estimate

%% ~~~~~~ PLOTS ~~~~~~

sup_mach_plot = linspace(sup_mach_lo, sup_mach_hi, 200)';

figure;
plot(cfd_mach, cfd_cd, 'ko', 'MarkerFaceColor', 'k'); hold on;
plot(sub_mach_v, sub_cdp_v, 'b-', 'LineWidth', 1.5);
plot([sub_mach_max, sup_mach_lo], [cd_gap_lo, cd_gap_hi], 'r:', 'LineWidth', 1.5);
plot(sup_mach_plot, interp1(sup_mach, sup_cd, sup_mach_plot, 'pchip'), 'b--', 'LineWidth', 1.5);
grid on;
xlabel('Mach');
ylabel('C_d');
legend('CFD points', 'Subsonic OpenRocket fit', 'Transonic interpolation (estimate)', 'Supersonic interpolation', 'Location', 'best');
title('C_d vs Mach');

figure;
plot(time, drag_force, 'r-', 'LineWidth', 1.5);   % NaN gaps show excluded timesteps
grid on;
xlabel('Time (s)');
ylabel('Drag Force (N)');
title(sprintf('Drag Force vs Time no spike'));

%% ~~~~~~ DRAG IMPULSE (all covered timesteps, transonic gap interpolated) ~~~~~~

% Timesteps are usually one contiguous run now, but they can still split
% (e.g. at the apogee cutoff or above the highest CFD Mach). Integrating
% drag_v against time_v directly with trapz would wrongly bridge any gap, so
% each contiguous run is integrated separately and the impulses are summed.
idx_in_range = find(in_range);
gap_after = [find(diff(idx_in_range) > 1); numel(idx_in_range)];
seg_start = 1;
segment_impulses = zeros(numel(gap_after), 1);
segment_energy   = zeros(numel(gap_after), 1);
segment_distance = zeros(numel(gap_after), 1);
segment_t_start  = zeros(numel(gap_after), 1);
segment_t_end    = zeros(numel(gap_after), 1);

for k = 1:numel(gap_after)
    seg_idx = idx_in_range(seg_start:gap_after(k));
    segment_t_start(k) = time(seg_idx(1));
    segment_t_end(k)   = time(seg_idx(end));
    if numel(seg_idx) >= 2
        segment_impulses(k) = trapz(time(seg_idx), drag_force(seg_idx));
        % work done by drag = integral of F_d * v dt (drag acts along the
        % velocity vector, so total velocity gives the path-length work)
        segment_energy(k)   = trapz(time(seg_idx), drag_force(seg_idx) .* velocity(seg_idx));
        segment_distance(k) = trapz(time(seg_idx), velocity(seg_idx));
    end
    seg_start = gap_after(k) + 1;
end

drag_impulse_total = sum(segment_impulses);   % [N*s]
drag_energy_total  = sum(segment_energy);     % [J]
distance_total     = sum(segment_distance);   % [m]

fprintf('\nDrag impulse within %s: %.4f N*s\n', range_label, drag_impulse_total);
fprintf('Energy lost to drag within %s: %.4f J (over %.2f m of travel)\n', ...
    range_label, drag_energy_total, distance_total);
if numel(segment_impulses) > 1
    fprintf('  (split across %d segments)\n', numel(segment_impulses));
    for k = 1:numel(segment_impulses)
        fprintf('    segment %d: t = %.3f - %.3f s, impulse = %.4f N*s, energy = %.4f J\n', ...
            k, segment_t_start(k), segment_t_end(k), segment_impulses(k), segment_energy(k));
    end
end

%% ~~~~~~ OUTPUT TABLE ~~~~~~

results = table(time_v, mach_v, cd_v, rho_v, velocity_v, drag_v, trans_v, ...
    'VariableNames', {'time_s', 'mach', 'Cd', 'rho_kgm3', 'velocity_ms', 'drag_N', 'transonic_estimate'});
writetable(results, fullfile(out_dir, 'drag_results_transonic_interp.csv'));
