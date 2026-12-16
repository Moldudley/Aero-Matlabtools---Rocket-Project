clear; clc;

%%% Enter here
tip_length = 9; % in, tip/aerospike length (moment arm from shoulder)
P = 1100*sind(4);             % lbf, max load on the tip/aerospike
d = [0.5 0.75 1 1.25 1.5]; % in, anchor diameters to check
d_check = 0.8;      % in, diameter for bearing MOS check
L_check = 2.25;         % in, embedded length for bearing MOS check
MOS_target = 1;    % min MOS for the volume optimization (bending, shear, bearing)
knockdown = 0.5;     % void / hand-mix knockdown on thickened strength (1 = no voids)
%%%

% material / sheet constants
Sy = 73000;          % psi, 7075 yield (governs over ultimate at the same FOS)
FOS = 1.75;
S_thick = 9828;      % psi, Fibre Glast 2000/2060 unreinforced tensile strength (no compressive listed)

M = P * tip_length;  % lbf*in, moment at shoulder

% shoulder stresses and MOS (yield)
A = pi * (d/2).^2;             % in^2
I = (pi/4) * (d/2).^4;         % in^4
tau = P ./ A;                  % psi, shear stress
sigma = M * (d/2) ./ I;        % psi, bending stress
MOS_shear = Sy ./ (FOS * tau) - 1;
MOS_bend = Sy ./ (FOS * sigma) - 1;
pass = MOS_shear >= 0 & MOS_bend >= 0;

% minimum embedded length (bearing on thickened)
% solves P/(dL)(4+6a/L) = sigma_a
sigma_a = S_thick * knockdown / FOS;
%bering on thickened mos is 0
L_min = (4*P + sqrt(16*P^2 + 24*sigma_a*d*P*tip_length)) ./ (2*sigma_a*d);

% anchor volume at minimum length
V = A .* L_min;                % in^3

fprintf('Moment at shoulder: %.1f lbf*in\n\n', M);
fprintf('  d (in)   Shear MOS   Bend MOS   MOS     L_min (in)   Volume (in^3)\n');
status = {'FAIL', 'pass'};
for i = 1:length(d)
    fprintf('  %5.2f    %8.2f    %7.2f    %-4s    %7.3f       %7.3f\n', ...
        d(i), MOS_shear(i), MOS_bend(i), status{pass(i) + 1}, L_min(i), V(i));
end

% bearing MOS on thickened at a chosen diameter and length
[MOS_bear, sigma_bear] = bearing_mos(d_check, L_check, P, tip_length, knockdown);
fprintf('\nBearing on thickened at d = %.2f in, L = %.2f in:\n', d_check, L_check);
fprintf('  sigma_max = %.0f psi, MOS = %.2f %s\n', sigma_bear, MOS_bear, status{(MOS_bear >= 0) + 1});

% minimum anchor volume with every MOS >= MOS_target
% along the bearing limit L ~ 1/d, so V = pi*d^2/4*L ~ d: anchor volume always
% drops with diameter, so the optimum is the smallest d that passes bending/shear
d_opt_bend = (32 * M * FOS * (1 + MOS_target) / (pi * Sy))^(1/3);
d_opt_shear = sqrt(4 * P * FOS * (1 + MOS_target) / (pi * Sy));
d_opt = max(d_opt_bend, d_opt_shear);
sigma_t = sigma_a / (1 + MOS_target);  % bearing stress that gives MOS_target
L_opt = (4*P + sqrt(16*P^2 + 24*sigma_t*d_opt*P*tip_length)) / (2*sigma_t*d_opt);
V_opt = pi * (d_opt/2)^2 * L_opt;

I_opt = (pi/4) * (d_opt/2)^4;
MOS_bend_opt = Sy / (FOS * M * (d_opt/2) / I_opt) - 1;
MOS_shear_opt = Sy / (FOS * P / (pi * (d_opt/2)^2)) - 1;
MOS_bear_opt = bearing_mos(d_opt, L_opt, P, tip_length, knockdown);

fprintf('\nMinimum anchor volume with all MOS >= %.2f:\n', MOS_target);
fprintf('  d = %.3f in, L = %.3f in, Volume = %.3f in^3\n', d_opt, L_opt, V_opt);
fprintf('  Shear MOS = %.2f, Bend MOS = %.2f, Bearing MOS = %.2f\n', ...
    MOS_shear_opt, MOS_bend_opt, MOS_bear_opt);
