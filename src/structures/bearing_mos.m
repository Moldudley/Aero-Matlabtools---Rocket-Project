function [MOS, sigma_max] = bearing_mos(d, L, P, tip_length, knockdown)
% BEARING_MOS  MOS for the anchor bearing on the thickened epoxy
%   [MOS, sigma_max] = bearing_mos(d, L, P, tip_length, knockdown)
%   d          - anchor diameter (in)
%   L          - embedded anchor length (in)
%   P          - max load on the tip/aerospike (lbf)
%   tip_length - tip/aerospike length, moment arm from shoulder (in)
%   knockdown  - (optional) void / hand-mix knockdown on thickened
%                strength, default 0.5 (1 = no voids)
%   MOS        - bearing MOS on thickened (yield w/ FOS)
%   sigma_max  - peak bearing stress on thickened (psi)
%
%   example: bearing_mos(0.75, 3, 695, 1.1438)
%            bearing_mos(0.75, 3, 695, 1.1438, 0.7)

if nargin < 5
    knockdown = 0.5;
end

FOS = 1.75;
S_thick = 9828;      % psi, Fibre Glast 2000/2060 unreinforced tensile strength (no compressive listed)

sigma_a = S_thick * knockdown / FOS;
sigma_max = P ./ (d .* L) .* (4 + 6 * tip_length ./ L);
MOS = sigma_a ./ sigma_max - 1;
end
