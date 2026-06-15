% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 1: Parameters + Geometry
%
%  What this script does:
%    1. Defines every parameter in one place (single source of truth)
%    2. Builds the shell radius profile r_profile along the shell axis
%    3. Derives cross-sectional area A_profile from r_profile
%    4. Plots both so you can verify the geometry before any simulation
%
%  Nothing about sound yet. No waveguide. No time loop.
%  
% =========================================================================

clc; close all;

% -------------------------------------------------------------------------
%  SECTION 1 - Physical dimensions  (all in SI: metres)
% -------------------------------------------------------------------------

L_shell  = 0.55;      % total shell length  [m]  (~55 cm, typical Mridangam)
r_left   = 0.085;     % radius at LEFT  end  [m]  (bass face,   ~85 mm)
r_right  = 0.055;     % radius at RIGHT end  [m]  (treble face, ~55 mm)


%  Why?
%   A Mridangam is a barrel-shaped, two-faced drum. The shell is not a
%   cylinder - it tapers from a larger opening on the bass (thoppi) side
%   to a smaller opening on the treble (chandam) side. These numbers
%   come from standard concert-grade instruments.

% -------------------------------------------------------------------------
%  SECTION 2 - Spatial grid
% -------------------------------------------------------------------------



% Physical constants needed for grid sizing
c_air = 343.0;        % speed of sound [m/s]
f_s   = 44100;        % sample rate [Hz]

% Choose N so that CFL = c*dt/dx = exactly 1
% This means: dx = c * dt = c / f_s
dx    = c_air / f_s;                    % spatial step [m] = 0.00778 m
N     = floor(L_shell / dx) + 1;       % number of grid points = 71

% Recompute dx from actual N (small correction due to floor())
x_axis = linspace(0, L_shell, N);
dx     = x_axis(2) - x_axis(1);        % true dx [m]

fprintf('Spatial step  dx = %.4f m  (%.2f mm)\n', dx, dx*1000);




% -------------------------------------------------------------------------
%  SECTION 3 - Radius profile  r_profile(x)  -  barrel taper
%
%  The Mridangam shell is NOT a simple taper from one end to the other.
%  It is a barrel: widest at5 a point closer to the left (bass) end,
%  then tapering down on both sides. The belly peak is offset toward
%  the left so the right (treble) side is longer.
%
%  We model this as two linear segments joined at the belly:
%    Segment 1:  x = 0          → x = x_belly   (left taper, shorter)
%    Segment 2:  x = x_belly    → x = L_shell    (right taper, longer)
% -------------------------------------------------------------------------



r_belly   = 0.130;        % radius at the widest point (belly)  [m]
x_belly   = 0.20;         % position of belly along axis        [m]
                          % 0.20 of 0.55 m  → belly is in the left third
                          % right side length = 0.55 - 0.20 = 0.35 m

% Left segment: linear from r_left up to r_belly
% Right segment: linear from r_belly down to r_right

r_profile = zeros(1, N);

for i = 1:N
    if x_axis(i) <= x_belly
        % left segment
        r_profile(i) = r_left + (r_belly - r_left) * (x_axis(i) / x_belly);
    else
        % right segment
        r_profile(i) = r_belly + (r_right - r_belly) * ...
                        ((x_axis(i) - x_belly) / (L_shell - x_belly));
    end
end

% -------------------------------------------------------------------------
%  SECTION 4 - Cross-sectional area profile  A_profile(x)
% -------------------------------------------------------------------------

% The shell is approximately circular in cross-section at every x.
% Area of a circle: A = pi * r^2

A_profile = pi .* r_profile.^2;     % [m^2],  length N

% This is the quantity that will drive acoustic impedance in Step 2.
% Z(x) = rho_air * c_air / A(x)  - wider bore → lower impedance.
% Already computing it here so Step 2 can simply read A_profile.

% -------------------------------------------------------------------------
%  SECTION 5 - Verification printout
% -------------------------------------------------------------------------

fprintf('\n--- Geometry summary ---\n');
fprintf('Shell length          : %.3f m\n',   L_shell);
fprintf('Grid points  N        : %d\n',        N);
fprintf('Spatial step dx       : %.4f m\n',    dx);
fprintf('Radius at x=0 (left)  : %.1f mm\n',  r_profile(1)*1000);
fprintf('Radius at x=L (right) : %.1f mm\n',  r_profile(N)*1000);
fprintf('Area   at x=0 (left)  : %.2f cm^2\n', A_profile(1)*1e4);
fprintf('Area   at x=L (right) : %.2f cm^2\n', A_profile(N)*1e4);

% -------------------------------------------------------------------------
%  SECTION 6 - Plots
% -------------------------------------------------------------------------

% ---- Color definitions (change here to restyle) -------------------------
clr_bore   = [0.29 0.78 0.94];   % light sky blue  — bore outline & fill
clr_area   = [0.95 0.35 0.25];   % red             — area curve (UNCHANGED)
clr_imp    = [0.60 0.75 0.85];   % pale steel blue — impedance curve
clr_annot  = [0.20 0.55 0.75];   % medium sky blue — annotation text
% -------------------------------------------------------------------------

figure('Name', 'Step 1 - Mridangam Shell Geometry', ...
       'NumberTitle', 'off', 'Color', 'w');

% --- Plot 1: Radius profile (side view of the bore) ----------------------
subplot(3,1,1);
plot(x_axis * 1000, r_profile  * 1000, '-',  'LineWidth', 2, 'Color', clr_bore);
hold on;
plot(x_axis * 1000, -r_profile * 1000, '-',  'LineWidth', 2, 'Color', clr_bore);
fill([x_axis*1000, fliplr(x_axis*1000)], ...
     [r_profile*1000, -fliplr(r_profile*1000)], ...
     clr_bore, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
yline(0, '--', 'LineWidth', 0.5, 'Color', [0.70 0.70 0.70]);
xlabel('Position along shell axis  [mm]');
ylabel('Radius  [mm]');
title('Bore profile - side cross-section');
legend('Shell wall', '', 'Interior', 'Location', 'northeast');
grid on;  axis tight;

% Annotate the two ends
text(5,            r_profile(1)*1000 + 3, ...
     sprintf('r = %.0f mm  (bass)', r_profile(1)*1000), ...
     'FontSize', 9, 'Color', clr_annot);
text(L_shell*1000 - 80, r_profile(N)*1000 + 3, ...
     sprintf('r = %.0f mm  (treble)', r_profile(N)*1000), ...
     'FontSize', 9, 'Color', clr_annot);

% --- Plot 2: Area profile -------------------------------------------------
subplot(3,1,2);
plot(x_axis * 1000, A_profile * 1e4, '-', 'LineWidth', 2, 'Color', clr_area);
xlabel('Position along shell axis  [mm]');
ylabel('Cross-sectional area  [cm^2]');
title('Area profile  A(x) = \pi r(x)^2');
grid on;  axis tight;

% --- Plot 3: Impedance shape (relative, not yet in Pa·s/m^3) -------------
subplot(3,1,3);

Z_shape = 1 ./ A_profile;        % proportional to Z(x)
Z_shape = Z_shape / Z_shape(1);  % normalise to 1 at bass end

plot(x_axis * 1000, Z_shape, '-', 'LineWidth', 2, 'Color', clr_imp);
xlabel('Position along shell axis  [mm]');
ylabel('Relative impedance  Z(x) / Z(0)');
title('Impedance taper  (Z \propto 1/A)  -  bass end normalised to 1');
grid on;  axis tight;

sgtitle('Mridangam shell - Step 1 geometry verification', 'FontSize', 13);


save_all_figures('step1_Geometry')


function save_all_figures(prefix)
    figs = findall(0, 'Type', 'figure');
    for i = 1:length(figs)
        fname = sprintf('%s_fig%d.png', prefix, figs(i).Number);
        exportgraphics(figs(i), fname, 'Resolution', 300);
        fprintf('Saved: %s\n', fname);
    end
end 