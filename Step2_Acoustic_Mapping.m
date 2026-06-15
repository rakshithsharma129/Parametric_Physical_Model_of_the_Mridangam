% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 2: Acoustic constants + stability check
%
%  Inherits from Step 1:  x_axis, r_profile, A_profile, dx, N, L_shell
%  Adds:                  rho, c, f_s, dt, Z_profile, Courant number
%
%  Rule: if the Courant number > 1, fix it here before writing any loop.
% =========================================================================

% --- Run Step 1 first to populate geometry variables --------------------
run('Step1_Mrid_Geometry.m');   % inherits: N, dx, x_axis, r_profile, A_profile

% -------------------------------------------------------------------------
%  SECTION 7 - Acoustic constants  (SI units throughout)
% ------------------------------------
% -------------------------------------

rho   = 1.225;       % air density            [kg/m^3]  at 20°C, sea level
c     = 343.0;       % speed of sound in air  [m/s]     at 20°C
f_s   = 44100;       % audio sample rate      [Hz]      CD quality

dt    = 1 / f_s;     % time step              [s]
                     % = 2.268e-5 s  (~22.7 microseconds per sample)

fprintf('\n--- Acoustic constants ---\n');
fprintf('Air density  rho : %.3f kg/m^3\n', rho);
fprintf('Speed of sound c : %.1f m/s\n',    c);
fprintf('Sample rate  f_s : %d Hz\n',        f_s);
fprintf('Time step    dt  : %.2e s\n',       dt);

% -------------------------------------------------------------------------
%  SECTION 8 - Impedance profile  Z_profile(x)
%
%  Acoustic impedance:  Z(x) = rho * c / A(x)
%
%  Physical meaning:
%    - Z tells you how much pressure is needed to push a unit of
%      volume velocity through the bore at position x
%    - Wide bore (large A) → low Z  → easy for sound to flow
%    - Narrow bore (small A) → high Z → resists sound flow
%    - Any change in Z along x causes a partial reflection of the wave
%      This is what makes the geometry influence the sound
% -------------------------------------------------------------------------

Z_profile = (rho * c) ./ A_profile;   % [Pa·s/m^3],  length N

fprintf('\n--- Impedance profile ---\n');
fprintf('Z at x=0  (bass end)   : %.2f Pa·s/m^3\n', Z_profile(1));
fprintf('Z at x=L  (treble end) : %.2f Pa·s/m^3\n', Z_profile(N));
fprintf('Z ratio  Z(L)/Z(0)     : %.2f\n', Z_profile(N)/Z_profile(1));

% -------------------------------------------------------------------------
%  SECTION 9 - Courant stability check
%
%  The waveguide simulation is a finite-difference scheme.
%  It is only stable when:
%
%       CFL  =  c * dt / dx  <=  1
%
%  This is the Courant-Friedrichs-Lewy (CFL) condition.
%  It says: in one time step, the wave must travel NO MORE than one
%  spatial step. If CFL > 1, the simulation blows up - values grow
%  without bound and produce garbage (or Inf/NaN).
%
%  If CFL > 1 we have two levers:
%    (a) increase N  →  smaller dx  →  WORSE  (makes CFL bigger)
%    (b) decrease f_s  →  larger dt  →  WORSE
%    (c) decrease N  →  larger dx  →  BETTER
%    (d) increase N and f_s together keeping c*dt/dx <= 1
%
%  The clean solution: choose N so that dx >= c * dt exactly.
%  Minimum N for stability:  N_min = floor(L_shell / (c * dt)) + 1
% -------------------------------------------------------------------------

CFL = c * dt / dx;

fprintf('\n--- Courant stability check ---\n');
fprintf('c * dt        : %.6f m  (wave travels this far per sample)\n', c*dt);
fprintf('dx            : %.6f m  (one spatial step)\n', dx);
fprintf('CFL = c*dt/dx : %.4f\n', CFL);

if CFL <= 1.0
    fprintf('STATUS: STABLE  (CFL = %.4f <= 1)  - safe to build the loop\n', CFL);
else
    fprintf('STATUS: UNSTABLE  (CFL = %.4f > 1)  - fix N before proceeding\n', CFL);

    N_min = floor(L_shell / (c * dt)) + 2;
    fprintf('  → Set N = %d or lower to achieve CFL <= 1\n', N_min);
    fprintf('  → Or keep N = %d and set f_s <= %.0f Hz\n', ...
             N, floor(L_shell / (N-1) / dt * 1));
    error('Fix CFL before Step 3. See suggestions above.');
end

% -------------------------------------------------------------------------
%  SECTION 10 - Plots
% -------------------------------------------------------------------------

figure('Name', 'Step 2 - Acoustic Impedance Profile', ...
       'NumberTitle', 'off', 'Color', 'w');





%----------------------------------------------------------------------------



% --- Plot 1: Z_profile ---------------------------------------------------
subplot(2,1,1);
plot(x_axis * 1000, Z_profile, 'm-', 'LineWidth', 2);
xlabel('Position along shell axis  [mm]');
ylabel('Z(x)  [Pa·s/m^3]');
title('Acoustic impedance  Z(x) = \rho c / A(x)');
grid on;  axis tight;

text(10, Z_profile(1)*1.02, ...
     sprintf('Z = %.0f', Z_profile(1)), 'FontSize', 9, 'Color', 'm');
text(L_shell*1000*0.80, Z_profile(N)*1.02, ...
     sprintf('Z = %.0f', Z_profile(N)), 'FontSize', 9, 'Color', 'm');


%----------------------------------------------------------------------------

%--- Plot 2: reflection coefficient at each interior point ---------------
% Delta_Z between adjacent grid points drives scattering in the waveguide.
% Large |dZ/dx| = strong local reflection.  Flat Z = no reflection at all.

dZ = diff(Z_profile);                    % length N-1
x_mid = 0.5*(x_axis(1:end-1) + x_axis(2:end));  % midpoints

subplot(2,1,2);
plot(x_mid * 1000, dZ, 'k-', 'LineWidth', 1.5);
yline(0, 'r--', 'LineWidth', 0.8);
xlabel('Position along shell axis  [mm]');
ylabel('dZ/dx  (impedance gradient)');
title('Impedance gradient - where reflections will be generated');
grid on;  axis tight;

sgtitle('Mridangam shell - Step 2 acoustic mapping', 'FontSize', 13);

fprintf('\nStep 2 complete. Ready for Step 3 - waveguide loop.\n');
