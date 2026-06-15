% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 3: Waveguide time loop
%
%  FIXES in this version:
%    1. Saves audio: writes Step3_waveguide_output.wav to working directory
%    2. Saves both normalised waveguide signal and the raw output
%
%  Inherits from Steps 1-2: N, dx, Z_profile, f_s, dt, x_axis
% =========================================================================

MASTER_PLAYBACK = true;
run('Step2_Acoustic_Mapping.m');

% =========================================================================
%  PARAMETER LOCK
% =========================================================================

rho_L      = -0.999;
rho_R      = -0.989;

T30_measured  = 0.931;
decay_rate    = 3 * log(10) / (2 * T30_measured);
alpha         = 1 - exp(-decay_rate / f_s);

t_dur      = 3;
N_samples  = round(t_dur * f_s);
inject_node = 1;

run('Step6_Thoppi_membrane.m');
excitation    = y_membrane;
burst_samples = length(excitation);

fprintf('\n--- Active parameters (Step 3 lock) ---\n');
fprintf('rho_L             : %.4f\n',   rho_L);
fprintf('rho_R             : %.4f\n',   rho_R);
fprintf('Alpha from decay  : %.6f\n',   alpha);
fprintf('Decay time ref    : %.3f s\n', T30_measured);
fprintf('Implied T60       : %.3f s  (extrapolated)\n', T30_measured * 2);
fprintf('Decay rate        : %.4f 1/s\n', decay_rate);
fprintf('Duration          : %.2f s  (%d samples)\n', t_dur, N_samples);
fprintf('Excitation        : membrane  (%d samples)\n', burst_samples);

% =========================================================================
fprintf('\n--- Simulation ---\n');
fprintf('Duration      : %.2f s\n', t_dur);
fprintf('Total samples : %d\n',     N_samples);

% -------------------------------------------------------------------------
%  SECTION 15 - Precompute scattering coefficients
% -------------------------------------------------------------------------

r_scat = zeros(1, N-1);
for n = 1:N-1
    r_scat(n) = (Z_profile(n+1) - Z_profile(n)) / ...
                (Z_profile(n+1) + Z_profile(n));
end
t_fwd = 1 + r_scat;
t_bwd = 1 - r_scat;

fprintf('Max scattering |r| : %.4f\n', max(abs(r_scat)));

% -------------------------------------------------------------------------
%  SECTION 16 - Buffers and tap
% -------------------------------------------------------------------------

u_plus   = zeros(1, N);
u_minus  = zeros(1, N);
tap_node = round(N / 2);
y        = zeros(1, N_samples);

fprintf('Listener tap at node %d  (x = %.1f mm)\n', ...
        tap_node, x_axis(tap_node)*1000);

% -------------------------------------------------------------------------
%  SECTION 17 - Time loop
% -------------------------------------------------------------------------

fprintf('\nRunning waveguide loop  (%d samples)...\n', N_samples);

for k = 1:N_samples
    if k <= burst_samples
        u_plus(inject_node) = u_plus(inject_node) + excitation(k);
    end
    u_plus_new  = zeros(1, N);
    u_minus_new = zeros(1, N);
    for n = 1:N-1
        u_plus_new(n+1) =  t_fwd(n) * u_plus(n)    + r_scat(n) * u_minus(n+1);
        u_minus_new(n)  =  t_bwd(n) * u_minus(n+1) - r_scat(n) * u_plus(n);
    end
    u_plus_new(1)  = rho_L * u_minus(1);
    u_minus_new(N) = rho_R * u_plus(N);
    u_plus_new  = u_plus_new  * (1 - alpha);
    u_minus_new = u_minus_new * (1 - alpha);
    u_plus  = u_plus_new;
    u_minus = u_minus_new;
    y(k) = u_plus(tap_node) + u_minus(tap_node);
end

fprintf('Loop complete.  Output peak: %.6f Pa\n', max(abs(y)));

% -------------------------------------------------------------------------
%  SECTION 18 - Normalize
% -------------------------------------------------------------------------

y_norm = y / (max(abs(y)) + 1e-12);

% =========================================================================
%  SECTION 18b - Save audio
%  FIX: saves waveguide output to disk
% =========================================================================

out_filename = 'Step3_waveguide_output.wav';
audiowrite(out_filename, y_norm(:), f_s, 'BitsPerSample', 24);
fprintf('Saved: %s\n', out_filename);

% =========================================================================
%  SECTION 18c - Play audio
% =========================================================================

fprintf('Playing waveguide output...\n');
sound(y_norm, f_s);
pause(t_dur + 0.5);

% -------------------------------------------------------------------------
%  SECTION 19 - Plots
% -------------------------------------------------------------------------

t_axis = (0:N_samples-1) / f_s;

clr_wave  = [0.20 0.80 1.00];
clr_scat  = [0.95 0.35 0.25];
clr_zero  = [0.55 0.55 0.55];

figure('Name','Step 3 - Waveguide Output','NumberTitle','off','Color','w');

subplot(3,1,1);
plot(t_axis, y_norm, '-', 'Color', clr_wave, 'LineWidth', 0.8);
xlabel('Time  [s]');
ylabel('Amplitude (normalised)');
title('Output waveform  y(t)  at tap node');
grid on;  axis tight;

subplot(3,1,2);
spectrogram(y_norm, 256, 128, 512, f_s, 'yaxis');
title('Spectrogram');
ylim([0 8]);

subplot(3,1,3);
plot(x_axis(1:N-1)*1000, r_scat, '-', 'Color', clr_scat, 'LineWidth', 1.5);
yline(0, '--', 'LineWidth', 0.5, 'Color', clr_zero);
xlabel('Position along shell  [mm]');
ylabel('r(n)');
title('Scattering coefficient at each junction');
grid on;  axis tight;

sgtitle('Mridangam shell - Step 3 waveguide output', 'FontSize', 13);

save_all_figures('Step3_Waveguide');

fprintf('\nStep 3 complete. Ready for Step 4.\n');
fprintf('Audio saved : %s\n', out_filename);

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function save_all_figures(prefix)
    figs = findall(0, 'Type', 'figure');
    count = 0;
    for i = 1:length(figs)
        if ~isvalid(figs(i)); continue; end
        count = count + 1;
        fname = sprintf('%s_fig%d.png', prefix, count);
        exportgraphics(figs(i), fname, 'Resolution', 300);
        fprintf('Saved: %s\n', fname);
    end
end