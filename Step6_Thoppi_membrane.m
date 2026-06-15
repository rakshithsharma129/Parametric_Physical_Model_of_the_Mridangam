% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 6: Thoppi membrane modal synthesis
%
%  Corrected geometry based on physical measurements:
%    Inner membrane (playing surface):
%      Material  : goatskin
%      Thickness : 1.3 mm
%      Radius    : 62.5 mm  (125mm diameter)
%      Role      : primary vibrating surface, struck directly
%
%    Outer annular ring (damper):
%      Material  : buffalo hide, two layers
%      Thickness : 3.0 mm total
%      Inner radius: 62.5 mm  (same as inner membrane outer edge)
%      Outer radius: 96.7 mm  (62.5 + 34.2mm ring width)
%      Role      : DAMPER only — not struck, not a sound source
%                  suppresses higher modes of inner membrane
%                  modelled as frequency-dependent damping applied
%                  to inner membrane modes
%
%  Physical facts:
%    - Thoppi has NO permanent syahi
%    - Temporary semolina paste applied to centre before playing
%    - Annular ring damps the inner membrane — heavier ring = more damping
%    - Modal frequencies from exact Bessel function zeros j_mn
%    - Modal amplitudes from Bessel function evaluated at strike position
%    - Decay rates: inner damping + annular ring contact damping
%
%  Output: y_membrane — feeds into Step 3 at node 1 (left end)
% =========================================================================

run('Step2_Acoustic_Mapping.m');

fprintf('\n--- Step 6: Thoppi membrane (corrected geometry) ---\n');

% =========================================================================
%  SECTION 31 - Bessel zeros
% =========================================================================

j01 = fzero(@(x) besselj(0,x), 2.40);
j11 = fzero(@(x) besselj(1,x), 3.83);
j21 = fzero(@(x) besselj(2,x), 5.14);
j02 = fzero(@(x) besselj(0,x), 5.52);
j31 = fzero(@(x) besselj(3,x), 6.38);
j12 = fzero(@(x) besselj(1,x), 7.02);

bessel_zeros  = [j01, j11, j21, j02, j31, j12];
bessel_ratios = bessel_zeros / j01;
mode_m        = [0, 1, 2, 0, 3, 1];
mode_n        = [1, 1, 1, 2, 1, 2];
n_modes       = length(bessel_zeros);

fprintf('\n--- Bessel zeros and frequency ratios ---\n');
fprintf('%-10s  %-8s  %-10s\n', 'Mode(m,n)', 'j_mn', 'Ratio');
for i = 1:n_modes
    fprintf('(%d,%d)      %-8.4f  %-10.4f\n', ...
            mode_m(i), mode_n(i), bessel_zeros(i), bessel_ratios(i));
end

% =========================================================================
%  SECTION 32 - Inner membrane physical parameters
% =========================================================================

r_inner       = 0.0625;
h_inner       = 0.0013;
rho_goatskin  = 830.0;
sigma_inner   = rho_goatskin * h_inner;

f_fundamental = 159.5;
strike_pos    = 0.15;

fprintf('\n--- Inner membrane (goatskin) ---\n');
fprintf('Radius          : %.1f mm\n',   r_inner*1000);
fprintf('Thickness       : %.1f mm\n',   h_inner*1000);
fprintf('Density         : %.0f kg/m^3\n', rho_goatskin);
fprintf('Sigma           : %.4f kg/m^2\n', sigma_inner);
fprintf('Fundamental     : %.1f Hz  (from EASRA)\n', f_fundamental);
fprintf('Strike position : %.2f\n',      strike_pos);

% =========================================================================
%  SECTION 33 - Annular ring physical parameters
% =========================================================================

r_annular_inner  = 0.0625;
r_annular_outer  = 0.0967;
h_annular        = 0.0030;
rho_buffalo      = 980.0;
sigma_annular    = rho_buffalo * h_annular;
sigma_ratio      = sigma_annular / sigma_inner;
annular_coupling = 0.15;

fprintf('\n--- Annular ring (buffalo hide damper) ---\n');
fprintf('Inner radius    : %.1f mm\n',   r_annular_inner*1000);
fprintf('Outer radius    : %.1f mm\n',   r_annular_outer*1000);
fprintf('Width           : %.1f mm\n',   (r_annular_outer-r_annular_inner)*1000);
fprintf('Thickness       : %.1f mm\n',   h_annular*1000);
fprintf('Density         : %.0f kg/m^3\n', rho_buffalo);
fprintf('Sigma           : %.4f kg/m^2\n', sigma_annular);
fprintf('Sigma ratio     : %.3f  (annular/inner)\n', sigma_ratio);
fprintf('Coupling coeff  : %.2f\n', annular_coupling);

% =========================================================================
%  SECTION 33b - Water loading model
% =========================================================================

water_factor = 1.0;
r_paste_edge = 0.0375;

A_total    = pi * r_inner^2;
A_paste    = pi * r_paste_edge^2;
A_water    = A_total - A_paste;
frac_water = A_water / A_total;

f_target_wet = 64.0;
f_dry        = f_fundamental;

sigma_ratio_required = (f_dry / f_target_wet)^2;

delta_sigma_water   = sigma_inner * (sigma_ratio_required - 1) * frac_water;
sigma_wet_effective = sigma_inner + water_factor * delta_sigma_water;

r_water_mid  = (r_paste_edge + r_inner) / 2;
r_water_norm = r_water_mid / r_inner;

water_weights = zeros(1, n_modes);
for i = 1:n_modes
    water_weights(i) = besselj(mode_m(i), bessel_zeros(i) * r_water_norm)^2;
end
water_weights = water_weights / max(water_weights);

freq_scale = zeros(1, n_modes);
for i = 1:n_modes
    local_sigma_ratio = 1 + water_factor * ...
                        (sigma_ratio_required - 1) * ...
                        frac_water * water_weights(i);
    freq_scale(i) = 1 / sqrt(local_sigma_ratio);
end

fprintf('\n--- Water loading ---\n');
fprintf('Water factor        : %.2f  (0=dry, 1=fresh)\n', water_factor);
fprintf('Coverage area       : %.1f%%  of membrane\n', frac_water*100);
fprintf('Target wet f1       : %.1f Hz\n', f_target_wet);
fprintf('Dry fundamental     : %.1f Hz\n', f_dry);
fprintf('Sigma wet/dry ratio : %.3f\n', sigma_wet_effective/sigma_inner);

% =========================================================================
%  SECTION 34 - Semolina paste mass loading
% =========================================================================

paste_factor       = 0.1;
centre_sensitivity = double(mode_m == 0);
max_shift          = 0.15;

f_raw        = bessel_ratios  * f_fundamental;
f_modes      = f_raw .* (1 - paste_factor * max_shift * centre_sensitivity);
f_modes_dry  = f_modes;
f_modes      = f_modes .* freq_scale;

fprintf('\n--- Modal frequencies (paste + water) ---\n');
fprintf('%-10s  %-10s  %-10s  %-10s  %-8s\n', ...
        'Mode(m,n)', 'Raw Hz', 'Paste Hz', 'Wet Hz', 'Total shift');
for i = 1:n_modes
    fprintf('(%d,%d)      %-10.2f  %-10.2f  %-10.2f  %-8.2f\n', ...
            mode_m(i), mode_n(i), f_raw(i), f_modes_dry(i), ...
            f_modes(i), f_modes(i)-f_raw(i));
end

% =========================================================================
%  SECTION 35 - Modal decay rates
% =========================================================================

T_fundamental = 0.4;
decay_01      = 1 / T_fundamental;

decay_material = decay_01 .* bessel_ratios;

decay_annular_contrib = zeros(1, n_modes);
for i = 1:n_modes
    boundary_value = abs(besselj(mode_m(i), bessel_zeros(i)));
    decay_annular_contrib(i) = annular_coupling * boundary_value * ...
                                sigma_ratio * decay_01;
end

eta_water   = 0.001;
decay_water = zeros(1, n_modes);
for i = 1:n_modes
    decay_water(i) = water_factor * eta_water * ...
                     water_weights(i) * frac_water / ...
                     (sigma_inner * h_inner);
end

decay_rates = decay_material + decay_annular_contrib + decay_water;

fprintf('\n--- Modal decay rates (material + annular + water) ---\n');
fprintf('%-10s  %-10s  %-10s  %-10s  %-10s  %-10s\n', ...
        'Mode(m,n)', 'Freq Hz', 'Material', 'Annular', 'Water', 'Total');
for i = 1:n_modes
    fprintf('(%d,%d)      %-10.2f  %-10.4f  %-10.4f  %-10.4f  %-10.4f\n', ...
            mode_m(i), mode_n(i), f_modes(i), ...
            decay_material(i), decay_annular_contrib(i), ...
            decay_water(i), decay_rates(i));
end

% =========================================================================
%  SECTION 36 - Modal amplitudes
% =========================================================================

A_modes = zeros(1, n_modes);
for i = 1:n_modes
    A_modes(i) = abs(besselj(mode_m(i), bessel_zeros(i) * strike_pos));
end

n_penalty = exp(-0.8 * (mode_n - 1));
A_modes   = A_modes .* n_penalty;
A_modes   = A_modes / (max(A_modes) + 1e-12);

fprintf('\n--- Modal amplitudes from strike position ---\n');
fprintf('Strike position: %.2f (normalised radius)\n', strike_pos);
fprintf('%-10s  %-10s  %-10s\n', 'Mode(m,n)', 'Freq Hz', 'Amplitude');
for i = 1:n_modes
    fprintf('(%d,%d)      %-10.2f  %-10.4f\n', ...
            mode_m(i), mode_n(i), f_modes(i), A_modes(i));
end

% =========================================================================
%  SECTION 37 - Build membrane signal
% =========================================================================

strike_dur     = 0.004;
strike_samples = round(strike_dur * f_s);
t_strike       = linspace(0, pi, strike_samples); 
strike_env     = 0.5 * (1 - cos(t_strike));

t_dur_mem = 3.0;
N_mem     = round(t_dur_mem * f_s);
t_mem     = (0:N_mem-1) / f_s;

y_membrane = zeros(1, N_mem);
for i = 1:n_modes
    mode_signal = A_modes(i) ...
                  .* exp(-decay_rates(i) .* t_mem) ...
                  .* sin(2*pi * f_modes(i) .* t_mem);
    y_membrane  = y_membrane + mode_signal;
end

y_membrane = conv(y_membrane, strike_env, 'same');
y_membrane = y_membrane / (max(abs(y_membrane)) + 1e-12);

fprintf('\nMembrane signal built: %d samples (%.2f s)\n', N_mem, t_dur_mem);

% =========================================================================
%  SECTION 38 - Plots
% =========================================================================

if ~exist('MASTER_PLAYBACK', 'var')
    sound(y_membrane, f_s);
    fprintf('Playing thoppi membrane sound...\n');
end

% ---- CHANGE COLORS HERE ONLY --------------------------------------------
clr_wave  = [0.20 0.80 1.00];   % bright cyan-blue — waveform plots
clr_spec  = [0.95 0.35 0.25];   % red              — spectrum (UNCHANGED)
clr_modal = [0.55 0.55 0.55];   % light gray       — modal marker lines
% -------------------------------------------------------------------------

figure('Name','Step 6 - Thoppi Membrane (corrected)', ...
       'NumberTitle','off','Color','w');

subplot(3,1,1);
plot(t_mem*1000, y_membrane, '-', 'Color', clr_wave, 'LineWidth', 0.8);
xlabel('Time [ms]');  ylabel('Amplitude');
title('Thoppi membrane — first 50ms');
xlim([0 50]);  grid on;

subplot(3,1,2);
plot(t_mem, y_membrane, '-', 'Color', clr_wave, 'LineWidth', 0.5);
xlabel('Time [s]');  ylabel('Amplitude');
title('Full membrane decay (3.0s)');
grid on;  axis tight;

subplot(3,1,3);
N_fft  = 2^nextpow2(N_mem);
Y_mem  = 20*log10(abs(fft(y_membrane, N_fft)) + 1e-12);
Y_mem  = Y_mem(1:N_fft/2+1) - max(Y_mem);
f_plot = (0:N_fft/2) * f_s / N_fft;
plot(f_plot/1000, Y_mem, '-', 'Color', clr_spec, 'LineWidth', 0.8);
hold on;
for i = 1:n_modes
    xline(f_modes(i)/1000, '--', sprintf('%.0fHz', f_modes(i)), ...
          'Color', clr_modal, 'LineWidth', 0.8, 'FontSize', 7);
end
xlabel('Frequency [kHz]');  ylabel('Magnitude [dB]');
title('Membrane spectrum with modal frequencies marked');
xlim([0 2]);  ylim([-60 5]);  grid on;

sgtitle('Mridangam — Step 6 Thoppi membrane (corrected geometry)', 'FontSize', 13);

save_all_figures('Step6_Thoppi');   % <-- saves all figures

fprintf('\nStep 6 complete.\n');
fprintf('Changes from previous version:\n');
fprintf('  r_membrane   : 100mm  ->  62.5mm  (measured)\n');
fprintf('  h_membrane   : not modelled  ->  1.3mm goatskin\n');
fprintf('  Annular ring : not modelled  ->  buffalo hide damper\n');
fprintf('  f_fundamental: 159.5 Hz dry (EASRA), 90.7 Hz wet (water model)\n');
fprintf('  f_target_wet : 64.0 Hz internal target (64%% coverage correction)\n');
fprintf('  Decay rates  : material only  ->  material + annular contact\n');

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