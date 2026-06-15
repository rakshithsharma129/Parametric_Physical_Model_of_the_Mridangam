% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 7a: Chandam membrane  (Version 1)
%
%  Two-membrane system modelled as two independent modal synthesisers
%  summed with a physically derived coupling weight.
%
%  Physical structure:
%    Inner membrane: full circle r=70mm, karanai mass loading r=41mm
%    Outer membrane: annular ring, inner r=45mm, outer r=70mm
%    Coupling:       iron oxide stone contact, weight=0.011
%
%  Two stroke types:
%    Open stroke:   dead centre strike, no dampening, overexcited harmonics
%    Karanai stroke: strike on black patch at centre
%
%  Output: y_chandam - feeds into Step 3 at node N (right end)
% =========================================================================

run('Step2_Acoustic_Mapping.m');

fprintf('\n--- Step 7a: Chandam membrane (Version 1) ---\n');

% -------------------------------------------------------------------------
%  SECTION 38 - Geometry
% -------------------------------------------------------------------------

r_outer   = 0.0700;
r_perf    = 0.0450;
r_karanai = 0.0410;

fprintf('Outer membrane radius : %.1f mm\n', r_outer*1000);
fprintf('Perforation radius    : %.1f mm\n', r_perf*1000);
fprintf('Karanai radius        : %.1f mm\n', r_karanai*1000);

% -------------------------------------------------------------------------
%  SECTION 38b - Membrane material properties
% -------------------------------------------------------------------------

rho_leather    = 860.0;
h_inner        = 0.0012;
h_outer        = 0.0020;
sigma_inner    = rho_leather * h_inner;
sigma_outer    = rho_leather * h_outer;
thickness_ratio = sqrt(sigma_inner / sigma_outer);

fprintf('\n--- Membrane material properties ---\n');
fprintf('Inner thickness  : %.1f mm\n',   h_inner*1000);
fprintf('Outer thickness  : %.1f mm\n',   h_outer*1000);
fprintf('Inner sigma      : %.4f kg/m^2\n', sigma_inner);
fprintf('Outer sigma      : %.4f kg/m^2\n', sigma_outer);
fprintf('Thickness ratio  : %.4f\n',      thickness_ratio);
fprintf('Outer freq scale : %.4f  (thicker outer membrane lowers frequencies)\n', ...
        thickness_ratio);

% -------------------------------------------------------------------------
%  SECTION 39 - Bessel zeros
% -------------------------------------------------------------------------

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

% -------------------------------------------------------------------------
%  SECTION 40 - Stroke type selection
% -------------------------------------------------------------------------

stroke_type = 1;

if stroke_type == 1
    strike_pos    = 0.0;
    f_fundamental = 163.3;
    stroke_label  = 'Open stroke (dead centre)';
else
    strike_pos    = 0.3;
    f_fundamental = 200;
    stroke_label  = 'Karanai stroke';
end

fprintf('\nStroke type   : %s\n', stroke_label);
fprintf('Strike pos    : %.2f (normalised radius)\n', strike_pos);
fprintf('Fundamental   : %.1f Hz\n', f_fundamental);

% -------------------------------------------------------------------------
%  SECTION 41 - Inner membrane modal synthesis
% -------------------------------------------------------------------------

karanai_mass_ratio = (r_karanai / r_outer)^2;
karanai_factor     = 0.20 * karanai_mass_ratio;
centre_sensitivity = double(mode_m == 0);
f_raw_inner        = bessel_ratios * f_fundamental;
f_inner            = f_raw_inner .* (1 - karanai_factor * centre_sensitivity);

fprintf('\n--- Inner membrane (karanai loaded) ---\n');
fprintf('Karanai mass ratio : %.3f\n', karanai_mass_ratio);
fprintf('Karanai factor     : %.4f\n', karanai_factor);
fprintf('%-10s  %-10s  %-10s  %-8s\n', ...
        'Mode(m,n)', 'Raw Hz', 'Loaded Hz', 'Shift');
for i = 1:n_modes
    fprintf('(%d,%d)      %-10.2f  %-10.2f  %-8.2f\n', ...
            mode_m(i), mode_n(i), f_raw_inner(i), f_inner(i), ...
            f_inner(i)-f_raw_inner(i));
end

% -------------------------------------------------------------------------
%  SECTION 42 - Inner membrane amplitudes
% -------------------------------------------------------------------------

A_inner = zeros(1, n_modes);
for i = 1:n_modes
    if stroke_type == 1
        if mode_m(i) == 0
            A_inner(i) = 1.0;
        else
            A_inner(i) = 0.0;
        end
    else
        A_inner(i) = abs(besselj(mode_m(i), bessel_zeros(i) * strike_pos));
    end
end

n_penalty = exp(-0.8 * (mode_n - 1));
A_inner   = A_inner .* n_penalty;
if max(A_inner) > 0
    A_inner = A_inner / max(A_inner);
end

fprintf('\n--- Inner membrane amplitudes ---\n');
for i = 1:n_modes
    fprintf('(%d,%d)  f=%-8.1f  A=%.4f\n', ...
            mode_m(i), mode_n(i), f_inner(i), A_inner(i));
end

% -------------------------------------------------------------------------
%  SECTION 43 - Outer membrane (annular) modal synthesis
% -------------------------------------------------------------------------

k_ratio       = r_perf / r_outer;
blend_factor  = 0.15;
alpha_fixed   = pi / (1 - k_ratio);
alpha_free    = pi / (2 * (1 - k_ratio));
alpha_annular = alpha_fixed*(1-blend_factor) + alpha_free*blend_factor;

f_annular_factor      = alpha_annular / j01;
f_fundamental_annular = f_fundamental * f_annular_factor * thickness_ratio;
f_outer               = bessel_ratios * f_fundamental_annular;

fprintf('\n--- Outer membrane (annular + thickness corrected) ---\n');
fprintf('k ratio              : %.3f\n', k_ratio);
fprintf('Blend factor         : %.2f\n', blend_factor);
fprintf('Annular freq factor  : %.3f\n', f_annular_factor);
fprintf('Thickness correction : %.4f\n', thickness_ratio);
fprintf('Annular fundamental  : %.1f Hz  (before: %.1f Hz)\n', ...
        f_fundamental_annular, f_fundamental * f_annular_factor / thickness_ratio);
fprintf('Modal frequencies    : ');
fprintf('%.1f  ', f_outer(1:4));
fprintf('Hz\n');

A_outer = zeros(1, n_modes);
for i = 1:n_modes
    if stroke_type == 1
        r_strike_ann = r_perf / r_outer;
    else
        r_strike_ann = (r_perf + r_outer) / (2 * r_outer);
    end
    A_outer(i) = abs(besselj(mode_m(i), bessel_zeros(i) * r_strike_ann));
end

n_penalty_ann = exp(-0.8 * (mode_n - 1));
A_outer       = A_outer .* n_penalty_ann;
if max(A_outer) > 0
    A_outer = A_outer / max(A_outer);
end

% -------------------------------------------------------------------------
%  SECTION 44 - Decay rates
% -------------------------------------------------------------------------

T_fundamental_chandam = 0.5;
decay_01_ch    = 1 / T_fundamental_chandam;
decay_inner    = decay_01_ch .* bessel_ratios;
decay_outer    = decay_01_ch .* bessel_ratios * 3.0;

fprintf('\n--- Decay rates ---\n');
fprintf('T fundamental (chandam) : %.2f s\n', T_fundamental_chandam);

% -------------------------------------------------------------------------
%  SECTION 45 - Coupling weight
% -------------------------------------------------------------------------

stone_dia       = 0.0025;
stone_area      = pi * (stone_dia/2)^2;
karanai_circ    = 2 * pi * r_karanai;
stone_coverage  = 0.35;
n_stones        = round(karanai_circ / stone_dia * stone_coverage);
total_contact   = n_stones * stone_area;
membrane_area   = pi * r_outer^2;
coupling_weight = 0.18;

fprintf('\n--- Stone coupling ---\n');
fprintf('Estimated stones    : %d\n',    n_stones);
fprintf('Total contact area  : %.1f mm^2\n', total_contact*1e6);
fprintf('Membrane area       : %.1f mm^2\n', membrane_area*1e6);
fprintf('Coupling weight     : %.4f\n',  coupling_weight);

% -------------------------------------------------------------------------
%  SECTION 46 - Build membrane signals
% -------------------------------------------------------------------------

strike_dur     = 0.002;
strike_samples = round(strike_dur * f_s);
t_strike       = linspace(0, pi, strike_samples);
strike_env     = 0.5 * (1 - cos(t_strike));

t_dur_mem = 3.0;
N_mem     = round(t_dur_mem * f_s);
t_mem     = (0:N_mem-1) / f_s;

y_inner = zeros(1, N_mem);
for i = 1:n_modes
    y_inner = y_inner + A_inner(i) ...
              .* exp(-decay_inner(i) .* t_mem) ...
              .* sin(2*pi * f_inner(i) .* t_mem);
end
y_inner = conv(y_inner, strike_env, 'same');
y_inner = y_inner / (max(abs(y_inner)) + 1e-12);

y_outer = zeros(1, N_mem);
for i = 1:n_modes
    y_outer = y_outer + A_outer(i) ...
              .* exp(-decay_outer(i) .* t_mem) ...
              .* sin(2*pi * f_outer(i) .* t_mem);
end
y_outer = conv(y_outer, strike_env, 'same');
y_outer = y_outer / (max(abs(y_outer)) + 1e-12);

y_chandam = y_inner + coupling_weight * y_outer;
y_chandam = y_chandam / (max(abs(y_chandam)) + 1e-12);

fprintf('\nChandam signal built: %d samples (%.2f s)\n', N_mem, t_dur_mem);
fprintf('Inner fundamental : %.1f Hz\n', f_inner(1));
fprintf('Outer fundamental : %.1f Hz\n', f_outer(1));
fprintf('Coupling weight   : %.4f\n',    coupling_weight);

% -------------------------------------------------------------------------
%  SECTION 48 - Save individual files
% -------------------------------------------------------------------------

y_inner_norm   = y_inner(:)'   / (max(abs(y_inner))   + 1e-12);
y_outer_norm   = y_outer(:)'   / (max(abs(y_outer))   + 1e-12);
y_chandam_norm = y_chandam(:)' / (max(abs(y_chandam)) + 1e-12);

audiowrite('chandam_inner_membrane.wav',  y_inner_norm,   f_s, 'BitsPerSample', 24);
audiowrite('chandam_outer_membrane.wav',  y_outer_norm,   f_s, 'BitsPerSample', 24);
audiowrite('chandam_combined.wav',        y_chandam_norm, f_s, 'BitsPerSample', 24);

fprintf('\nSaved: inner / outer / combined WAV files\n');

% -------------------------------------------------------------------------
%  SECTION 48b - Sequence playback with gaps
% -------------------------------------------------------------------------

gap_duration = 1.0;
gap          = zeros(1, round(gap_duration * f_s));
y_sequence   = [y_inner_norm, gap, y_outer_norm, gap, y_chandam_norm];

if ~exist('MASTER_PLAYBACK', 'var')
    sound(y_sequence, f_s);
    fprintf('Playing: inner / outer / combined  (%.1fs gaps)\n', gap_duration);
end

audiowrite('chandam_sequence_with_gaps.wav', y_sequence, f_s, 'BitsPerSample', 24);
fprintf('Saved: chandam_sequence_with_gaps.wav\n');

% -------------------------------------------------------------------------
%  SECTION 48c - Frequency response analysis
% -------------------------------------------------------------------------

N_fft  = 2^nextpow2(N_mem) * 4;
f_plot = (0:N_fft/2) * f_s / N_fft;
df     = f_s / N_fft;

Y_inner   = fft(y_inner_norm,   N_fft);
Y_outer   = fft(y_outer_norm,   N_fft);
Y_chandam = fft(y_chandam_norm, N_fft);

Y_inner_db   = 20*log10(abs(Y_inner(1:N_fft/2+1))   + 1e-12);
Y_outer_db   = 20*log10(abs(Y_outer(1:N_fft/2+1))   + 1e-12);
Y_chandam_db = 20*log10(abs(Y_chandam(1:N_fft/2+1)) + 1e-12);

Y_inner_db   = Y_inner_db   - max(Y_inner_db);
Y_outer_db   = Y_outer_db   - max(Y_outer_db);
Y_chandam_db = Y_chandam_db - max(Y_chandam_db);

[pv_i, pl_i] = findpeaks(Y_inner_db,   'MinPeakHeight', -30, ...
                          'MinPeakDistance', round(30/df));
[pv_o, pl_o] = findpeaks(Y_outer_db,   'MinPeakHeight', -30, ...
                          'MinPeakDistance', round(30/df));
[pv_c, pl_c] = findpeaks(Y_chandam_db, 'MinPeakHeight', -30, ...
                          'MinPeakDistance', round(30/df));

pf_i = f_plot(pl_i);
pf_o = f_plot(pl_o);
pf_c = f_plot(pl_c);

fprintf('\n--- Inner membrane peaks ---\n');
fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq Hz', 'dB');
for i = 1:min(8, length(pf_i))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, pf_i(i), pv_i(i));
end

fprintf('\n--- Outer membrane peaks ---\n');
fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq Hz', 'dB');
for i = 1:min(8, length(pf_o))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, pf_o(i), pv_o(i));
end

fprintf('\n--- Combined chandam peaks ---\n');
fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq Hz', 'dB');
for i = 1:min(8, length(pf_c))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, pf_c(i), pv_c(i));
end

% ---- CHANGE COLORS HERE ONLY --------------------------------------------
clr_inner    = [0.20 0.80 1.00];   % bright cyan-blue  — inner membrane
clr_outer    = [0.95 0.35 0.25];   % red               — outer membrane (UNCHANGED)
clr_combined = [0.35 0.95 0.45];   % green             — combined (UNCHANGED)
clr_marker_i = [0.95 0.35 0.25];   % red               — inner peaks (UNCHANGED)
clr_marker_o = [0.35 0.95 0.45];   % green             — outer peaks (UNCHANGED)
clr_marker_c = [1.00 1.00 1.00];   % white             — combined peaks (UNCHANGED)
% -------------------------------------------------------------------------

figure('Name','Step 7a - Frequency Response', ...
       'NumberTitle','off','Color','w');

subplot(3,1,1);
plot(f_plot/1000, Y_inner_db, '-', 'Color', clr_inner, 'LineWidth', 0.8);
hold on;
plot(pf_i/1000, pv_i, 'v', 'Color', clr_marker_i, ...
     'MarkerFaceColor', clr_marker_i, 'MarkerSize', 6);
for i = 1:min(6, length(pf_i))
    text(pf_i(i)/1000, pv_i(i)+1.5, sprintf('%.0f', pf_i(i)), ...
         'FontSize', 7, 'HorizontalAlignment', 'center', 'Color', clr_marker_i);
end
xlabel('Frequency [kHz]');  ylabel('dB');
title('Inner membrane frequency response');
xlim([0 3]);  ylim([-60 5]);  grid on;

subplot(3,1,2);
plot(f_plot/1000, Y_outer_db, '-', 'Color', clr_outer, 'LineWidth', 0.8);
hold on;
plot(pf_o/1000, pv_o, 'v', 'Color', clr_marker_o, ...
     'MarkerFaceColor', clr_marker_o, 'MarkerSize', 6);
for i = 1:min(6, length(pf_o))
    text(pf_o(i)/1000, pv_o(i)+1.5, sprintf('%.0f', pf_o(i)), ...
         'FontSize', 7, 'HorizontalAlignment', 'center', 'Color', clr_marker_o);
end
xlabel('Frequency [kHz]');  ylabel('dB');
title('Outer membrane frequency response');
xlim([0 3]);  ylim([-60 5]);  grid on;

subplot(3,1,3);
plot(f_plot/1000, Y_inner_db,   '-', 'Color', clr_inner,    'LineWidth', 0.6);
hold on;
plot(f_plot/1000, Y_outer_db,   '-', 'Color', clr_outer,    'LineWidth', 0.6);
plot(f_plot/1000, Y_chandam_db, '-', 'Color', clr_combined, 'LineWidth', 1.2);
plot(pf_c/1000, pv_c, 'v', 'Color', clr_marker_c, ...
     'MarkerFaceColor', clr_marker_c, 'MarkerSize', 5);
for i = 1:min(6, length(pf_c))
    text(pf_c(i)/1000, pv_c(i)+1.5, sprintf('%.0f', pf_c(i)), ...
         'FontSize', 7, 'HorizontalAlignment', 'center', 'Color', clr_marker_c);
end
legend('Inner', 'Outer', 'Combined', 'Location', 'northeast');
xlabel('Frequency [kHz]');  ylabel('dB');
title('All three overlaid');
xlim([0 3]);  ylim([-60 5]);  grid on;

sgtitle('Chandam membrane frequency response analysis', 'FontSize', 12);

save_all_figures('Step7a_Chandam');   % <-- saves all figures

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