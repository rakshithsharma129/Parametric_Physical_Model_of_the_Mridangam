% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 4: Output analysis
%
%  Inherits from Steps 1-3: y, y_norm, f_s, N_samples, t_axis, x_axis
%
%  This step answers three questions:
%    1. What frequencies is the shell resonating at?
%    2. How long does each mode sustain (decay time T60)?
%    3. Does the frequency content match a real Mridangam shell?
% =========================================================================

run('Step3_Waveguide_Loop.m');

fprintf('\n--- Step 4: Output analysis ---\n');

% -------------------------------------------------------------------------
%  SECTION 20 - Frequency analysis
% -------------------------------------------------------------------------

N_fft  = 2^nextpow2(N_samples);
Y      = fft(y_norm, N_fft);
Y_mag  = abs(Y(1:N_fft/2+1));
Y_db   = 20*log10(Y_mag + 1e-12);
Y_db   = Y_db - max(Y_db);

f_axis = (0:N_fft/2) * f_s / N_fft;
df     = f_s / N_fft;

fprintf('FFT points    : %d\n',   N_fft);
fprintf('Freq resoln   : %.3f Hz\n', df);

% -------------------------------------------------------------------------
%  SECTION 21 - Find resonant peaks
% -------------------------------------------------------------------------

threshold_db = -40;

[peak_vals, peak_locs] = findpeaks(Y_db, ...
    'MinPeakHeight',    threshold_db, ...
    'MinPeakDistance',  round(40/df));

peak_freqs = f_axis(peak_locs);

fprintf('\n--- Resonant peaks ---\n');
fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq (Hz)', 'Level (dB)');
for i = 1:min(10, length(peak_freqs))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, peak_freqs(i), peak_vals(i));
end

% -------------------------------------------------------------------------
%  SECTION 22 - Decay time (T60) estimation
% -------------------------------------------------------------------------

win_size = round(0.020 * f_s);
hop_size = round(0.005 * f_s);

n_frames = floor((N_samples - win_size) / hop_size) + 1;
E_env    = zeros(1, n_frames);
t_env    = zeros(1, n_frames);

for i = 1:n_frames
    idx       = (i-1)*hop_size + (1:win_size);
    E_env(i)  = sum(y_norm(idx).^2) / win_size;
    t_env(i)  = ((i-1)*hop_size + win_size/2) / f_s;
end

E_db = 10*log10(E_env + 1e-12);
E_db = E_db - max(E_db);

idx_60 = find(E_db <= -60, 1, 'first');
if ~isempty(idx_60)
    T60 = t_env(idx_60);
    fprintf('\nT60 decay time : %.3f s\n', T60);
else
    fprintf('\nT60 : signal has not decayed 60 dB within %.1f s\n', t_dur);
    T60 = t_dur;
end

idx_30 = find(E_db <= -30, 1, 'first');
if ~isempty(idx_30)
    T30 = t_env(idx_30) * 2;
    fprintf('T30 (x2)       : %.3f s  (extrapolated T60)\n', T30);
end

% -------------------------------------------------------------------------
%  Validation against measured instrument T30
% -------------------------------------------------------------------------
T30_measured_ref = 0.931;

% -------------------------------------------------------------------------
%  SECTION 23 - Compare to real Mridangam
% -------------------------------------------------------------------------

fprintf('\n--- Physical reference (real Mridangam shell) ---\n');
fprintf('Expected fundamental : 80 - 400 Hz\n');
fprintf('Expected T60         : 0.8 - 2.0 s\n');

if ~isempty(peak_freqs)
    f1 = peak_freqs(1);
    fprintf('Our fundamental      : %.1f Hz  ', f1);
    if f1 >= 150 && f1 <= 400
        fprintf('(in plausible range)\n');
    else
        fprintf('(outside expected range - check geometry or BC)\n');
    end
end

fprintf('Our T60              : %.3f s  ', T60);
if T60 < 0.3
    fprintf('(too short - reduce alpha or increase |rho_L|, |rho_R|)\n');
elseif T60 > 2.0
    fprintf('(too long  - increase alpha)\n');
else
    fprintf('(in plausible range)\n');
end

% -------------------------------------------------------------------------
%  SECTION 24 - Plots
% -------------------------------------------------------------------------

% ---- CHANGE COLORS HERE ONLY --------------------------------------------
clr_spec    = [0.20 0.80 1.00];   % bright cyan-blue — spectrum lines
clr_peaks   = [0.95 0.35 0.25];   % red              — peak markers (UNCHANGED)
clr_decay   = [0.35 0.95 0.45];   % green            — energy decay (UNCHANGED)
clr_peaktxt = [0.95 0.35 0.25];   % red              — peak labels  (UNCHANGED)
% -------------------------------------------------------------------------

figure('Name','Step 4 - Analysis','NumberTitle','off','Color','w');

% --- Plot 1: Full spectrum ------------------------------------------------
subplot(3,1,1);
plot(f_axis/1000, Y_db, '-', 'Color', clr_spec, 'LineWidth', 0.8);
hold on;
plot(peak_freqs/1000, peak_vals, 'v', ...
     'Color', clr_peaks, 'MarkerFaceColor', clr_peaks, 'MarkerSize', 6);
xlabel('Frequency  [kHz]');
ylabel('Magnitude  [dB]');
title('Frequency spectrum  (FFT of full output)');
xlim([0 6]);
ylim([-80 5]);
grid on;

for i = 1:min(5, length(peak_freqs))
    text(peak_freqs(i)/1000, peak_vals(i)+2, ...
         sprintf('%.0f Hz', peak_freqs(i)), ...
         'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', clr_peaktxt);
end

% --- Plot 2: Energy envelope (decay curve) --------------------------------
subplot(3,1,2);
plot(t_env, E_db, '-', 'Color', clr_decay, 'LineWidth', 1.5);
yline(-60, 'r--', 'T60', 'LineWidth', 1, 'LabelHorizontalAlignment', 'left');
yline(-30, 'y--', 'T30', 'LineWidth', 1, 'LabelHorizontalAlignment', 'left');
if ~isempty(idx_60)
    xline(T60, 'r:', sprintf('T60=%.2fs', T60), 'LineWidth', 1);
end
xlabel('Time  [s]');
ylabel('Energy  [dB]');
title('Energy decay envelope');
grid on;  axis tight;
ylim([-80 5]);

% --- Plot 3: Low-frequency zoom -------------------------------------------
subplot(3,1,3);
plot(f_axis/1000, Y_db, '-', 'Color', clr_spec, 'LineWidth', 1);
hold on;
plot(peak_freqs/1000, peak_vals, 'v', ...
     'Color', clr_peaks, 'MarkerFaceColor', clr_peaks, 'MarkerSize', 6);
xlabel('Frequency  [kHz]');
ylabel('Magnitude  [dB]');
title('Spectrum zoom  0 - 2 kHz  (fundamental and first harmonics)');
xlim([0 2]);
ylim([-60 5]);
grid on;

for i = 1:length(peak_freqs)
    if peak_freqs(i) <= 2000
        text(peak_freqs(i)/1000, peak_vals(i)+2, ...
             sprintf('%.0f Hz', peak_freqs(i)), ...
             'FontSize', 8, 'HorizontalAlignment', 'center', 'Color', clr_peaktxt);
    end
end

sgtitle('Mridangam shell - Step 4 output analysis', 'FontSize', 13);

save_all_figures('Step4_Analysis');   % <-- saves all figures

fprintf('\nStep 4 complete. Ready for Step 5 - IR convolution.\n');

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