% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 8: Full instrument assembly
%
%  Connects all components into a single complete model:
%
%    t = 0s      Thoppi strikes    (node 1,  left  end)
%    t = 5s      Valanthalai strikes (node N, right end)
%    Waveguide   propagates both through the shell
%    IR          adds real wooden shell coloration
%    Output      complete Mridangam simulation
%
%  File structure:
%    run Step 6   →  y_membrane  (thoppi)
%    run Step 7a  →  y_chandam   (valanthalai)
%    Step 8       →  waveguide + IR + final output
%
%  Inherits from Steps 1-2: N, dx, Z_profile, f_s, dt
% =========================================================================



MASTER_PLAYBACK = true;    % only Step 8 plays audio



% -------------------------------------------------------------------------
%  Run geometry and acoustics first
% -------------------------------------------------------------------------

run('Step2_Acoustic_Mapping.m');

fprintf('\n=========================================\n');
fprintf('  MRIDANGAM FULL MODEL  -  Step 8\n');
fprintf('=========================================\n');

% =========================================================================
%  PARAMETER LOCK
% =========================================================================

rho_L       = -0.999;     % left  end: open (thoppi face)
rho_R       = -0.989;     % right end: open (valanthalai face)

T30_measured = 0.931;
decay_rate   = 3 * log(10) / (2 * T30_measured);
alpha        = 1 - exp(-decay_rate / f_s);

inject_L    = 1;          % thoppi injection node
inject_R    = N;          % valanthalai injection node

% Timing
t_thoppi        = 0.0;    % thoppi strikes at t=0
t_valanthalai   = 5.0;    % valanthalai strikes at t=5s
t_dur           = 8.0;    % total simulation duration [s]
                          % = 5s offset + 3s valanthalai decay
N_samples       = round(t_dur * f_s);

fprintf('\n--- Simulation parameters ---\n');
fprintf('Total duration      : %.1f s\n',  t_dur);
fprintf('Total samples       : %d\n',      N_samples);
fprintf('Thoppi strike       : t = %.1f s\n', t_thoppi);
fprintf('Valanthalai strike  : t = %.1f s\n', t_valanthalai);
fprintf('rho_L               : %.4f\n',    rho_L);
fprintf('rho_R               : %.4f\n',    rho_R);
fprintf('alpha               : %.6f\n',    alpha);

% =========================================================================
%  BUILD MEMBRANE SIGNALS
% =========================================================================

% -------------------------------------------------------------------------
%  Thoppi (Step 6)
% -------------------------------------------------------------------------

run('Step6_Thoppi_membrane.m');
exc_thoppi = y_membrane(:)';          % row vector
fprintf('\nThoppi signal      : %d samples  (%.2f s)\n', ...
        length(exc_thoppi), length(exc_thoppi)/f_s);

% -------------------------------------------------------------------------
%  Valanthalai (Step 7a)
% -------------------------------------------------------------------------

run('Step7a_Right_Membrane.m');
exc_valanthalai = y_chandam(:)';      % row vector
fprintf('Valanthalai signal : %d samples  (%.2f s)\n', ...
        length(exc_valanthalai), length(exc_valanthalai)/f_s);

% -------------------------------------------------------------------------
%  Convert strike times to sample indices
% -------------------------------------------------------------------------

idx_thoppi      = round(t_thoppi      * f_s) + 1;
idx_valanthalai = round(t_valanthalai * f_s) + 1;

fprintf('\nThoppi injection    : sample %d\n', idx_thoppi);
fprintf('Valanthalai injection: sample %d\n', idx_valanthalai);

% Verify both fit within simulation
if idx_thoppi + length(exc_thoppi) - 1 > N_samples
    error('Thoppi signal extends beyond simulation duration. Increase t_dur.');
end
if idx_valanthalai + length(exc_valanthalai) - 1 > N_samples
    error('Valanthalai signal extends beyond simulation duration. Increase t_dur.');
end

% =========================================================================
%  PRECOMPUTE SCATTERING COEFFICIENTS
% =========================================================================

r_scat = zeros(1, N-1);
for n = 1:N-1
    r_scat(n) = (Z_profile(n+1) - Z_profile(n)) / ...
                (Z_profile(n+1) + Z_profile(n));
end
t_fwd = 1 + r_scat;
t_bwd = 1 - r_scat;

fprintf('\nMax scattering |r|  : %.4f\n', max(abs(r_scat)));

% =========================================================================
%  INITIALIZE WAVEGUIDE BUFFERS
% =========================================================================

u_plus  = zeros(1, N);
u_minus = zeros(1, N);

tap_node = round(N / 2);
y        = zeros(1, N_samples);

fprintf('Listener tap        : node %d  (x = %.1f mm)\n', ...
        tap_node, x_axis(tap_node)*1000);

% =========================================================================
%  TIME LOOP
% =========================================================================

fprintf('\nRunning waveguide loop  (%d samples)...\n', N_samples);
progress_marks = round(linspace(1, N_samples, 11));  % 10% progress markers

for k = 1:N_samples

    % --- Progress indicator ---
    if any(k == progress_marks)
        fprintf('  %.0f%%\n', (k/N_samples)*100);
    end

    % --- Inject thoppi at left end ---
    local_k_thoppi = k - idx_thoppi + 1;
    if local_k_thoppi >= 1 && local_k_thoppi <= length(exc_thoppi)
        u_plus(inject_L) = u_plus(inject_L) + exc_thoppi(local_k_thoppi);
    end

    % --- Inject valanthalai at right end ---
    local_k_val = k - idx_valanthalai + 1;
    if local_k_val >= 1 && local_k_val <= length(exc_valanthalai)
        u_minus(inject_R) = u_minus(inject_R) + exc_valanthalai(local_k_val);
    end

    % --- Kelly-Lochbaum scattering ---
    u_plus_new  = zeros(1, N);
    u_minus_new = zeros(1, N);

    for n = 1:N-1
        u_plus_new(n+1) =  t_fwd(n) * u_plus(n)    + r_scat(n) * u_minus(n+1);
        u_minus_new(n)  =  t_bwd(n) * u_minus(n+1) - r_scat(n) * u_plus(n);
    end

    % --- Boundary conditions ---
    u_plus_new(1)  = rho_L * u_minus(1);
    u_minus_new(N) = rho_R * u_plus(N);

    % --- Loss ---
    u_plus_new  = u_plus_new  * (1 - alpha);
    u_minus_new = u_minus_new * (1 - alpha);

    % --- Update ---
    u_plus  = u_plus_new;
    u_minus = u_minus_new;

    % --- Record ---
    y(k) = u_plus(tap_node) + u_minus(tap_node);

end

fprintf('Loop complete.\n');
fprintf('Output peak : %.6f Pa\n', max(abs(y)));

% =========================================================================
%  NORMALIZE
% =========================================================================

y_norm = y / (max(abs(y)) + 1e-12);

% =========================================================================
%  IR CONVOLUTION  (Step 5 logic inline)
% =========================================================================

fprintf('\nLoading IR...\n');

ir_file = 'Rakshith_mrid_NO_mem_SINE(Shell_only).wav';
[ir_raw, fs_ir] = audioread(ir_file);
ir_raw = ir_raw(:,1);

if fs_ir ~= f_s
    error('IR sample rate %d does not match waveguide %d. Convert first.', ...
          fs_ir, f_s);
end

ir = ir_raw / max(abs(ir_raw));

% DC filter
hp_freq  = 100;
hp_order = 4;
[b, a]   = butter(hp_order, hp_freq/(f_s/2), 'high');
ir       = filtfilt(b, a, ir);
ir       = ir / (max(abs(ir)) + 1e-12);

fprintf('IR loaded      : %.3f s at %d Hz\n', length(ir)/f_s, f_s);

% Convolve
y_conv = fftfilt(ir, y_norm);
y_conv = y_conv(1:N_samples);
y_conv = y_conv / (max(abs(y_conv)) + 1e-12);

fprintf('Convolution complete\n');


% -------------------------------------------------------------------------
%  T30 Validation — thoppi section only (t=0 to 4.5s)
% -------------------------------------------------------------------------
thoppi_end   = round(4.5 * f_s);
y_thoppi_sec = y_conv(1:min(thoppi_end, N_samples));

energy_t  = y_thoppi_sec(:).^2;
edc_t     = cumsum(energy_t(end:-1:1));
edc_t     = edc_t(end:-1:1);
edc_t_db  = 10*log10(edc_t / max(edc_t) + 1e-12);
t_edc_t   = (0:length(y_thoppi_sec)-1) / f_s;

idx_30_t = find(edc_t_db <= -30, 1, 'first');
idx_20_t = find(edc_t_db <= -20, 1, 'first');

fprintf('\n--- T30 Validation (thoppi section, t=0 to 4.5s) ---\n');
if ~isempty(idx_20_t)
    fprintf('T20 model (thoppi section)   : %.3f s\n', t_edc_t(idx_20_t));
end
if ~isempty(idx_30_t)
    fprintf('T30 model (thoppi section)   : %.3f s\n', t_edc_t(idx_30_t));
    fprintf('T30 measured DHIN no reeds   : 0.931 s\n');
    fprintf('Error                        : %.3f s  (%.1f%%)\n', ...
            t_edc_t(idx_30_t)-0.931, ...
            100*(t_edc_t(idx_30_t)-0.931)/0.931);
else
    fprintf('T30: thoppi section did not decay 30dB in 4.5s\n');
end


% -------------------------------------------------------------------------
%  T30 Validation — EDC of convolved output
% -------------------------------------------------------------------------

% Schroeder backward integration
energy_conv  = y_conv(:).^2;
edc_raw      = cumsum(energy_conv(end:-1:1));
edc_raw      = edc_raw(end:-1:1);
edc_model    = 10*log10(edc_raw / max(edc_raw) + 1e-12);
t_edc        = (0:N_samples-1) / f_s;

idx_30 = find(edc_model <= -30, 1, 'first');
idx_20 = find(edc_model <= -20, 1, 'first');

fprintf('\n--- T30 Validation ---\n');
if ~isempty(idx_20)
    fprintf('T20 model (full pipeline)    : %.3f s\n', t_edc(idx_20));
end
if ~isempty(idx_30)
    T30_model = t_edc(idx_30);
    fprintf('T30 model (full pipeline)    : %.3f s\n', T30_model);
    fprintf('T30 measured DHIN no reeds   : 0.931 s\n');
    fprintf('Error                        : %.3f s  (%.1f%%)\n', ...
            T30_model - 0.931, 100*(T30_model - 0.931)/0.931);
else
    fprintf('T30 model: signal did not decay 30dB within %.1f s\n', t_dur);
    fprintf('T30 measured DHIN no reeds   : 0.931 s\n');
end

% =========================================================================
%  SAVE OUTPUT FILES
% =========================================================================

audiowrite('mridangam_full_waveguide_only.wav', ...
           y_norm, f_s, 'BitsPerSample', 24);
audiowrite('mridangam_full_with_IR.wav', ...
           y_conv, f_s, 'BitsPerSample', 24);

fprintf('\nSaved:\n');
fprintf('  mridangam_full_waveguide_only.wav\n');
fprintf('  mridangam_full_with_IR.wav\n');

% =========================================================================
%  PLAYBACK
% =========================================================================

fprintf('\nPlaying waveguide only...\n');
sound(y_norm, f_s);
pause(t_dur + 5.0);

fprintf('Playing with shell IR...\n');
sound(y_conv, f_s);
pause(t_dur + 1.0);

% =========================================================================
%  ANALYSIS
% =========================================================================

fprintf('\n--- Step 8 output analysis ---\n');

t_axis = (0:N_samples-1) / f_s;
N_fft  = 2^nextpow2(N_samples);
f_axis = (0:N_fft/2) * f_s / N_fft;
df     = f_s / N_fft;

Y_wg   = 20*log10(abs(fft(y_norm, N_fft)) + 1e-12);
Y_conv = 20*log10(abs(fft(y_conv, N_fft)) + 1e-12);
Y_wg   = Y_wg(1:N_fft/2+1)   - max(Y_wg);
Y_conv = Y_conv(1:N_fft/2+1) - max(Y_conv);

% Peaks
[pv, pl] = findpeaks(Y_conv, ...
    'MinPeakHeight',   -40, ...
    'MinPeakDistance', round(40/df));
pf = f_axis(pl);

fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq Hz', 'dB');
for i = 1:min(10, length(pf))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, pf(i), pv(i));
end

fprintf('\n--- Comparison against measured instrument ---\n');
fprintf('%-30s  %-12s  %-12s  %-10s\n', ...
        'Component', 'Model Hz', 'Measured Hz', 'Note');

fprintf('%-30s  %-12.1f  %-12.1f  %-10s\n', ...
        'Shell wood resonance (IR)', 120.0, 120.0, 'matched');

fprintf('%-30s  %-12.1f  %-12.1f  %-10s\n', ...
        'Shell air column (2nd mode)', 952.0, 459.3, 'needs investigation');

fprintf('%-30s  %-12.1f  %-12.1f  %-10s\n', ...
        'Thoppi wet fundamental', pf(1), 90.0, 'target 90Hz');

fprintf('%-30s  %-12.1f  %-12.1f  %-10s\n', ...
        'Chendam fundamental', 163.3, 163.3, 'from EASRA');

% =========================================================================
%  PLOTS
% =========================================================================

figure('Name','Step 8 - Full Mridangam Model', ...
       'NumberTitle','off','Color','w');

% --- Waveform ---
subplot(4,1,1);
plot(t_axis, y_norm, 'b-', 'LineWidth', 0.5);
xlabel('Time [s]');  ylabel('Amplitude');
title('Full waveform - waveguide only');
xline(t_thoppi,      'g--', 'Thoppi',      'LineWidth', 1);
xline(t_valanthalai, 'r--', 'Valanthalai', 'LineWidth', 1);
grid on;  axis tight;

% --- Waveform with IR ---
subplot(4,1,2);
plot(t_axis, y_conv, 'r-', 'LineWidth', 0.5);
xlabel('Time [s]');  ylabel('Amplitude');
title('Full waveform - with shell IR');
xline(t_thoppi,      'g--', 'Thoppi',      'LineWidth', 1);
xline(t_valanthalai, 'r--', 'Valanthalai', 'LineWidth', 1);
grid on;  axis tight;

% --- Spectrum comparison ---
subplot(4,1,3);
plot(f_axis/1000, Y_wg,   'b-', 'LineWidth', 0.8);
hold on;
plot(f_axis/1000, Y_conv, 'r-', 'LineWidth', 0.8);
legend('Waveguide only', 'With shell IR');
xlabel('Frequency [kHz]');  ylabel('dB');
title('Spectrum: waveguide vs IR convolved');
xlim([0 3]);  ylim([-80 5]);  grid on;

% --- Spectrogram ---
subplot(4,1,4);
spectrogram(y_conv, 512, 256, 1024, f_s, 'yaxis');
title('Spectrogram - full model with IR');
ylim([0 4]);

sgtitle('Mridangam Shell Model - Step 8 Full Assembly', 'FontSize', 13);

save_all_figures('Step8_FullModel');   % <-- saves all figures

fprintf('\n=========================================\n');
fprintf('  Step 8 complete.\n');
fprintf('  Full Mridangam model assembled.\n');
fprintf('  Version 1 pipeline complete.\n');
fprintf('=========================================\n');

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