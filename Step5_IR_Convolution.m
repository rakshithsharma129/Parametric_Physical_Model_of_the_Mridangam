% =========================================================================
%  MRIDANGAM SHELL MODEL  -  Step 5: IR convolution
%
%  Inherits: y, y_norm, f_s, N_samples, t_dur
%  IR file must be at 44100 Hz mono WAV before running this step
% =========================================================================

run('Step4_Output.m');

fprintf('\n--- Step 5: IR convolution ---\n');




% -------------------------------------------------------------------------
%  SECTION 25 - Load IR
% -------------------------------------------------------------------------

ir_file = 'Rakshith_mrid_NO_mem_SINE(Shell_only).wav';
[ir_raw, fs_ir] = audioread(ir_file);
ir_raw = ir_raw(:,1);      % mono guarantee

fprintf('IR loaded      : %s\n',   ir_file);
fprintf('IR sample rate : %d Hz\n', fs_ir);
fprintf('IR duration    : %.3f s\n', length(ir_raw)/fs_ir);

% Verify sample rates match
if fs_ir ~= f_s
    error('IR sample rate (%d Hz) does not match waveguide (%d Hz). Convert the file first.', fs_ir, f_s);
end

% Normalise IR
ir = ir_raw / max(abs(ir_raw));




%==========================================================================

%==========================================================================


% Remove DC drift only - preserves all real shell modes including bass
hp_freq  = 30;
hp_order = 2;
[b, a]   = butter(hp_order, hp_freq/(f_s/2), 'high');
ir       = filtfilt(b, a, ir);
ir       = ir / (max(abs(ir)) + 1e-12);
fprintf('DC filter applied: %.0f Hz cutoff\n', hp_freq);

% -------------------------------------------------------------------------
%  SECTION 26 - Convolve
% -------------------------------------------------------------------------

y_conv = fftfilt(ir, y_norm);
y_conv = y_conv(1:N_samples);
y_conv = y_conv / (max(abs(y_conv)) + 1e-12);

fprintf('Convolution complete\n');

% -------------------------------------------------------------------------
%  SECTION 27 - Spectral comparison
% -------------------------------------------------------------------------

N_fft  = 2^nextpow2(N_samples);
f_axis = (0:N_fft/2) * f_s / N_fft;

Y_before = 20*log10(abs(fft(y_norm, N_fft)) + 1e-12);
Y_after  = 20*log10(abs(fft(y_conv, N_fft)) + 1e-12);
Y_before = Y_before(1:N_fft/2+1) - max(Y_before);
Y_after  = Y_after(1:N_fft/2+1)  - max(Y_after);

[peak_vals, peak_locs] = findpeaks(Y_after, ...
    'MinPeakHeight',   -40, ...
    'MinPeakDistance', round(50 / (f_s/N_fft)));
peak_freqs = f_axis(peak_locs);

fprintf('\nPeaks after convolution:\n');
fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq (Hz)', 'Level (dB)');
for i = 1:min(8, length(peak_freqs))
    fprintf('%-6d  %-10.1f  %-8.1f\n', i, peak_freqs(i), peak_vals(i));
end

% -------------------------------------------------------------------------
%  SECTION 28 - Play both versions
% -------------------------------------------------------------------------

% fprintf('\nPlaying waveguide only...\n');
% sound(y_norm, f_s);
% pause(t_dur + 0.5);

fprintf('Playing with shell IR...\n');
sound(y_conv, f_s);
pause(t_dur + 0.5);

% -------------------------------------------------------------------------
%  SECTION 29 - Save
% -------------------------------------------------------------------------

% audiowrite('mridangam_waveguide_only.wav', y_norm, f_s, 'BitsPerSample', 24);
% audiowrite('mridangam_with_shell_IR.wav',  y_conv, f_s, 'BitsPerSample', 24);
% 
% fprintf('\nSaved:\n');
% fprintf('  mridangam_waveguide_only.wav\n');
% fprintf('  mridangam_with_shell_IR.wav\n');

% -------------------------------------------------------------------------
%  SECTION 30 - Plots
% -------------------------------------------------------------------------

t_axis_plot = (0:N_samples-1) / f_s;

figure('Name','Step 5 - IR Convolution','NumberTitle','off','Color','w');

subplot(4,1,1);
t_ir = (0:length(ir)-1) / f_s;
plot(t_ir, ir, 'm-', 'LineWidth', 0.8);
xlabel('Time [s]');  ylabel('Amplitude');
title('Shell IR');
grid on;  axis tight;

subplot(4,1,2);
plot(t_axis_plot, y_norm, 'b-', 'LineWidth', 0.6);
hold on;
plot(t_axis_plot, y_conv, 'r-', 'LineWidth', 0.6);
xlabel('Time [s]');  ylabel('Amplitude');
title('Waveform: waveguide only (blue) vs with shell IR (red)');
legend('Waveguide only', 'With shell IR');
grid on;  axis tight;

subplot(4,1,3);
plot(f_axis/1000, Y_before, 'b-', 'LineWidth', 0.8);
hold on;
plot(f_axis/1000, Y_after,  'r-', 'LineWidth', 0.8);
xlabel('Frequency [kHz]');  ylabel('Magnitude [dB]');
title('Spectrum: waveguide only (blue) vs with shell IR (red)');
legend('Waveguide only', 'With shell IR');
xlim([0 6]);  ylim([-80 5]);
grid on;

subplot(4,1,4);
spectrogram(y_conv, 256, 128, 512, f_s, 'yaxis');
title('Spectrogram - with shell IR');
ylim([0 6]);

sgtitle('Mridangam shell - Step 5 IR convolution', 'FontSize', 13);

fprintf('\nStep 5 complete.\n');
fprintf('Pipeline complete: Geometry -> Waveguide -> IR convolution\n');
fprintf('Final output: mridangam_with_shell_IR.wav\n');


