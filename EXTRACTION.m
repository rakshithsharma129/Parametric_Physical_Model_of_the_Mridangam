% =========================================================================
%  IR Analysis - Extract modal frequencies from EASRA measurements
% =========================================================================
clear; clc;
ir_files = {
'Rakshith_mrid_NO_mem_SINE(Shell_only).wav',
'Rakshith_mrid_L_mem_ON_SINE_ep_1.wav',
'Rakshith_mrid_R_mem_ON_SINE.wav',
'Rakshith_mrid_mem_ON_SINE_IR.wav',
'Rakshith_mrid_transducer_on_R_SINE.wav',
'Rakshith_mrid_transducer_on_L_SINE.wav'
};
labels = {
'Shell only',
'Shell + Thoppi',
'Shell + Chendam',
'Shell + Both membranes',
'Chendam membrane driven (no thoppi)',
'Thoppi membrane driven (both mem on)'
};
f_min = 100;
f_max = 3000;
peak_threshold = -30;
figure('Name','EASRA IR Analysis','NumberTitle','off','Color','w');
all_fundamentals = zeros(1, length(ir_files));
for f = 1:length(ir_files)
    [x, fs] = audioread(ir_files{f});
    x = x(:,1);
    onset = find(abs(x) > 0.1*max(abs(x)), 1, 'first');
if isempty(onset)
        onset = 1;
end
    x = x(onset:end);
    N_fft  = 2^nextpow2(length(x)) * 8;
    X      = fft(x, N_fft);
    X_mag  = abs(X(1:N_fft/2+1));
    X_db   = 20*log10(X_mag + 1e-12);
    X_db   = X_db - max(X_db);
    f_axis = (0:N_fft/2) * fs / N_fft;
    df     = fs / N_fft;
    f_mask           = f_axis >= f_min & f_axis <= f_max;
    X_masked         = X_db;
    X_masked(~f_mask) = -200;
    [pv, pl] = findpeaks(X_masked, ...
'MinPeakHeight',   peak_threshold, ...
'MinPeakDistance', round(20/df), ...
'SortStr',         'descend');
    pf = f_axis(pl);
    [pf, sidx] = sort(pf);
    pv = pv(sidx);
if ~isempty(pf)
        all_fundamentals(f) = pf(1);
end
    fprintf('\n=== %s ===\n', labels{f});
    fprintf('Sample rate : %d Hz\n', fs);
    fprintf('Duration    : %.3f s\n', length(x)/fs);
    fprintf('\nModal peaks:\n');
    fprintf('%-6s  %-10s  %-8s\n', 'Mode', 'Freq Hz', 'dB');
for i = 1:min(10, length(pf))
if i == 1
            fprintf('%-6d  %-10.1f  %-8.1f  <- FUNDAMENTAL\n', ...
                    i, pf(i), pv(i));
else
            fprintf('%-6d  %-10.1f  %-8.1f  ratio=%.3f\n', ...
                    i, pf(i), pv(i), pf(i)/pf(1));
end
end
    figure('Name', sprintf('EASRA IR - %s', labels{f}), ...
'NumberTitle','off','Color','w','Position',[0 0 1400 600]);
    plot(f_axis/1000, X_db, '-', 'Color', [0.0 0.9 0.8], 'LineWidth', 1.2);
    hold on;
if ~isempty(pf)
        plot(pf/1000, pv, 'rv', 'MarkerFaceColor','r', 'MarkerSize', 5);
for i = 1:min(6, length(pf))
            text(pf(i)/1000, pv(i)+1.5, sprintf('%.0f', pf(i)), ...
'FontSize', 6, 'HorizontalAlignment', 'center', 'Color', 'r');
end
end
    xlabel('Frequency [kHz]');
    ylabel('dB');
    title(labels{f}, 'FontSize', 9);
    xlim([0 3]);
    ylim([-60 5]);
    grid on;
    set(gca,'XScale','log');
    xlim([0.1 3]);
    xticks([0.1 0.2 0.5 1 2 3]);
    xticklabels({'100','200','500','1k','2k','3k'});
    xlabel('Frequency [Hz - log scale]','FontSize',11);
    ylabel('Magnitude [dB]','FontSize',11);
    title(labels{f},'FontSize',11);
end
sgtitle('EASRA IR Analysis - Rakshith Mridangam', 'FontSize', 12);

save_all_figures('EASRA_IR_Analysis');   % <-- saves all open figures

% -------------------------------------------------------------------------
%  Summary
% -------------------------------------------------------------------------
fprintf('\n=========================================\n');
fprintf('  SUMMARY\n');
fprintf('=========================================\n');
fprintf('Shell only fundamental              : %.1f Hz\n', all_fundamentals(1));
fprintf('Shell + Thoppi fundamental          : %.1f Hz\n', all_fundamentals(2));
fprintf('Shell + Chendam fundamental         : %.1f Hz\n', all_fundamentals(3));
fprintf('Full instrument fundamental         : %.1f Hz\n', all_fundamentals(4));
fprintf('Chendam membrane fundamental        : %.1f Hz\n', all_fundamentals(5));
fprintf('Thoppi membrane fundamental         : %.1f Hz\n', all_fundamentals(6));
fprintf('\n');
fprintf('Set in Step 6  →  f_fundamental = %.1f\n', all_fundamentals(6));
fprintf('Set in Step 7a →  f_fundamental = %.1f\n', all_fundamentals(5));
fprintf('Set in Step 5  →  use IR file: %s\n', ir_files{1});
fprintf('=========================================\n');
% -------------------------------------------------------------------------
%  Corrected fundamental extraction
%  Excludes shell mode at 120 Hz from membrane measurements
% -------------------------------------------------------------------------
fprintf('\n--- Corrected membrane fundamentals ---\n');
fprintf('(Excludes 120 Hz shell mode)\n\n');
shell_mode = 120.0;
shell_tolerance = 15;
for f = 5:6
    [x, fs] = audioread(ir_files{f});
    x = x(:,1);
    onset = find(abs(x) > 0.1*max(abs(x)), 1, 'first');
if isempty(onset); onset = 1; end
    x = x(onset:end);
    N_fft  = 2^nextpow2(length(x)) * 8;
    X      = fft(x, N_fft);
    X_db   = 20*log10(abs(X(1:N_fft/2+1)) + 1e-12);
    X_db   = X_db - max(X_db);
    f_axis = (0:N_fft/2) * fs / N_fft;
    df     = fs / N_fft;
    f_mask = f_axis >= 120 & f_axis <= 370;
    shell_mask = abs(f_axis - shell_mode) < shell_tolerance;
    f_mask = f_mask & ~shell_mask;
    X_masked = X_db;
    X_masked(~f_mask) = -200;
    [pv, pl] = findpeaks(X_masked, ...
'MinPeakHeight',   -25, ...
'MinPeakDistance', round(15/df), ...
'SortStr',         'descend');
    pf = f_axis(pl);
    [pf, sidx] = sort(pf);
    pv = pv(sidx);
if ~isempty(pv)
        [~, strongest] = max(pv);
        mem_fundamental = pf(strongest);
else
        mem_fundamental = NaN;
end
    fprintf('%s\n', labels{f});
    fprintf('  Peaks (shell mode excluded):\n');
for i = 1:min(6, length(pf))
        marker = '';
if i == strongest; marker = '  <- USE THIS'; end
        fprintf('  %.1f Hz  %.1f dB%s\n', pf(i), pv(i), marker);
end
    fprintf('  Membrane fundamental : %.1f Hz\n\n', mem_fundamental);
if f == 5
    mem_fund_chendam = mem_fundamental;
elseif f == 6
    mem_fund_thoppi  = mem_fundamental;
end
end
fprintf('=========================================\n');
fprintf('CORRECTED VALUES FOR MODEL:\n');
fprintf('Step 6  f_fundamental = %.1f  (thoppi, from IR6)\n',  mem_fund_thoppi);
fprintf('Step 7a f_fundamental = %.1f  (chendam, from IR5)\n', mem_fund_chendam);
fprintf('=========================================\n');

function save_all_figures(prefix)
    figs = findall(0, 'Type', 'figure');
for i = 1:length(figs)
        fname = sprintf('%s_fig%d.png', prefix, figs(i).Number);
        exportgraphics(figs(i), fname, 'Resolution', 300);
        fprintf('Saved: %s\n', fname);
end
end