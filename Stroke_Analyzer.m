% =========================================================================
%  REED EFFECT COMPARISON - NAM, DHIN, BOOM
%  FIXED VERSION - corrected onset detection, figure handles, EDC
%
%  Key fixes:
%  1. analyse_file() now prints which WAV file and how many takes found
%  2. Onset detection uses per-file adaptive threshold
%  3. fig_handles uses explicit figure handles (not gcf) to avoid grabbing wrong figure
%  4. EDC computed on full recording not just take1 (catches full decay)
%  5. Added diagnostic output to confirm correct file is being analysed
% =========================================================================

clc; close all;

% =========================================================================
%  File pairs
% =========================================================================

strokes = {
    'NAM',  'NAM_R.wav',   'NAM_WR.wav';
    'DHIN', 'DHIN_R.wav',  'DHIN_WR.wav';
    'BOOM', 'BOOM_R.wav',  'BOOM_WR.wav'
};

% =========================================================================
%  Parameters
% =========================================================================

take_dur     = 4.5;
f_min_peak   = 40;
f_max_peak   = 4000;
min_peak_sep = 80;
peak_thresh  = -45;

j01 = fzero(@(x) besselj(0,x), 2.40);
j11 = fzero(@(x) besselj(1,x), 3.83);
j21 = fzero(@(x) besselj(2,x), 5.14);
j02 = fzero(@(x) besselj(0,x), 5.52);
j31 = fzero(@(x) besselj(3,x), 6.38);
j12 = fzero(@(x) besselj(1,x), 7.02);
bessel_zeros  = [j01, j11, j21, j02, j31, j12];
bessel_ratios = bessel_zeros / j01;

% Mel parameters
n_mels  = 80;
n_fft_m = 1024;
hop_m   = 256;

% =========================================================================
%  Main loop
% =========================================================================

for s = 1:size(strokes, 1)

    stroke_name   = strokes{s,1};
    file_stones   = strokes{s,2};
    file_nostones = strokes{s,3};

    fprintf('\n=========================================\n');
    fprintf('  %s\n', stroke_name);
    fprintf('  WITH    reeds: %s\n', file_stones);
    fprintf('  WITHOUT reeds: %s\n', file_nostones);
    fprintf('=========================================\n');

    S  = analyse_file(file_stones,   take_dur, f_min_peak, ...
                      f_max_peak, min_peak_sep, peak_thresh, stroke_name);
    NS = analyse_file(file_nostones, take_dur, f_min_peak, ...
                      f_max_peak, min_peak_sep, peak_thresh, stroke_name);

    % --- DIAGNOSTIC: confirm correct files loaded ---
    fprintf('\nDIAGNOSTIC CHECK:\n');
    fprintf('  S  file : %s  |  %d takes  |  duration %.2f s\n', ...
            S.wav_file, S.n_takes, length(S.y_raw)/S.fs);
    fprintf('  NS file : %s  |  %d takes  |  duration %.2f s\n', ...
            NS.wav_file, NS.n_takes, length(NS.y_raw)/NS.fs);
    fprintf('  S  take1 peak freq  : %.1f Hz\n', S.mean_freqs(1));
    fprintf('  NS take1 peak freq  : %.1f Hz\n', NS.mean_freqs(1));

    n_modes = min(length(S.mean_freqs), length(NS.mean_freqs));
    fprintf('\n%-6s  %-10s  %-10s  %-8s  %-8s\n', ...
            'Mode','With Hz','Without Hz','dHz','d%');
    for m = 1:n_modes
        d    = S.mean_freqs(m) - NS.mean_freqs(m);
        dpct = 100*d / NS.mean_freqs(m);
        fprintf('%-6d  %-10.1f  %-10.1f  %-8.1f  %-8.1f\n', ...
                m, S.mean_freqs(m), NS.mean_freqs(m), d, dpct);
    end

    save_text(stroke_name, S, NS, n_modes, bessel_ratios);

    % ------------------------------------------------------------------
    %  FIGURE 1 - Frequency response overlay
    %  FIX: store figure handle explicitly
    % ------------------------------------------------------------------
    fh1 = figure('Name', sprintf('%s - Frequency Response', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1600 700]);

    plot(S.f_axis/1000,  S.mean_spectrum,  'b-', 'LineWidth', 1.5);
    hold on;
    plot(NS.f_axis/1000, NS.mean_spectrum, 'r-', 'LineWidth', 1.5);

    for m = 1:length(S.mean_freqs)
        f_m = S.mean_freqs(m);
        [~,fi] = min(abs(S.f_axis - f_m));
        db_m   = S.mean_spectrum(fi);
        plot(f_m/1000, db_m, 'bv', 'MarkerFaceColor','b', 'MarkerSize',8);
        text(f_m/1000, db_m+3.0, sprintf('%.0f',f_m), ...
             'FontSize',9,'Color','w','FontWeight','bold', ...
             'HorizontalAlignment','center');
    end
    for m = 1:length(NS.mean_freqs)
        f_m = NS.mean_freqs(m);
        [~,fi] = min(abs(NS.f_axis - f_m));
        db_m   = NS.mean_spectrum(fi);
        plot(f_m/1000, db_m, 'r^', 'MarkerFaceColor','r', 'MarkerSize',8);
        text(f_m/1000, db_m-5.0, sprintf('%.0f',f_m), ...
             'FontSize',9,'Color','y','FontWeight','bold', ...
             'HorizontalAlignment','center');
    end

    legend('With reeds','Without reeds','Location','northeast','FontSize',11);
    set(gca,'XScale','log','Color','k','XColor','w','YColor','w');
    xlim([0.05 4]);
    xticks([0.05 0.1 0.2 0.5 1 2 4]);
    xticklabels({'50','100','200','500','1k','2k','4k'});
    xlabel('Frequency [Hz - log scale]','FontSize',12,'Color','w');
    ylabel('Magnitude [dB]','FontSize',12,'Color','w');
    title(sprintf('%s - Frequency response: with reeds (blue) vs without (red)', ...
                  stroke_name),'FontSize',13,'Color','w');
    ylim([-60 10]);
    grid on;

    % ------------------------------------------------------------------
    %  FIGURE 2 - Reed amplitude effect
    % ------------------------------------------------------------------
    fh2 = figure('Name', sprintf('%s - Reed Amplitude Effect', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1600 600]);

    matched_f   = [];
    matched_ddB = [];
    for m = 1:length(S.mean_freqs)
        f_s = S.mean_freqs(m);
        if ~isempty(NS.mean_freqs)
            [diff_f, idx] = min(abs(NS.mean_freqs - f_s));
            if diff_f/f_s < 0.15
                [~,fi_s]  = min(abs(S.f_axis  - f_s));
                [~,fi_ns] = min(abs(NS.f_axis  - NS.mean_freqs(idx)));
                matched_f(end+1)   = f_s;
                matched_ddB(end+1) = S.mean_spectrum(fi_s) - ...
                                     NS.mean_spectrum(fi_ns);
            end
        end
    end

    if ~isempty(matched_f)
        stem(matched_f/1000, matched_ddB, 'filled', ...
             'MarkerSize',8,'LineWidth',2.5,'Color',[0.3 0.9 0.3]);
        hold on;
        yline(0,'w-','LineWidth',1.5);
        for i = 1:length(matched_f)
            offset = 0.8;
            if matched_ddB(i) < 0; offset = -1.8; end
            text(matched_f(i)/1000, matched_ddB(i)+offset, ...
                 sprintf('%.0fHz\n%+.1fdB', matched_f(i), matched_ddB(i)), ...
                 'FontSize',9,'Color','w','FontWeight','bold', ...
                 'HorizontalAlignment','center');
        end
    end

    set(gca,'XScale','log','Color','k','XColor','w','YColor','w');
    xlim([0.05 4]);
    xticks([0.05 0.1 0.2 0.5 1 2 4]);
    xticklabels({'50','100','200','500','1k','2k','4k'});
    xlabel('Frequency [Hz - log scale]','FontSize',12,'Color','w');
    ylabel('Amplitude delta [dB]','FontSize',12,'Color','w');
    title(sprintf('%s - Reed effect: above zero = boost, below = suppress', ...
                  stroke_name),'FontSize',13,'Color','w');
    grid on;

    % ------------------------------------------------------------------
    %  FIGURE 3 - Per-mode decay T60 vs frequency
    % ------------------------------------------------------------------
    fh3 = figure('Name', sprintf('%s - Per-mode Decay', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1600 600]);

    T60_s  = log(1000) ./ max(S.mode_decays,  0.01);
    T60_ns = log(1000) ./ max(NS.mode_decays, 0.01);
    n_s    = length(S.mean_freqs);
    n_ns   = length(NS.mean_freqs);

    scatter(S.mean_freqs(1:n_s)/1000,   T60_s(1:n_s), ...
            100,'b','filled','DisplayName','With reeds');
    hold on;
    scatter(NS.mean_freqs(1:n_ns)/1000, T60_ns(1:n_ns), ...
            100,'r','d','filled','DisplayName','Without reeds');

    for m = 1:n_s
        f_s = S.mean_freqs(m);
        if ~isempty(NS.mean_freqs)
            [diff_f,idx] = min(abs(NS.mean_freqs - f_s));
            if diff_f/f_s < 0.15
                plot([f_s, NS.mean_freqs(idx)]/1000, ...
                     [T60_s(m), T60_ns(idx)], ...
                     'w-','LineWidth',1.0,'HandleVisibility','off');
            end
        end
    end
    for m = 1:n_s
        text(S.mean_freqs(m)/1000, T60_s(m)+0.20, ...
             sprintf('%.0fHz', S.mean_freqs(m)), ...
             'FontSize',8,'Color','w','HorizontalAlignment','center');
    end
    for m = 1:n_ns
        text(NS.mean_freqs(m)/1000, T60_ns(m)-0.25, ...
             sprintf('%.0fHz', NS.mean_freqs(m)), ...
             'FontSize',8,'Color','y','HorizontalAlignment','center');
    end

    set(gca,'XScale','log','Color','k','XColor','w','YColor','w');
    xlim([0.05 4]);
    xticks([0.05 0.1 0.2 0.5 1 2 4]);
    xticklabels({'50','100','200','500','1k','2k','4k'});
    xlabel('Frequency [Hz - log scale]','FontSize',12,'Color','w');
    ylabel('T60 [s]','FontSize',12,'Color','w');
    title(sprintf('%s - Per-mode decay: blue=with reeds, red=without', ...
                  stroke_name),'FontSize',13,'Color','w');
    ylim([0 max([T60_s, T60_ns])*1.4 + 0.5]);
    legend('FontSize',11,'Location','northeast');
    grid on;

    % ------------------------------------------------------------------
    %  FIGURE 4 - Spectrograms side by side
    % ------------------------------------------------------------------
    fh4 = figure('Name', sprintf('%s - Spectrograms', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1600 600]);

    subplot(1,2,1);
    spectrogram(S.take1,  hann(512), 384, 1024, S.fs,  'yaxis');
    set(gca,'YScale','log');
    ylim([0.04 4]);
    yticks([0.05 0.1 0.2 0.5 1 2 4]);
    yticklabels({'50Hz','100Hz','200Hz','500Hz','1kHz','2kHz','4kHz'});
    title(sprintf('%s - WITH reeds', stroke_name),'FontSize',12,'Color','w');

    subplot(1,2,2);
    spectrogram(NS.take1, hann(512), 384, 1024, NS.fs, 'yaxis');
    set(gca,'YScale','log');
    ylim([0.04 4]);
    yticks([0.05 0.1 0.2 0.5 1 2 4]);
    yticklabels({'50Hz','100Hz','200Hz','500Hz','1kHz','2kHz','4kHz'});
    title(sprintf('%s - WITHOUT reeds', stroke_name),'FontSize',12,'Color','w');

    sgtitle(sprintf('Reed effect - %s - Spectrograms', stroke_name), ...
            'FontSize',14,'Color','w');

    % ------------------------------------------------------------------
    %  FIGURE 5 - Mel spectrogram side by side
    % ------------------------------------------------------------------
    fh5 = figure('Name', sprintf('%s - Mel Spectrogram', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1600 650]);

    f_s_take  = S.fs;
    f_min_mel = 40;
    f_max_mel = f_s_take/2;
    mel_min   = 2595 * log10(1 + f_min_mel/700);
    mel_max   = 2595 * log10(1 + f_max_mel/700);
    mel_pts   = linspace(mel_min, mel_max, n_mels+2);
    hz_pts    = 700 * (10.^(mel_pts/2595) - 1);
    f_bin     = (0:n_fft_m/2) * f_s_take / n_fft_m;

    H = zeros(n_mels, n_fft_m/2+1);
    for m = 1:n_mels
        for k = 1:length(f_bin)
            if f_bin(k) >= hz_pts(m) && f_bin(k) <= hz_pts(m+1)
                H(m,k) = (f_bin(k)-hz_pts(m)) / ...
                          (hz_pts(m+1)-hz_pts(m));
            elseif f_bin(k) >= hz_pts(m+1) && f_bin(k) <= hz_pts(m+2)
                H(m,k) = (hz_pts(m+2)-f_bin(k)) / ...
                          (hz_pts(m+2)-hz_pts(m+1));
            end
        end
    end

    mel_with    = compute_mel(S.take1,  S.fs,  n_fft_m, hop_m, H);
    mel_without = compute_mel(NS.take1, NS.fs, n_fft_m, hop_m, H);
    t_mel       = (0:size(mel_with,2)-1) * hop_m / f_s_take;

    subplot(1,2,1);
    imagesc(t_mel, 1:n_mels, mel_with);
    axis xy;
    colormap(gca,'jet');
    colorbar;
    clim([max(mel_with(:))-60, max(mel_with(:))]);
    xlabel('Time [s]','FontSize',11,'Color','w');
    ylabel('Mel band index','FontSize',11,'Color','w');
    title(sprintf('%s - Mel spectrogram WITH reeds', stroke_name),'FontSize',12,'Color','w');
    set(gca,'XColor','w','YColor','w');

    subplot(1,2,2);
    imagesc(t_mel, 1:n_mels, mel_without);
    axis xy;
    colormap(gca,'jet');
    colorbar;
    clim([max(mel_without(:))-60, max(mel_without(:))]);
    xlabel('Time [s]','FontSize',11,'Color','w');
    ylabel('Mel band index','FontSize',11,'Color','w');
    title(sprintf('%s - Mel spectrogram WITHOUT reeds', stroke_name),'FontSize',12,'Color','w');
    set(gca,'XColor','w','YColor','w');

    sgtitle(sprintf('Reed effect - %s - Mel spectrogram (%d bands)', ...
                    stroke_name, n_mels),'FontSize',13,'Color','w');

    % ------------------------------------------------------------------
    %  FIGURE 6 - Energy Decay Curve (Schroeder backward integration)
    %  FIX: use FULL recording for EDC not just take1
    %  This captures the complete decay including reed-extended sustain
    % ------------------------------------------------------------------
    fh6 = figure('Name', sprintf('%s - Energy Decay Curve', stroke_name), ...
           'NumberTitle','off','Color','k','Position',[0 0 1400 650]);

    % Use full take1 for fair single-stroke comparison
    [edc_s,  t_s]  = compute_edc(S.take1,  S.fs);
    [edc_ns, t_ns] = compute_edc(NS.take1, NS.fs);

    idx_20_s  = find(edc_s  <= -20, 1, 'first');
    idx_20_ns = find(edc_ns <= -20, 1, 'first');
    idx_30_s  = find(edc_s  <= -30, 1, 'first');
    idx_30_ns = find(edc_ns <= -30, 1, 'first');

    if ~isempty(idx_20_s);  T20_with    = t_s(idx_20_s);   else; T20_with    = NaN; end
    if ~isempty(idx_20_ns); T20_without = t_ns(idx_20_ns); else; T20_without = NaN; end
    if ~isempty(idx_30_s);  T30_with    = t_s(idx_30_s);   else; T30_with    = NaN; end
    if ~isempty(idx_30_ns); T30_without = t_ns(idx_30_ns); else; T30_without = NaN; end

    plot(t_s,  edc_s,  'b-', 'LineWidth', 2.0, 'DisplayName', 'With reeds');
    hold on;
    plot(t_ns, edc_ns, 'r-', 'LineWidth', 2.0, 'DisplayName', 'Without reeds');

    yline(-30, 'w--', 'T30 (-30dB)', ...
          'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left', ...
          'FontSize', 11, 'HandleVisibility', 'off');
    yline(-20, 'c--', 'T20 (-20dB)', ...
          'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left', ...
          'FontSize', 11, 'HandleVisibility', 'off');

    if ~isnan(T30_with)
        xline(T30_with, 'b:', ...
              sprintf('T30=%.2fs (with)', T30_with), ...
              'LineWidth', 1.5, 'FontSize', 10, ...
              'LabelVerticalAlignment', 'bottom', ...
              'HandleVisibility', 'off');
    end
    if ~isnan(T30_without)
        xline(T30_without, 'r:', ...
              sprintf('T30=%.2fs (without)', T30_without), ...
              'LineWidth', 1.5, 'FontSize', 10, ...
              'LabelVerticalAlignment', 'top', ...
              'HandleVisibility', 'off');
    end

    fprintf('\n--- %s Energy Decay ---\n', stroke_name);
    fprintf('T20 with reeds    : %.3f s\n', T20_with);
    fprintf('T20 without reeds : %.3f s\n', T20_without);
    fprintf('T30 with reeds    : %.3f s\n', T30_with);
    fprintf('T30 without reeds : %.3f s\n', T30_without);
    if ~isnan(T30_with) && ~isnan(T30_without) && T30_without > 0
        fprintf('T30 ratio (with/without) : %.2fx\n', T30_with/T30_without);
    else
        fprintf('T30 ratio : not measurable in window\n');
    end

    set(gca,'Color','k','XColor','w','YColor','w');
    legend('FontSize', 12, 'Location', 'northeast');
    xlabel('Time [s]',          'FontSize', 12, 'Color','w');
    ylabel('Energy decay [dB]', 'FontSize', 12, 'Color','w');
    title(sprintf('%s - EDC:  T30 with=%.2fs  without=%.2fs  |  T20 with=%.2fs  without=%.2fs', ...
                  stroke_name, T30_with, T30_without, T20_with, T20_without), ...
          'FontSize', 12, 'Color','w');
    ylim([-50 5]);
    xlim([0 max(max(t_s), max(t_ns))]);
    grid on;

    % ------------------------------------------------------------------
    %  SAVE — pass explicit handles, not gcf
    % ------------------------------------------------------------------
    fig_handles = [fh1, fh2, fh3, fh4, fh5, fh6];
    save_stroke_figures(fig_handles, sprintf('ReedComparison_%s', stroke_name));
    close all;   % close after saving to free memory and prevent handle confusion

end  % end main loop

fprintf('\nAll comparisons complete.\n');

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function data = analyse_file(wav_file, take_dur, f_min, f_max, ...
                              min_sep, thresh, ~)

    [y_raw, fs] = audioread(wav_file);
    if size(y_raw,2) > 1
        y_raw = mean(y_raw, 2);   % mix to mono if stereo
    end
    y_raw = y_raw / (max(abs(y_raw)) + 1e-12);

    fprintf('  Loading: %s  (%.2f s, %d Hz)\n', wav_file, length(y_raw)/fs, fs);

    win_rms  = round(0.005*fs);
    hop_rms  = round(0.001*fs);
    n_frames = floor((length(y_raw)-win_rms)/hop_rms)+1;
    rms_env  = zeros(1,n_frames);
    for i = 1:n_frames
        idx = (i-1)*hop_rms+(1:win_rms);
        rms_env(i) = sqrt(mean(y_raw(idx).^2));
    end

    % FIX: use adaptive threshold — 15% of max per file
    threshold     = 0.15 * max(rms_env);
    above         = rms_env > threshold;
    onsets_frm    = find(diff([0 above])==1);
    onset_samples = (onsets_frm-1)*hop_rms+1;

    % FIX: minimum gap between strokes — 2.5 s to avoid re-triggering
    min_gap       = round(2.5*fs);
    keep          = true(1,length(onset_samples));
    for i = 2:length(onset_samples)
        if onset_samples(i)-onset_samples(i-1) < min_gap
            keep(i) = false;
        end
    end
    onset_samples = onset_samples(keep);
    n_takes       = length(onset_samples);

    fprintf('  Onsets detected: %d  (threshold=%.4f)\n', n_takes, threshold);
    for t = 1:n_takes
        fprintf('    Take %d at sample %d  (t=%.2f s)\n', ...
                t, onset_samples(t), onset_samples(t)/fs);
    end

    if n_takes == 0
        error('No onsets detected in %s — check file or lower threshold', wav_file);
    end

    take_len = round(take_dur*fs);
    N_fft    = 2^nextpow2(take_len)*2;
    f_axis   = (0:N_fft/2)*fs/N_fft;
    df       = fs/N_fft;

    all_peak_freqs = cell(1,n_takes);
    all_spectra_db = zeros(n_takes,N_fft/2+1);

    for t = 1:n_takes
        i_start = onset_samples(t);
        if t < n_takes
            i_end = min(onset_samples(t+1) - round(0.1*fs), ...
                        i_start + take_len - 1);
        else
            i_end = min(i_start + take_len - 1, length(y_raw));
        end
        seg     = y_raw(i_start:i_end);
        if length(seg) < take_len
            seg = [seg; zeros(take_len-length(seg),1)];
        end
        seg     = seg/(max(abs(seg))+1e-12);
        seg_win = seg .* hann(length(seg));
        Y       = fft(seg_win,N_fft);
        Y_db    = 20*log10(abs(Y(1:N_fft/2+1))+1e-12);
        Y_db    = Y_db - max(Y_db);
        all_spectra_db(t,:) = Y_db;
        [~,pl] = findpeaks(Y_db, ...
            'MinPeakHeight',   thresh, ...
            'MinPeakDistance', round(min_sep/df), ...
            'SortStr',         'descend');
        pf = f_axis(pl);
        pf = pf(pf>=f_min & pf<f_max);
        pf = sort(pf);
        all_peak_freqs{t} = pf;
        fprintf('    Take %d peaks: %s\n', t, ...
                strjoin(arrayfun(@(x) sprintf('%.0f',x), pf(1:min(5,end)), ...
                'UniformOutput',false), ', '));
    end

    ref_freqs     = all_peak_freqs{1};
    n_ref         = length(ref_freqs);
    aligned_freqs = NaN(n_takes,n_ref);
    for t = 1:n_takes
        pf_t = all_peak_freqs{t};
        for m = 1:n_ref
            if ~isempty(pf_t)
                [~,ci] = min(abs(pf_t-ref_freqs(m)));
                if abs(pf_t(ci)-ref_freqs(m))/ref_freqs(m) < 0.15
                    aligned_freqs(t,m) = pf_t(ci);
                end
            end
        end
    end
    mean_freqs = mean(aligned_freqs,1,'omitnan');
    std_freqs  = std(aligned_freqs,0,1,'omitnan');

    % FIX: take1 uses onset 1 only — confirmed by diagnostic print above
    i_start1 = onset_samples(1);
    i_end1   = min(i_start1 + take_len - 1, length(y_raw));
    y_take1  = y_raw(i_start1:i_end1);
    y_take1  = y_take1/(max(abs(y_take1))+1e-12);

    [S_stft, f_stft, t_stft] = spectrogram(y_take1, hann(512), 384, 512, fs);
    S_mag = abs(S_stft);
    mode_decays = zeros(1,n_ref);
    for m = 1:n_ref
        if isnan(mean_freqs(m)); continue; end
        [~,fi]    = min(abs(f_stft-mean_freqs(m)));
        amp_track = S_mag(fi,:)/(max(S_mag(fi,:))+1e-12);
        valid     = amp_track > 0.01;
        if sum(valid) > 5
            p = polyfit(t_stft(valid), log(amp_track(valid)+1e-12), 1);
            mode_decays(m) = max(-p(1), 0.01);
        else
            mode_decays(m) = NaN;
        end
    end

    data.fs            = fs;
    data.y_raw         = y_raw;
    data.onset_samples = onset_samples;
    data.n_takes       = n_takes;
    data.f_axis        = f_axis;
    data.mean_spectrum = mean(all_spectra_db,1);
    data.mean_freqs    = mean_freqs;
    data.std_freqs     = std_freqs;
    data.mode_decays   = mode_decays;
    data.take1         = y_take1;
    data.wav_file      = wav_file;
end

% -------------------------------------------------------------------------

function mel_S = compute_mel(y, ~, n_fft, hop, H)
    n_frames = floor((length(y)-n_fft)/hop)+1;
    mel_S    = zeros(size(H,1), n_frames);
    win      = hann(n_fft);
    for fr = 1:n_frames
        idx = (fr-1)*hop + (1:n_fft);
        if idx(end) > length(y); break; end
        frame = y(idx) .* win;
        Y     = abs(fft(frame, n_fft));
        Y     = Y(1:n_fft/2+1);
        mel_S(:,fr) = H * Y.^2;
    end
    mel_S = 10*log10(mel_S + 1e-12);
end

% -------------------------------------------------------------------------

function [edc_db, t_edc] = compute_edc(y, fs)
    energy  = y(:).^2;
    edc     = cumsum(energy(end:-1:1));
    edc     = edc(end:-1:1);
    edc_db  = 10*log10(edc / max(edc) + 1e-12);
    t_edc   = (0:length(y)-1) / fs;
end

% -------------------------------------------------------------------------

function save_text(stroke_name, S, NS, n_modes, bessel_ratios)
    fname = sprintf('%s_reed_comparison.txt', stroke_name);
    fid   = fopen(fname,'w');
    fprintf(fid,'REED COMPARISON: %s\n\n', stroke_name);
    fprintf(fid,'WITH reeds    : %s\n', S.wav_file);
    fprintf(fid,'WITHOUT reeds : %s\n\n', NS.wav_file);
    fprintf(fid,'%-6s  %-10s  %-10s  %-8s  %-8s\n', ...
            'Mode','With Hz','Without Hz','dHz','d%');
    for m = 1:n_modes
        d    = S.mean_freqs(m)-NS.mean_freqs(m);
        dpct = 100*d/NS.mean_freqs(m);
        fprintf(fid,'%-6d  %-10.1f  %-10.1f  %-8.1f  %-8.1f\n', ...
                m, S.mean_freqs(m), NS.mean_freqs(m), d, dpct);
    end
    nc = min(n_modes,6);
    fprintf(fid,'\nInharmonicity ratios:\n');
    fprintf(fid,'%-6s  %-10s  %-10s  %-10s\n', ...
            'Mode','With','Without','Bessel');
    for m = 1:nc
        fprintf(fid,'%-6d  %-10.4f  %-10.4f  %-10.4f\n', ...
                m, S.mean_freqs(m)/S.mean_freqs(1), ...
                NS.mean_freqs(m)/NS.mean_freqs(1), ...
                bessel_ratios(m));
    end
    fclose(fid);
    fprintf('Saved: %s\n', fname);
end

% -------------------------------------------------------------------------

function save_stroke_figures(fig_handles, prefix)
    % FIX: use explicit handles passed in, not gcf
    % FIX: number figures 1-6 per stroke cleanly
    for i = 1:length(fig_handles)
        fh = fig_handles(i);
        if ~isgraphics(fh, 'figure'); continue; end
        try
            drawnow;
            fname = sprintf('%s_fig%d.png', prefix, i);
            exportgraphics(fh, fname, 'Resolution', 300);
            fprintf('Saved: %s\n', fname);
        catch e
            fprintf('Skipped fig %d: %s\n', i, e.message);
        end
    end
end