function results = run_equalizer(cfg)

%% 1. Load Audio & Enforce Mono / Nyquist >= 20 kHz
[x_orig, fs_orig] = audioread(cfg.filename);
if size(x_orig, 2) > 1
    x_orig = mean(x_orig, 2);
end

fs_work = fs_orig;
x = x_orig;
if fs_work <= 40000
    fprintf('Input fs (%d Hz) <= 40 kHz. Resampling working signal to 44100 Hz...\n', fs_work);
    [p_in, q_in] = rat(44100 / fs_work);
    x = resample(x, p_in, q_in);
    fs_work = 44100;
end

edges      = cfg.edges;
num_bands  = length(edges) - 1;
gains_dB   = cfg.gains_dB;
gains_lin  = 10 .^ (gains_dB / 20);
fn         = fs_work / 2;

if isempty(cfg.fs_out)
    fs_out = fs_work;
else
    fs_out = cfg.fs_out;
end

Rp_dB = 0.5;   % Chebyshev Type I passband ripple (dB)
Rs_dB = 40;    % Chebyshev Type II stopband attenuation (dB)

%% 2. Design Band Filters (Step 1)
filters = repmat(struct( ...
    'f_low', 0, 'f_high', 0, 'shape', '', ...
    'b', [], 'a', 1, 'z', [], 'p', [], 'k', 1, ...
    'sos', [], 'g', 1, 'order_actual', 0, 'is_stable', true), 1, num_bands);

fprintf('\n==============================================================\n');
fprintf(' Run: %s | %s | Order=%d | fs_work=%d Hz | fs_out=%d Hz\n', ...
    cfg.tag, cfg.filter_family, cfg.order, fs_work, fs_out);
fprintf('==============================================================\n');

for i = 1:num_bands
    f_low  = edges(i);
    f_high = edges(i + 1);
    filters(i).f_low  = f_low;
    filters(i).f_high = f_high;

    if f_low == 0
        shape = 'LPF';
        wn = f_high / fn;
    elseif f_high >= fn
        shape = 'HPF';
        wn = f_low / fn;
    else
        shape = 'BPF';
        wn = [f_low, f_high] / fn;
    end
    filters(i).shape = shape;

    if strcmpi(cfg.filter_family, 'FIR')
        N_fir = cfg.order;
        if strcmp(shape, 'HPF') && mod(N_fir, 2) ~= 0
            N_fir = N_fir + 1;
        end
        switch cfg.subtype
            case 1, win = hamming(N_fir + 1);  sub_name = 'Hamming';
            case 2, win = hann(N_fir + 1);     sub_name = 'Hanning';
            case 3, win = blackman(N_fir + 1); sub_name = 'Blackman';
        end
        if strcmp(shape, 'HPF')
            b = fir1(N_fir, wn, 'high', win);
        else
            b = fir1(N_fir, wn, win);
        end
        filters(i).b            = b;
        filters(i).a            = 1;
        filters(i).order_actual = length(b) - 1;
        filters(i).is_stable    = true;
    else
        if strcmp(shape, 'HPF')
            switch cfg.subtype
                case 1, [z, p, k] = butter(cfg.order, wn, 'high');        sub_name = 'Butterworth';
                case 2, [z, p, k] = cheby1(cfg.order, Rp_dB, wn, 'high'); sub_name = 'Chebyshev I';
                case 3, [z, p, k] = cheby2(cfg.order, Rs_dB, wn, 'high'); sub_name = 'Chebyshev II';
            end
        else
            switch cfg.subtype
                case 1, [z, p, k] = butter(cfg.order, wn);        sub_name = 'Butterworth';
                case 2, [z, p, k] = cheby1(cfg.order, Rp_dB, wn); sub_name = 'Chebyshev I';
                case 3, [z, p, k] = cheby2(cfg.order, Rs_dB, wn); sub_name = 'Chebyshev II';
            end
        end
        [sos, g] = manual_zp2sos(z, p, k);
        filters(i).z            = z;
        filters(i).p            = p;
        filters(i).k            = k;
        filters(i).sos          = sos;
        filters(i).g            = g;
        filters(i).order_actual = length(p);
        filters(i).is_stable    = all(abs(p) < 1);
    end

    fprintf('Band %2d (%5g - %5g Hz) | %-3s | Gain=%+5.1f dB | Eff. Order=%3d | Stable=%d\n', ...
        i, f_low, f_high, shape, gains_dB(i), filters(i).order_actual, filters(i).is_stable);
end

%% 3. Per-Band Filter Analysis Plots (Mag, Phase, Impulse, Step, Order, Pole-Zero)
nfft_resp = 4096;
if cfg.plot_per_band
    for i = 1:num_bands
        flt = filters(i);
        [H, f_hz] = compute_band_freqz(flt, cfg.filter_family, nfft_resp, fs_work);
        mag_dB    = 20 * log10(abs(H) + 1e-12);
        phase_deg = unwrap(angle(H)) * (180 / pi);

        if strcmpi(cfg.filter_family, 'FIR')
            N_resp = max(256, flt.order_actual + 50);
            imp_in = [1; zeros(N_resp - 1, 1)];
            stp_in = ones(N_resp, 1);
            h_imp  = filter(flt.b, 1, imp_in);
            s_stp  = filter(flt.b, 1, stp_in);
        else
            N_resp = 512;
            imp_in = [1; zeros(N_resp - 1, 1)];
            stp_in = ones(N_resp, 1);
            h_imp  = manual_sosfilt(flt.sos, flt.g, imp_in);
            s_stp  = manual_sosfilt(flt.sos, flt.g, stp_in);
        end
        n_idx = 0:(N_resp - 1);

        figure('Name', sprintf('%s - Band %d (%g-%g Hz)', cfg.tag, i, flt.f_low, flt.f_high), ...
               'NumberTitle', 'off', 'Position', [80 60 1150 680]);
        sgtitle(sprintf('%s | %s (%s) | Band %d: %g - %g Hz (%s) | Effective Order = %d', ...
            cfg.tag, cfg.filter_family, sub_name, i, flt.f_low, flt.f_high, flt.shape, flt.order_actual));

        % (1) Magnitude Response
        subplot(2, 3, 1);
        plot(f_hz / 1000, mag_dB, 'LineWidth', 1.2); grid on;
        xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
        title('Magnitude Response'); ylim([-100 10]); xlim([0 fn/1000]);

        % (2) Phase Response
        subplot(2, 3, 2);
        plot(f_hz / 1000, phase_deg, 'LineWidth', 1.2); grid on;
        xlabel('Frequency (kHz)'); ylabel('Phase (deg)');
        title('Phase Response (Unwrapped)'); xlim([0 fn/1000]);

        % (3) Impulse Response
        subplot(2, 3, 3);
        stem(n_idx, h_imp, 'Marker', 'none', 'LineWidth', 1.0); grid on;
        xlabel('Sample n'); ylabel('h[n]');
        title('Impulse Response');

        % (4) Step Response
        subplot(2, 3, 4);
        plot(n_idx, s_stp, 'LineWidth', 1.2); grid on;
        xlabel('Sample n'); ylabel('s[n]');
        title('Step Response');

        % (5) Pole-Zero Plot
        subplot(2, 3, 5);
        if strcmpi(cfg.filter_family, 'FIR')
            zplane(flt.b, 1);
        else
            zplane(flt.z, flt.p);
        end
        title('Pole-Zero Plot');

        subplot(2, 3, 6); axis off;
        info_txt = {
            sprintf('Filter Family : %s (%s)', cfg.filter_family, sub_name)
            sprintf('Band Index    : %d of %d', i, num_bands)
            sprintf('Band Edges    : %g Hz - %g Hz', flt.f_low, flt.f_high)
            sprintf('Topology      : %s', flt.shape)
            sprintf('User Order    : %d', cfg.order)
            sprintf('Effective Ord.: %d', flt.order_actual)
            sprintf('Applied Gain  : %+.2f dB (x%.3f)', gains_dB(i), gains_lin(i))
            sprintf('Stable        : %s', mat2str(flt.is_stable))
        };
        text(0.05, 0.5, info_txt, 'FontName', 'FixedWidth', 'FontSize', 10, 'VerticalAlignment', 'middle');
        title('Filter Summary');
    end
end

figure('Name', sprintf('%s - Filter Bank Overlay', cfg.tag), 'NumberTitle', 'off');
hold on; grid on;
H_sum = zeros(nfft_resp, 1);
legend_entries = cell(1, num_bands + 1);
for i = 1:num_bands
    [H, f_hz] = compute_band_freqz(filters(i), cfg.filter_family, nfft_resp, fs_work);
    H_scaled = gains_lin(i) * H;
    H_sum = H_sum + H_scaled;
    plot(f_hz / 1000, 20 * log10(abs(H_scaled) + 1e-12), 'LineWidth', 1.0);
    legend_entries{i} = sprintf('B%d (%g-%g Hz, %+gdB)', i, edges(i), edges(i+1), gains_dB(i));
end
plot(f_hz / 1000, 20 * log10(abs(H_sum) + 1e-12), 'k--', 'LineWidth', 1.8);
legend_entries{end} = 'Composite EQ Response';
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title(sprintf('%s: Multi-Band Magnitude Responses (%s - %s)', cfg.tag, cfg.filter_family, sub_name));
ylim([-60 25]); xlim([0 fn/1000]);
legend(legend_entries, 'Location', 'best');
hold off;

y_bands = zeros(length(x), num_bands);
y_eq    = zeros(length(x), 1);

for i = 1:num_bands
    if strcmpi(cfg.filter_family, 'FIR')
        yb = filter(filters(i).b, 1, x);
    else
        yb = manual_sosfilt(filters(i).sos, filters(i).g, x);
    end
    y_bands(:, i) = gains_lin(i) * yb;
    y_eq = y_eq + y_bands(:, i);
end

peak_val = max(abs(y_eq));
if peak_val > 0.99
    fprintf('Peak amplitude %.3f > 0.99; normalizing output to prevent clipping.\n', peak_val);
    y_eq_norm = 0.99 * (y_eq / peak_val);
else
    y_eq_norm = y_eq;
end

if fs_out ~= fs_work
    [p_out, q_out] = rat(fs_out / fs_work);
    y_out = resample(y_eq_norm, p_out, q_out);
    if max(abs(y_out)) > 0.99
        y_out = 0.99 * (y_out / max(abs(y_out)));
    end
else
    y_out = y_eq_norm;
end

%%  Compare Original vs. Processed in Time & Frequency Domains 
t_in  = (0:length(x)-1) / fs_work;
t_out = (0:length(y_out)-1) / fs_out;

N_in  = length(x);
N_out = length(y_out);
X_mag = abs(fftshift(fft(x))) / N_in;
Y_mag = abs(fftshift(fft(y_out))) / N_out;
f_in  = linspace(-fs_work/2, fs_work/2, N_in) / 1000;
f_out = linspace(-fs_out/2,  fs_out/2,  N_out) / 1000;

figure('Name', sprintf('%s - Time & Frequency Comparison', cfg.tag), ...
       'NumberTitle', 'off', 'Position', [100 80 1100 620]);
sgtitle(sprintf('%s: Original vs. Processed (%s - %s, fs_{out} = %d Hz)', ...
    cfg.tag, cfg.filter_family, sub_name, fs_out));

subplot(2, 2, 1);
plot(t_in, x, 'b'); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title('Original Signal (Time Domain)');

subplot(2, 2, 2);
plot(t_out, y_out, 'r'); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title('Processed Signal (Time Domain)');

subplot(2, 2, 3);
plot(f_in, X_mag, 'b'); grid on;
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); title('Original Spectrum (FFT)');
xlim([-fs_work/2000, fs_work/2000]);

subplot(2, 2, 4);
plot(f_out, Y_mag, 'r'); grid on;
xlabel('Frequency (kHz)'); ylabel('|Y(f)|'); title('Processed Spectrum (FFT)');
xlim([-fs_out/2000, fs_out/2000]);

%% 7. Power Spectral Density (PSD)
win_psd = 2048;
[Pxx_dB, f_psd_in]  = manual_welch_psd(x,     fs_work, win_psd);
[Pyy_dB, f_psd_out] = manual_welch_psd(y_out, fs_out,  win_psd);

figure('Name', sprintf('%s - Power Spectral Density', cfg.tag), 'NumberTitle', 'off');
plot(f_psd_in / 1000,  Pxx_dB, 'b', 'LineWidth', 1.2); hold on;
plot(f_psd_out / 1000, Pyy_dB, 'r', 'LineWidth', 1.2); grid on;
xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
title(sprintf('%s: Power Spectral Density (Original vs. Processed)', cfg.tag));
legend('Original Signal', sprintf('Processed (fs_{out} = %d Hz)', fs_out), 'Location', 'best');
xlim([0, max(fs_work, fs_out) / 2000]);
hold off;

win_stft = 1024;
hop_stft = 256;
[S_in_dB,  f_stft_in,  t_stft_in]  = manual_spectrogram(x,     fs_work, win_stft, hop_stft);
[S_out_dB, f_stft_out, t_stft_out] = manual_spectrogram(y_out, fs_out,  win_stft, hop_stft);

figure('Name', sprintf('%s - Spectrogram (STFT)', cfg.tag), ...
       'NumberTitle', 'off', 'Position', [120 100 1050 600]);
sgtitle(sprintf('%s: STFT Spectrogram (%s - %s)', cfg.tag, cfg.filter_family, sub_name));

subplot(2, 1, 1);
imagesc(t_stft_in, f_stft_in / 1000, S_in_dB); axis xy;
colorbar; colormap('jet'); caxis([-100 0]);
xlabel('Time (s)'); ylabel('Frequency (kHz)');
title(sprintf('Original Spectrogram (fs = %d Hz)', fs_work));

subplot(2, 1, 2);
imagesc(t_stft_out, f_stft_out / 1000, S_out_dB); axis xy;
colorbar; colormap('jet'); caxis([-100 0]);
xlabel('Time (s)'); ylabel('Frequency (kHz)');
title(sprintf('Processed Spectrogram (fs_{out} = %d Hz)', fs_out));

out_filename = sprintf('output_%s.wav', cfg.tag);
audiowrite(out_filename, y_out, round(fs_out));
fprintf('Saved processed audio to: %s (fs_out = %d Hz)\n', out_filename, round(fs_out));

if cfg.play_audio
    fprintf('Playing processed audio (%s)...\n', out_filename);
    try
        sound(y_out, fs_out);
    catch ME
        fprintf('Playback skipped (audio device does not support %d Hz): %s\n', fs_out, ME.message);
    end
end

results.x          = x;
results.fs_work    = fs_work;
results.y_eq       = y_eq_norm;
results.y_out      = y_out;
results.fs_out     = fs_out;
results.filters    = filters;
results.out_file   = out_filename;

end

%% ===================== LOCAL HELPER FUNCTIONS =====================

function [sos, g] = manual_zp2sos(z, p, k)
B_sec = pair_roots_to_quads(z);
A_sec = pair_roots_to_quads(p);

n_sec = max(size(B_sec, 1), size(A_sec, 1));
if size(B_sec, 1) < n_sec
    B_sec = [B_sec; repmat([1 0 0], n_sec - size(B_sec, 1), 1)];
end
if size(A_sec, 1) < n_sec
    A_sec = [A_sec; repmat([1 0 0], n_sec - size(A_sec, 1), 1)];
end
sos = [B_sec, A_sec];
g   = real(k);
end

function Q = pair_roots_to_quads(r)
r = r(:);
tol = 1e-7;
r_real = sort(real(r(abs(imag(r)) < tol)), 'descend');
r_pos  = r(imag(r) >= tol);
[~, idx] = sort(abs(r_pos), 'descend');
r_pos = r_pos(idx);

Q = zeros(length(r_pos) + ceil(length(r_real) / 2), 3);
row = 0;
for m = 1:length(r_pos)
    row = row + 1;
    Q(row, :) = real(poly([r_pos(m), conj(r_pos(m))]));
end
m = 1;
while m <= length(r_real)
    row = row + 1;
    if m < length(r_real)
        Q(row, :) = real(poly([r_real(m), r_real(m + 1)]));
        m = m + 2;
    else
        Q(row, :) = [1, -r_real(m), 0];
        m = m + 1;
    end
end
if row == 0
    Q = [1, 0, 0];
end
end

function y = manual_sosfilt(sos, g, x)
y = g * x;
for s = 1:size(sos, 1)
    y = filter(sos(s, 1:3), sos(s, 4:6), y);
end
end

function [H, f_hz] = compute_band_freqz(flt, family, nfft, fs)
if strcmpi(family, 'FIR')
    [H, f_hz] = freqz(flt.b, 1, nfft, fs);
else
    H = flt.g * ones(nfft, 1);
    for s = 1:size(flt.sos, 1)
        [Hs, f_hz] = freqz(flt.sos(s, 1:3), flt.sos(s, 4:6), nfft, fs);
        H = H .* Hs;
    end
end
end

function [Pxx_dB, f_hz] = manual_welch_psd(sig, fs, win_len)
sig = sig(:);
if length(sig) < win_len
    win_len = 2^floor(log2(length(sig)));
end
hop  = floor(win_len / 2);
w    = hamming(win_len);
U    = sum(w .^ 2);
nfft = win_len;

starts = 1:hop:(length(sig) - win_len + 1);
P_acc  = zeros(nfft, 1);
for k = 1:length(starts)
    frame = sig(starts(k):(starts(k) + win_len - 1)) .* w;
    X = fft(frame, nfft);
    P_acc = P_acc + (abs(X) .^ 2);
end
P_avg = P_acc / (length(starts) * fs * U);

half_N = floor(nfft / 2) + 1;
P_one  = P_avg(1:half_N);
if half_N > 2
    P_one(2:end-1) = 2 * P_one(2:end-1);
end
f_hz   = (0:(half_N - 1))' * (fs / nfft);
Pxx_dB = 10 * log10(P_one + 1e-15);
end

function [S_dB, f_hz, t_sec] = manual_spectrogram(sig, fs, win_len, hop)
% Manual Short-Time Fourier Transform (STFT) using hamming() and fft().
sig = sig(:);
if length(sig) < win_len
    win_len = 2^floor(log2(length(sig)));
    hop = max(1, floor(win_len / 4));
end
w      = hamming(win_len);
nfft   = win_len;
half_N = floor(nfft / 2) + 1;
starts = 1:hop:(length(sig) - win_len + 1);

S_mag = zeros(half_N, length(starts));
for k = 1:length(starts)
    frame = sig(starts(k):(starts(k) + win_len - 1)) .* w;
    X = fft(frame, nfft);
    S_mag(:, k) = abs(X(1:half_N)) / sum(w);
end
S_dB  = 20 * log10(S_mag + 1e-12);
f_hz  = (0:(half_N - 1)) * (fs / nfft);
t_sec = (starts - 1 + win_len / 2) / fs;
end