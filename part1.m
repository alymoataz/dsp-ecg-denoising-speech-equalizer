clc;
clear;
close all;

%% STEP 1: Load ECG & Add Noise
fs = 360;
N = 3600; % 10 seconds
t = (0:N-1) / fs;

fid = fopen('100.dat', 'r');
data = fread(fid, inf, 'uint8');
fclose(fid);

data = reshape(data, 3, [])'; % Group raw bytes into rows of 3 (each 3-byte block holds two 12-bit samples)
x_clean = data(1:N, 1) + 256 * bitand(data(1:N, 2), 15); % Combine byte 1 (lower 8 bits) and lower 4 bits of byte 2 to get 12-bit Channel 1
x_clean(x_clean >= 2048) = x_clean(x_clean >= 2048) - 4096; %from unsigned to signed 
x_clean = x_clean'; %transpose from column vector to row vector so dimensions match t

% Add the 3 required noise components (scaled to match raw signal amplitude)
rng(1); %to make numbers same every run
n_base = 50 * sin(2*pi*0.3*t);    % Baseline wander (< 0.5 Hz)
n_50hz = 30 * sin(2*pi*50*t);     % 50 Hz power-line interference
n_emg  = 15 * randn(size(t));     % Muscle (EMG) noise

x_noisy = x_clean + n_base + n_50hz + n_emg;

snr_in = 10 * log10(sum(x_clean.^2) / sum((x_noisy - x_clean).^2));
fprintf('Input SNR: %.2f dB\n', snr_in);

%% STEP 2: FIR Filter Design & Filtering
b_fir_hp    = fir1(400, 0.5/(fs/2), 'high'); %default is hamming
b_fir_notch = fir1(200, [48 52]/(fs/2), 'stop');  %wc/(fs/2) (nyquist rate(fs/2)) (fs>=2fm -> fm=fs/2)
b_fir_lp    = fir1(100, 45/(fs/2), 'low');
a_fir = 1;

y_fir = filter(b_fir_hp, a_fir, x_noisy);
y_fir = filter(b_fir_notch, a_fir, y_fir);  % actually apply the filter 
y_fir = filter(b_fir_lp, a_fir, y_fir);

snr_fir = 10 * log10(sum(x_clean.^2) / sum((y_fir - x_clean).^2)); 
fprintf('FIR Output SNR: %.2f dB\n', snr_fir);
%% STEP 3: IIR Butterworth Filter Design & Filtering
[b_but_hp, a_but_hp]       = butter(2, 0.5/(fs/2), 'high');
[b_but_notch, a_but_notch] = butter(2, [48 52]/(fs/2), 'stop');
[b_but_lp, a_but_lp]       = butter(4, 45/(fs/2), 'low');

y_but = filter(b_but_hp, a_but_hp, x_noisy);
y_but = filter(b_but_notch, a_but_notch, y_but);
y_but = filter(b_but_lp, a_but_lp, y_but);

snr_but = 10 * log10(sum(x_clean.^2) / sum((y_but - x_clean).^2));
fprintf('Butterworth Output SNR: %.2f dB\n', snr_but);

%% STEP 4: IIR Chebyshev Type I Filter Design & Filtering
Rp = 0.5; % Passband ripple (dB)
[b_cheb_hp, a_cheb_hp]       = cheby1(2, Rp, 0.5/(fs/2), 'high');
[b_cheb_notch, a_cheb_notch] = cheby1(2, Rp, [48 52]/(fs/2), 'stop');
[b_cheb_lp, a_cheb_lp]       = cheby1(4, Rp, 45/(fs/2), 'low');

y_cheb = filter(b_cheb_hp, a_cheb_hp, x_noisy);
y_cheb = filter(b_cheb_notch, a_cheb_notch, y_cheb);
y_cheb = filter(b_cheb_lp, a_cheb_lp, y_cheb);

snr_cheb = 10 * log10(sum(x_clean.^2) / sum((y_cheb - x_clean).^2));
fprintf('Chebyshev Type I Output SNR: %.2f dB\n', snr_cheb);
%% STEP 5: Filter Analysis (Magnitude, Phase, Impulse, Step, Pole-Zero)

% Group all 9 filters into cell arrays for clean looping
b_all = {b_fir_hp, b_fir_notch, b_fir_lp, ...
         b_but_hp, b_but_notch, b_but_lp, ...
         b_cheb_hp, b_cheb_notch, b_cheb_lp};

a_all = {a_fir, a_fir, a_fir, ...
         a_but_hp, a_but_notch, a_but_lp, ...
         a_cheb_hp, a_cheb_notch, a_cheb_lp};

names = {'FIR High-Pass', 'FIR Notch', 'FIR Low-Pass', ...
         'Butterworth High-Pass', 'Butterworth Notch', 'Butterworth Low-Pass', ...
         'Chebyshev I High-Pass', 'Chebyshev I Notch', 'Chebyshev I Low-Pass'};

imp = [1 zeros(1, 200)]; % Impulse input
u   = ones(1, 200);      % Step input

for k = 1:length(b_all)
    b = b_all{k};
    a = a_all{k};
    
    % Frequency response
    [H, f_hz] = freqz(b, a, 512, fs); % H is complex freq respone, take abs() for magnitude response and angle() for phase response
    
    % 4-in-1 Analysis Figure
    figure('Name', names{k});
    
    subplot(2,2,1);
    plot(f_hz, 20*log10(abs(H) + eps)); % the +epsilon added to prevent log(0)
    grid on; title('Magnitude Response'); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    
    subplot(2,2,2);
    plot(f_hz, unwrap(angle(H))); %unwrap makes plot smooth
    grid on; title('Phase Response'); xlabel('Frequency (Hz)'); ylabel('Phase (rad)');
    
    subplot(2,2,3);
    stem(filter(b, a, imp));
    grid on; title('Impulse Response'); xlabel('Samples (n)'); ylabel('Amplitude');
    
    subplot(2,2,4);
    plot(filter(b, a, u));
    grid on; title('Step Response'); xlabel('Samples (n)'); ylabel('Amplitude');
    
    sgtitle(names{k});
    
    % Pole-Zero Plot
    figure('Name', [names{k} ' - Pole-Zero']);
    zplane(b, a);
    title([names{k} ' - Pole-Zero Plot']);
end
%% STEP 6: Validation (Time-Domain, PSD via Welch, STFT & SNR)

% 1) Time-Domain Comparison (Noisy vs. FIR, Butterworth, Chebyshev I)
figure('Name', 'Validation: Time-Domain Comparison');

subplot(4,1,1);
plot(t, x_noisy); grid on;
title('Noisy ECG'); ylabel('Amplitude'); xlim([0 4]);

subplot(4,1,2);
plot(t, y_fir); grid on;
title('Filtered ECG - FIR'); ylabel('Amplitude'); xlim([0 4]);

subplot(4,1,3);
plot(t, y_but); grid on;
title('Filtered ECG - Butterworth'); ylabel('Amplitude'); xlim([0 4]);

subplot(4,1,4);
plot(t, y_cheb); grid on;
title('Filtered ECG - Chebyshev Type I'); xlabel('Time (s)'); ylabel('Amplitude'); xlim([0 4]);

% 2) Power Spectral Density (PSD) Comparison using Welch's Method
figure('Name', 'Validation: Power Spectral Density (Welch)');
%pwelch automatically plots and [] means use default value
subplot(4,1,1);
pwelch(x_noisy, [], [], [], fs);
title('PSD - Noisy ECG');

subplot(4,1,2);
pwelch(y_fir, [], [], [], fs);
title('PSD - Filtered ECG (FIR)');

subplot(4,1,3);
pwelch(y_but, [], [], [], fs);
title('PSD - Filtered ECG (Butterworth)');

subplot(4,1,4);
pwelch(y_cheb, [], [], [], fs);
title('PSD - Filtered ECG (Chebyshev Type I)');

% 3) Time-Frequency Analysis using STFT
figure('Name', 'Validation: STFT');

subplot(4,1,1);
stft(x_noisy, fs, 'FrequencyRange', 'onesided');
title('STFT - Noisy ECG');

subplot(4,1,2);
stft(y_fir, fs, 'FrequencyRange', 'onesided');
title('STFT - Filtered ECG (FIR)');

subplot(4,1,3);
stft(y_but, fs, 'FrequencyRange', 'onesided');
title('STFT - Filtered ECG (Butterworth)');

subplot(4,1,4);
stft(y_cheb, fs, 'FrequencyRange', 'onesided');
title('STFT - Filtered ECG (Chebyshev Type I)');

% 4) Quantitative SNR Summary
fprintf('\n--- SNR Performance Summary ---\n');
fprintf('Input SNR (Noisy):       %.2f dB\n', snr_in);
fprintf('FIR Output SNR:          %.2f dB (Improvement: %+.2f dB)\n', snr_fir, snr_fir - snr_in);
fprintf('Butterworth Output SNR:  %.2f dB (Improvement: %+.2f dB)\n', snr_but, snr_but - snr_in);
fprintf('Chebyshev I Output SNR:  %.2f dB (Improvement: %+.2f dB)\n', snr_cheb, snr_cheb - snr_in);