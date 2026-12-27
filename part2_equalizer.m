%% Part II: Multi-Band Speech Equalizer — Interactive runn
clear; clc; close all;

% 1. Audio file name
cfg.filename = strtrim(input('Enter audio file name (e.g., podcast.wav): ', 's'));

% 2. Operating Mode: Preset (8 bands) or Custom (4 to 12 bands)
mode = input('Select mode (1 = Preset Speech Bands, 2 = Custom): ');
while ~(isscalar(mode) && (mode == 1 || mode == 2))
    mode = input('Invalid input. Enter 1 (Preset) or 2 (Custom): ');
end

if mode == 1
    cfg.edges = [0, 200, 500, 1000, 2000, 4000, 6000, 10000, 20000];
else
    num_bands = input('Enter number of custom bands (4 to 12): ');
    while ~(isscalar(num_bands) && num_bands >= 4 && num_bands <= 12 && num_bands == floor(num_bands))
        num_bands = input('Invalid count. Enter an integer from 4 to 12: ');
    end
    fprintf('Enter %d strictly increasing edges in Hz from 0 to 20000.\n', num_bands + 1);
    edges = input('Example for 4 bands [0 500 2000 6000 20000]: ');
    while ~isnumeric(edges) || length(edges) ~= (num_bands + 1) || ...
            edges(1) ~= 0 || edges(end) ~= 20000 || any(diff(edges) <= 0)
        edges = input('Invalid vector. Re-enter edge frequencies from 0 to 20000: ');
    end
    cfg.edges = edges;
end
num_bands = length(cfg.edges) - 1;

% 3. Gain of each band (dB)
cfg.gains_dB = zeros(1, num_bands);
fprintf('\n--- Enter Band Gains (in dB) ---\n');
for i = 1:num_bands
    cfg.gains_dB(i) = input(sprintf('Band %d (%g - %g Hz) gain [dB]: ', ...
        i, cfg.edges(i), cfg.edges(i + 1)));
end

cfg.filter_family = upper(strtrim(input('Filter type (FIR or IIR): ', 's')));
while ~strcmp(cfg.filter_family, 'FIR') && ~strcmp(cfg.filter_family, 'IIR')
    cfg.filter_family = upper(strtrim(input('Invalid choice. Enter FIR or IIR: ', 's')));
end

if strcmp(cfg.filter_family, 'FIR')
    cfg.subtype = input('FIR Window (1 = Hamming, 2 = Hanning, 3 = Blackman): ');
    while ~(isscalar(cfg.subtype) && ismember(cfg.subtype, [1, 2, 3]))
        cfg.subtype = input('Invalid choice. Enter 1, 2, or 3: ');
    end
    default_order = 500;
else
    cfg.subtype = input('IIR Type (1 = Butterworth, 2 = Chebyshev I, 3 = Chebyshev II): ');
    while ~(isscalar(cfg.subtype) && ismember(cfg.subtype, [1, 2, 3]))
        cfg.subtype = input('Invalid choice. Enter 1, 2, or 3: ');
    end
    default_order = 4;
end

order_in = input(sprintf('Filter order (press Enter for default %d): ', default_order));
if isempty(order_in)
    cfg.order = default_order;
else
    cfg.order = order_in;
end

cfg.fs_out        = input('Output sample rate in Hz (press Enter to keep working fs): ');
cfg.plot_per_band = true;
cfg.play_audio    = true;
cfg.tag           = sprintf('interactive_%s', cfg.filter_family);

results = run_equalizer(cfg);