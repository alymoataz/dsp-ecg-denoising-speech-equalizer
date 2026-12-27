%% Part II: Automated Runner for All 4 Required Demonstrations
clear; clc; close all;

audio_file = 'harvard.wav'; 

[~, fs_in] = audioread(audio_file);
fs_work = fs_in;
if fs_work <= 40000
    fs_work = 44100;
end

preset_edges = [0, 200, 500, 1000, 2000, 4000, 6000, 10000, 20000];
podcast_gain = [-12, -3, 0, +3, +5, +3, -2, +2];

%% Demo 1: FIR Case (Hamming Window, Order 500, Original fs)
cfg1.filename      = audio_file;
cfg1.edges         = preset_edges;
cfg1.gains_dB      = podcast_gain;
cfg1.filter_family = 'FIR';
cfg1.subtype       = 1;        % 1=Hamming, 2=Hanning, 3=Blackman
cfg1.order         = 500;
cfg1.fs_out        = fs_work;
cfg1.plot_per_band = true;     % Generates all 8 per-band 6-panel figures
cfg1.play_audio    = false;
cfg1.tag           = 'demo1_FIR_Hamming';
res_fir = run_equalizer(cfg1);

%% Demo 2: IIR Case (Butterworth, Order 4, Original fs)
cfg2.filename      = audio_file;
cfg2.edges         = preset_edges;
cfg2.gains_dB      = podcast_gain;
cfg2.filter_family = 'IIR';
cfg2.subtype       = 1;        
cfg2.order         = 4;      
cfg2.fs_out        = fs_work;
cfg2.plot_per_band = true;    
cfg2.play_audio    = false;
cfg2.tag           = 'demo2_IIR_Butterworth';
res_iir = run_equalizer(cfg2);

%% Demo 3: Output Sample Rate x 4 (Upsampling)
cfg3               = cfg2;
cfg3.fs_out        = 4 * fs_work;
cfg3.plot_per_band = false;   
cfg3.tag           = 'demo3_fs_x4';
res_x4 = run_equalizer(cfg3);

%% Demo 4: Output Sample Rate / 2 (Downsampling)
cfg4               = cfg2;
cfg4.fs_out        = round(fs_work / 2);
cfg4.plot_per_band = false;
cfg4.tag           = 'demo4_fs_div2';
res_div2 = run_equalizer(cfg4);

fprintf('\nAll 4 demos completed. Output files saved:\n');
fprintf('  1) %s\n  2) %s\n  3) %s\n  4) %s\n', ...
    res_fir.out_file, res_iir.out_file, res_x4.out_file, res_div2.out_file);