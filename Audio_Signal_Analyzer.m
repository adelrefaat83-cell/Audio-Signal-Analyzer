%% BS212 - Audio Signal Analyzer Project
% Audio Signal Analysis using Fourier Series, Fourier Transform,
% FFT, Noise Filtering, and Compression.

clear;
clc;
close all;

%% =========================================================
% PART 0: LOAD AUDIO FILE
% ==========================================================

filename = 'piano_chord.wav';

if ~isfile(filename)
    error('Audio file not found. Put piano_chord.wav in the same folder as this script.');
end

% Read audio file
[x, Fs] = audioread(filename);

% Convert stereo audio to mono
if size(x, 2) > 1
    x = mean(x, 2);
end

% Keep a maximum of 5 seconds
max_duration = 5;
max_samples = min(length(x), round(max_duration * Fs));
clean = x(1:max_samples);

% Time vector
L = length(clean);
t = (0:L-1)' / Fs;
duration = L / Fs;

fprintf('Sampling Frequency = %d Hz\n', Fs);
fprintf('Audio Duration = %.3f seconds\n', duration);
fprintf('Number of Samples = %d\n', L);

% Plot original waveform
figure;
plot(t, clean);
xlabel('Time (seconds)');
ylabel('Amplitude');
title('Part 0: Original Audio Signal');
grid on;


%% =========================================================
% PART 1: FOURIER SERIES OF A SHORT PIECE
% ==========================================================

% Select approximately 0.05 seconds
piece_duration = 0.05;
piece_samples = min(L, round(piece_duration * Fs));

piece = clean(1:piece_samples);
tp = (0:piece_samples-1)' / Fs;

% Period and fundamental angular frequency
T = piece_samples / Fs;
w0 = 2*pi/T;

% Number of harmonics
N = 50;

% Fourier coefficients
% x(t) = a0/2 + sum(an*cos(n*w0*t) + bn*sin(n*w0*t))

a0 = (2/T) * trapz(tp, piece);

an = zeros(N, 1);
bn = zeros(N, 1);

for n = 1:N

    an(n) = (2/T) * trapz(tp, ...
        piece .* cos(n*w0*tp));

    bn(n) = (2/T) * trapz(tp, ...
        piece .* sin(n*w0*tp));

end

% Convert to amplitude-phase form
An = sqrt(an.^2 + bn.^2);

% Phase using atan2
phi = atan2(-bn, an);

fprintf('\nPart 1 Results:\n');
fprintf('a0 = %.6f\n', a0);

% Plot amplitude spectrum
figure;
stem(1:N, An, 'filled');
xlabel('Harmonic Number');
ylabel('Amplitude');
title('Part 1: Fourier Series Amplitude Spectrum');
grid on;

% Plot phase spectrum
figure;
stem(1:N, phi, 'filled');
xlabel('Harmonic Number');
ylabel('Phase (radians)');
title('Part 1: Fourier Series Phase Spectrum');
grid on;

% Reconstruct the signal using different numbers of harmonics
harmonic_values = [5 10 20 50];

figure;
plot(tp, piece, 'k', 'LineWidth', 1.5);
hold on;

for k = 1:length(harmonic_values)

    H = harmonic_values(k);

    reconstructed_piece = (a0/2) * ones(size(tp));

    for n = 1:H

        reconstructed_piece = reconstructed_piece + ...
            an(n)*cos(n*w0*tp) + ...
            bn(n)*sin(n*w0*tp);

    end

    plot(tp, reconstructed_piece, ...
        'LineWidth', 1);

end

xlabel('Time (seconds)');
ylabel('Amplitude');
title('Part 1: Fourier Series Reconstruction');

legend('Original', '5 Harmonics', ...
    '10 Harmonics', '20 Harmonics', ...
    '50 Harmonics');

grid on;


%% =========================================================
% PART 2: FOURIER TRANSFORM OF THE WHOLE RECORDING
% ==========================================================

% Frequency range: 0 to 4000 Hz in steps of 5 Hz
f = 0:5:4000;

X_numerical = zeros(size(f));

% Numerical Fourier Transform using trapz
% X(f) = integral x(t)*exp(-j*2*pi*f*t) dt

for k = 1:length(f)

    X_numerical(k) = trapz(t, ...
        clean .* exp(-1i*2*pi*f(k)*t));

end

Magnitude_numerical = abs(X_numerical);

% Plot numerical Fourier Transform
figure;
plot(f, Magnitude_numerical, 'b', 'LineWidth', 1.2);
xlabel('Frequency (Hz)');
ylabel('|X(f)|');
title('Part 2: Numerical Fourier Transform');
grid on;


%% Find and mark significant spectral peaks

peak_indices = [];

for k = 2:length(Magnitude_numerical)-1

    if Magnitude_numerical(k) > Magnitude_numerical(k-1) && ...
       Magnitude_numerical(k) >= Magnitude_numerical(k+1) && ...
       Magnitude_numerical(k) > 0.10 * max(Magnitude_numerical)

        peak_indices = [peak_indices k];

    end

end

% Keep peaks separated by at least 10 Hz
selected_peaks = [];

for k = 1:length(peak_indices)

    current_index = peak_indices(k);

    if isempty(selected_peaks) || ...
       (f(current_index) - f(selected_peaks(end))) >= 10

        selected_peaks = [selected_peaks current_index];

    elseif Magnitude_numerical(current_index) > ...
           Magnitude_numerical(selected_peaks(end))

        selected_peaks(end) = current_index;

    end

end

% Mark peaks on the spectrum
figure;

plot(f, Magnitude_numerical, 'b', 'LineWidth', 1.2);
hold on;

if ~isempty(selected_peaks)

    stem(f(selected_peaks), ...
        Magnitude_numerical(selected_peaks), ...
        'r', 'filled');

end

xlabel('Frequency (Hz)');
ylabel('|X(f)|');
title('Part 2: Fourier Spectrum with Significant Peaks');
legend('Spectrum', 'Significant Peaks');
grid on;


%% FFT Calculation

% Calculate FFT using the original signal length
X_fft = fft(clean, L) / Fs;

% Positive frequency range
positive_length = floor(L/2) + 1;

X_positive = X_fft(1:positive_length);

f_positive = (0:positive_length-1)' * Fs/L;

% FFT magnitude
Magnitude_fft = abs(X_positive);


%% Compare Numerical Fourier Transform with FFT

% Interpolate FFT magnitude at the same frequencies
% used in numerical integration.

fft_comparison = interp1( ...
    f_positive, ...
    Magnitude_fft, ...
    f, ...
    'linear', ...
    0);

numerical_comparison = Magnitude_numerical;

figure;

plot(f, numerical_comparison, ...
    'b', 'LineWidth', 1.5);

hold on;

plot(f, fft_comparison, ...
    'r--', 'LineWidth', 1.5);

xlabel('Frequency (Hz)');
ylabel('Magnitude');

title('Numerical Fourier Transform vs FFT');

legend('Numerical Integration', 'FFT');

grid on;


%% =========================================================
% PART 3: NOISE ADDITION AND LOW-PASS FILTERING
% ==========================================================

% Add white Gaussian noise
noise_level = 0.15;

rng(1);
noise = noise_level * randn(size(clean));

noisy = clean + noise;

% Plot noisy signal
figure;
plot(t, noisy);
xlabel('Time (seconds)');
ylabel('Amplitude');
title('Part 3: Noisy Audio Signal');
grid on;


%% Design Low-Pass Filter

% Cutoff frequency in Hz.
% Inspect the Part 2 spectrum and adjust this value
% according to the frequency content of the piano chord.

cutoff = 1000;

% Frequency vector for the full FFT
f_full = (0:L-1)' * Fs/L;

% Convert frequencies above Fs/2 to negative frequencies
f_signed = f_full;

f_signed(f_full > Fs/2) = ...
    f_signed(f_full > Fs/2) - Fs;

% Ideal low-pass filter
H = double(abs(f_signed) <= cutoff);

% Plot filter response
figure;
plot(f_signed, H);
xlabel('Frequency (Hz)');
ylabel('H(f)');
title('Part 3: Low-Pass Filter Response');
grid on;
xlim([-2000 2000]);


%% Apply Filter in Frequency Domain

% FFT of noisy signal
X_noisy = fft(noisy);

% Multiply by filter response
X_filtered = X_noisy .* H;

% Return to time domain using IFFT
filtered = real(ifft(X_filtered));

% Plot filtered signal
figure;
plot(t, filtered);
xlabel('Time (seconds)');
ylabel('Amplitude');
title('Part 3: Filtered Audio Signal');
grid on;


%% Calculate SNR Before and After Filtering

% Noise before filtering
noise_before = noisy - clean;

% Noise after filtering
noise_after = filtered - clean;

% SNR before filtering
SNR_before = 10*log10( ...
    sum(clean.^2) / sum(noise_before.^2));

% SNR after filtering
SNR_after = 10*log10( ...
    sum(clean.^2) / sum(noise_after.^2));

fprintf('\nPart 3 Results:\n');

fprintf('SNR Before Filtering = %.2f dB\n', SNR_before);

fprintf('SNR After Filtering = %.2f dB\n', SNR_after);

fprintf('SNR Improvement = %.2f dB\n', ...
    SNR_after - SNR_before);


%% Listen to the signals

disp('Playing original clean audio...');
sound(clean, Fs);
pause(duration + 1);

disp('Playing noisy audio...');
sound(noisy, Fs);
pause(duration + 1);

disp('Playing filtered audio...');
sound(filtered, Fs);
pause(duration + 1);


%% =========================================================
% PART 4: AUDIO COMPRESSION
% ==========================================================

% Calculate FFT of clean signal
X_clean = fft(clean);

% Positive frequency indices
positive_indices = 1:(floor(L/2)+1);

% Magnitude of positive frequencies
positive_magnitude = abs(X_clean(positive_indices));

% Different values of K
K_values = [5 10 20 50 100 200 500 1000];

relative_errors = zeros(size(K_values));

reconstructed_signals = cell(size(K_values));

fprintf('\nPart 4 Results:\n');

for k = 1:length(K_values)

    K = K_values(k);

    % Find K largest positive frequency components
    [~, sorted_indices] = sort(positive_magnitude, 'descend');

    selected_positive = positive_indices( ...
        sorted_indices(1:min(K, length(sorted_indices))));

    % Create compressed frequency spectrum
    X_compressed = zeros(L, 1);

    % Keep selected positive frequency components
    X_compressed(selected_positive) = ...
        X_clean(selected_positive);

    % Add corresponding negative frequency components
    mirror_indices = L - selected_positive + 2;

    % Exclude DC and Nyquist from mirroring
    valid = selected_positive > 1 & ...
        selected_positive < floor(L/2)+1;

    mirror_indices = mirror_indices(valid);
    original_indices = selected_positive(valid);

    X_compressed(mirror_indices) = ...
        X_clean(L - original_indices + 2);

    % Reconstruct using IFFT
    reconstructed = real(ifft(X_compressed));

    reconstructed_signals{k} = reconstructed;

    % Calculate relative error
    relative_errors(k) = ...
        norm(clean - reconstructed) / norm(clean);

    fprintf('K = %d, Relative Error = %.6f\n', ...
        K, relative_errors(k));

end


%% Plot Relative Error versus K

figure;

plot(K_values, relative_errors, ...
    '-o', 'LineWidth', 1.5, 'MarkerSize', 7);

xlabel('Number of Kept Frequency Components (K)');
ylabel('Relative Error');

title('Part 4: Relative Error versus K');

grid on;


%% Plot Original and Compressed Signals

figure;

plot(t, clean, 'k', 'LineWidth', 1.5);
hold on;

plot(t, reconstructed_signals{end}, ...
    'r--', 'LineWidth', 1);

xlabel('Time (seconds)');
ylabel('Amplitude');

title('Part 4: Original Signal vs Compressed Signal');

legend('Original Signal', ...
    ['Compressed Signal, K = ' num2str(K_values(end))]);

grid on;


%% Listen to Different Compression Levels

disp('Playing original audio for comparison...');
sound(clean, Fs);
pause(duration + 1);

for k = 1:length(K_values)

    fprintf('Playing compressed audio with K = %d\n', ...
        K_values(k));

    sound(reconstructed_signals{k}, Fs);

    pause(duration + 1);

end


%% =========================================================
% PROJECT SUMMARY
% ==========================================================

fprintf('\n====================================\n');
fprintf('PROJECT COMPLETED SUCCESSFULLY\n');
fprintf('====================================\n');

fprintf('SNR Before Filtering: %.2f dB\n', SNR_before);
fprintf('SNR After Filtering: %.2f dB\n', SNR_after);

fprintf('Check the audio compression results by listening.\n');
fprintf('Choose the smallest K that sounds acceptable.\n');
