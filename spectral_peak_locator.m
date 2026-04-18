%% Spectral Peak Visualization + Estimation
clc; clear; close all;

%% Parameters
fs = 500;            % Sampling frequency (Hz)
N  = 32;             % FFT size
f_true = 23.2;       % True signal frequency
SNR_dB = 100;        % Desired SNR (dB)
use_window = true;   % true = apply Hann window, false = no window

t = (0:N-1)/fs;
x = cos(2*pi*f_true*t);    %True Signal

% Add noise to signal
P_signal = mean(x.^2);
P_noise = P_signal / (10^(SNR_dB/10));
noise = sqrt(P_noise) * randn(size(x));
x = x + noise;

% APplying hanning window
if use_window
    w = hann(N).';
else
    w = ones(1,N);   % no window
end
xw = x .* w;

% Verify SNR
SNR_measured = 10*log10(mean((x - noise).^2) / mean(noise.^2));
fprintf('Measured SNR (main signal) = %.2f dB\n', SNR_measured);

% Plot input waveform x
figure;
plot(t, xw, 'LineWidth', 1.2);
xlabel('Time (s)');
ylabel('Amplitude');
% Plot title specifying samplig frequency fs, true frequency f_true and
% FFT size or number of samples N
title(sprintf('Input Waveform (fs = %d Hz, f true = %.1f Hz, N = %d)', fs, f_true, N));
grid on;

%% High-resolution reference spectrum + N FFT
% Generate oversampled signal
N_ref = (2^8)*N;
t_ref = (0:N_ref-1)/fs;
x_ref = cos(2*pi*f_true*t_ref);    %Oversampled Signal

% Add noise to reference signal
P_signal_ref = mean(x_ref.^2);
P_noise_ref = P_signal_ref / (10^(SNR_dB/10));
noise_ref = sqrt(P_noise_ref) * randn(size(x_ref));
x_ref = x_ref + noise_ref;

if use_window
    w_ref = hann(N_ref).';
else
    w_ref = ones(1,N_ref);
end
x_ref = x_ref .* w_ref;


X_ref = fftshift(fft(x_ref, N_ref))/N_ref;
f_ref = (-N_ref/2:N_ref/2-1)*(fs/N_ref);

figure;
plot(f_ref, abs(X_ref), 'LineWidth', 1.2); hold on;
xlabel('Frequency (Hz)'); ylabel('Normalized Magnitude');
title('Original Spectrum');
xlim([0 fs/2]);
legend('Continuous (reference)');

% N-point FFT (coarse)
X = fftshift(fft(xw, N))/N;
f = (-N/2:N/2-1)*(fs/N);
% Get frequency pt with peak magnitude
[~, mk] = max(abs(X));
f_est = abs(f(mk));
stem(f, abs(X), 'filled');
legend('Continuous (reference)','N FFT');

%% Spectrum Comparison - High Resolution/Computation Methods

figure;

plot(f_ref, abs(X_ref), 'LineWidth', 1.2); hold on;  % High resolution spectrum
stem(f, abs(X), 'filled'); % N-point FFT (coarse)

xlabel('Frequency (Hz)'); ylabel('Normalized Magnitude');
title('Spectral Peak Estimation - High resolution methods');
legend('Continuous (reference)','N FFT');
xlim([f_true-10 f_true+10]);

% 4N FFT
N4 = 4*N;
t4 = (0:N4-1)/fs;
x4 = cos(2*pi*f_true*t4);

% Add noise to 4N signal
P_signal_4 = mean(x4.^2);
P_noise_4 = P_signal_4 / (10^(SNR_dB/10));
noise_4 = sqrt(P_noise_4) * randn(size(x4));
x4 = x4 + noise_4;

if use_window
    w4 = hann(N4).';
else
    w4 = ones(1,N4);
end
x4 = x4 .* w4;

X4 = fftshift(fft(x4, N4))/N4;
f4 = (-N4/2:N4/2-1)*(fs/N4);
stem(f4, abs(X4), 'k*', 'MarkerSize', 6);
% Get frequency pt with peak magnitude
[~, mk_4] = max(abs(X4));
f_4_est = abs(f4(mk_4));
legend('Continuous (reference)','N FFT','4N FFT');

%%
% Zero-padded FFT
x_zp = [xw zeros(1,3*N)];
X_zp = fftshift(fft(x_zp))/N;
f_zp = (-length(X_zp)/2:length(X_zp)/2-1)*(fs/length(X_zp));
stem(f_zp, abs(X_zp));
% Get frequency pt with peak magnitude
[~, mk_zp] = max(abs(X_zp));
f_zp_est = abs(f_zp(mk_zp));

legend('Continuous (reference)','N FFT','4N FFT','Zero-padded FFT');

%% Spectrum Comparison - Low Complexity Methods
% Peak detection (use unshifted FFT for indexing)
X_raw = fft(xw);
mag = abs(X_raw);
[~, mk] = max(mag);

% Neighbor bins
Xm1 = X_raw(mk-1);
X0  = X_raw(mk);
Xp1 = X_raw(mk+1);

% Estimation constants
P = 1.36;   % Hanning
Q = 0.55;

% --- Peak Estimation ---

% 13-74
C1 = real((Xm1 - Xp1) / (2*X0 - Xm1 - Xp1));
f1 = ((mk-1) + C1) * fs / N;

% 13-75
C2 = (mag(mk+1) - mag(mk-1)) / (4*mag(mk) - 2*mag(mk-1) - 2*mag(mk+1));
f2 = ((mk-1) + C2) * fs / N;

% 13-75'
C3 = P * (mag(mk+1) - mag(mk-1)) / (mag(mk-1) + mag(mk) + mag(mk+1));
f3 = ((mk-1) + C3) * fs / N;

% 13-75''
C4 = real(Q * (Xm1 - Xp1) / (2*X0 + Xm1 + Xp1));
f4 = ((mk-1) + C4) * fs / N;

% Plot estimated peaks and display results
ymax = max(abs(X_ref));

% Plot markers overlapped with original spectrum
figure;
plot(f_ref, abs(X_ref), 'LineWidth', 1.2); hold on;  % High resolution spectrum
stem(f, abs(X), 'filled'); % N-point FFT (coarse)

xlabel('Frequency (Hz)'); ylabel('Normalized Magnitude');
title('Spectral Peak Estimation - Low Complexity methods');

% Estimated Peaks
plot(f1, ymax, 'kd', 'MarkerSize', 6, 'LineWidth', 1.5);
plot(f2, ymax, 'md', 'MarkerSize', 6, 'LineWidth', 1.5);
plot(f3, ymax, 'rd', 'MarkerSize', 6, 'LineWidth', 1.5);
plot(f4, ymax, 'gd', 'MarkerSize', 6, 'LineWidth', 1.5);

xlim([f_true-10 f_true+10]);
legend('Continuous (reference)','N FFT', 'C1', 'C2', 'C3', 'C4');

% Display results
fprintf('True Frequency      : %.4f Hz\n', f_true);
fprintf('C1 Estimate   : %.4f Hz\n', f1);
fprintf('C2 Estimate   : %.4f Hz\n', f2);
fprintf('C3 Estimate   : %.4f Hz\n', f3);
fprintf('C4 Estimate   : %.4f Hz\n', f4);

%% Generate error plots

% Compute errors
err_c1   = abs(f1 - f_true);
err_c2   = abs(f2 - f_true);
err_c3  = abs(f3 - f_true);
err_c4 = abs(f4 - f_true);
err_zp     = abs(f_zp_est - f_true);
err_4      = abs(f_4_est - f_true);
err        = abs(f_est - f_true);

errors = [err_c4 err_c3 err_c2 err_c1 err_zp err_4 err];

figure;
bar(errors);  %horizontal bar plot

set(gca, 'XTick', 1:length(errors));
set(gca, 'XTickLabel', {'C4','C3','C2','C1','Zero-pad FFT','4N FFT', 'N FFT'});

ylabel('Absolute Error (Hz)');
title(sprintf('Frequency Estimation Error Comparison (f_{true} = %.2f Hz)', f_true));
grid on;