%% TRUE LFM Matched Filtering Demo (parameter-sweep friendly)
% You can change: PW, B, k, UP/DOWN, freq offset, Fs, window, delay, SNR
% Shows: s(t), matched-filter taps h[n], output |y| (pulse compression), and
% compares coefficient changes when you tweak parameters.

clear; clc; close all;

%% ---------------- USER PARAMETERS ----------------
PW        = 40e-6;        % Pulse width T [s]
Fs        = 40e6;         % Sampling rate [Hz]
B         = 10e6;         % Chirp bandwidth [Hz] (used if use_k = false)
k         = B/PW;         % Chirp slope [Hz/s] (used if use_k = true)
use_k     = false;        % true: slope fixed by k; false: slope from B/PW

dirSign   = +1;           % +1 = UP chirp, -1 = DOWN chirp
fOffset   = 0e6;          % Frequency offset / residual carrier [Hz]

winType   = "rect";       % "rect","hamming","hann","taylor","kaiser"
kaiserBeta= 6;            % used if winType="kaiser"
taylorNbar= 4;            % used if winType="taylor"
taylorSLL = -30;          % used if winType="taylor" (dB)

delaySamp = 600;          % echo delay in samples
SNRdB     = 25;           % AWGN SNR at input (roughly)
alpha     = 1.0*exp(1j*0.7); % complex target amplitude

%% ---------------- DERIVED ----------------
N  = round(PW*Fs);
if N < 8
    error("PW*Fs too small. Increase PW or Fs.");
end
Ts = 1/Fs;

% Time axis centered at 0 (nice for baseband LFM)
n  = (0:N-1).';
t  = (n - (N-1)/2)*Ts;   % seconds, centered
t = (0:N-1).' / Fs;  

% Slope selection
if use_k
    kUsed = k;
    BUsed = abs(kUsed)*PW;
else
    BUsed = B;
    kUsed = BUsed/PW;
end

% Chirp direction
kUsed = dirSign * kUsed;

%% ---------------- MAKE LFM (TRUE QUADRATIC PHASE) ----------------
% Baseband LFM: s(t) = w(t) * exp(j*pi*k*t^2) * exp(j*2*pi*fOffset*t)
% (w(t) is optional amplitude taper; this DOES change MF coefficients)
phase = pi*kUsed*(t.^2) + 2*pi*fOffset*t;
s0    = exp(1j*phase);      % unit-amplitude chirp (no taper yet)

% Window / amplitude taper on transmit (or equivalently on reference)
w = makeWindow(winType, N, kaiserBeta, taylorNbar, taylorSLL);
s = w .* s0;                % transmitted/reference waveform

%% ---------------- MATCHED FILTER COEFFICIENTS ----------------
% h[n] = conj( s[N-1-n] )
h = conj(flipud(s));

%% ---------------- SIMULATE RECEIVED SIGNAL ----------------
% r = delayed echo + noise
Lr = delaySamp + N + 200;     % receiver buffer length
r  = complex(zeros(Lr,1));
r(delaySamp + (1:N)) = alpha * s;

% Add AWGN
sigP = mean(abs(r).^2);
noiseP = sigP / (10^(SNRdB/10));
noise = sqrt(noiseP/2) * (randn(size(r)) + 1j*randn(size(r)));
r = r + noise;

%% ---------------- MATCH FILTER (CONV or FFT) ----------------
y = conv(r, h);                 % linear convolution

% Useful axes (samples and seconds)
nr = (0:length(r)-1).';
ny = (0:length(y)-1).';

% Peak detect
[pk, pkIdx] = max(abs(y));
pkTime = pkIdx * Ts;

%% ---------------- PLOTS ----------------
figure; 
plot(t*1e6, real(s), t*1e6, imag(s));
grid on; xlabel('Time within pulse (\mus)'); ylabel('Amplitude');
title(sprintf('LFM waveform s(t): PW=%.1f us, B=%.1f MHz, k=%.2e Hz/s, dir=%s, f0=%.2f MHz',...
    PW*1e6, BUsed/1e6, kUsed, ternary(dirSign>0,"UP","DOWN"), fOffset/1e6));
legend('Re\{s\}','Im\{s\}');

figure;
stem(0:min(N-1,80), abs(h(1:min(N,81))), 'filled');
grid on; xlabel('Tap index'); ylabel('|h[n]|');
title(sprintf('Matched-filter tap magnitudes |h[n]| (first %d taps shown)', min(N,81)));

figure;
plot(ny, abs(y));
grid on; xlabel('Output sample index'); ylabel('|y[n]|');
title(sprintf('Matched filter output magnitude |y[n]|, peak=%.3g at idx=%d', pk, pkIdx));

% Zoom around the peak
zoomSpan = round(2.5*N);
i1 = max(1, pkIdx-zoomSpan);
i2 = min(length(y), pkIdx+zoomSpan);
figure;
plot(ny(i1:i2), abs(y(i1:i2)));
grid on; xlabel('Output sample index'); ylabel('|y[n]|');
title('Zoomed pulse-compressed peak (mainlobe + sidelobes)');

%% ---------------- OPTIONAL: SHOW IMPACT OF PARAM CHANGE ----------------
% Example: change one parameter and compare taps (uncomment to try)
%{
PW2 = PW*0.75;
N2 = round(PW2*Fs);
n2 = (0:N2-1).'; t2 = (n2 - (N2-1)/2)/Fs;
if use_k
    k2 = kUsed;               % fixed slope
else
    k2 = dirSign*(B/PW2);     % slope changes with PW
end
phase2 = pi*k2*(t2.^2) + 2*pi*fOffset*t2;
s2 = makeWindow(winType, N2, kaiserBeta, taylorNbar, taylorSLL) .* exp(1j*phase2);
h2 = conj(flipud(s2));

figure;
subplot(2,1,1); plot(abs(h)); grid on; title('|h| original');
subplot(2,1,2); plot(abs(h2)); grid on; title('|h| changed parameter');
%}

%% ---------------- HELPER FUNCTIONS ----------------
function w = makeWindow(winType, N, beta, nbar, sll)
    winType = lower(string(winType));
    switch winType
        case "rect"
            w = ones(N,1);
        case "hamming"
            w = hamming(N);
        case "hann"
            w = hann(N);
        case "kaiser"
            w = kaiser(N, beta);
        case "taylor"
            % Requires Signal Processing Toolbox in many MATLAB installs
            try
                w = taylorwin(N, nbar, sll);
            catch
                warning("taylorwin not available. Using Hann instead.");
                w = hann(N);
            end
        otherwise
            error("Unknown winType. Use rect/hamming/hann/taylor/kaiser");
    end
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
