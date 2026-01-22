%% TRUE LFM Matched Filtering Demo (Start/End Freq, time from 0, single figure)
% Changes made:
% 1) time starts at 0 (not centered)
% 2) chirp defined by fStart -> fEnd
% 3) all graphs in ONE figure (tiledlayout)

clear; clc; close all;

%% ---------------- USER PARAMETERS ----------------
PW      = 40e-6;     % Pulse width T [s]
Fs      = 40e6;      % Sampling rate [Hz]
fStart  = 0e6;       % Chirp start frequency [Hz] (baseband)
fEnd    = 10e6;      % Chirp end frequency [Hz]   (baseband)  (set < fStart for DOWN)
fOffset = 0e6;       % Additional frequency offset / residual carrier [Hz]

winType    = "rect"; % "rect","hamming","hann","taylor","kaiser"
kaiserBeta = 6;      % used if winType="kaiser"
taylorNbar = 4;      % used if winType="taylor"
taylorSLL  = -30;    % used if winType="taylor" (dB)

delaySamp = 600;          % echo delay in samples
SNRdB     = 25;           % AWGN SNR (rough)
alpha     = 1.0*exp(1j*0.7); % complex target amplitude

%% ---------------- DERIVED ----------------
N  = round(PW*Fs);
if N < 8
    error("PW*Fs too small. Increase PW or Fs.");
end
Ts = 1/Fs;

n = (0:N-1).';
t = n*Ts;                 % (1) time NOT centered, starts at 0

% (2) Chirp slope from start/end frequency
k = (fEnd - fStart) / PW; % Hz/s (positive = UP, negative = DOWN)

%% ---------------- MAKE TRUE LFM ----------------
% Standard LFM phase:
% s(t) = w(t) * exp(j*2*pi*( fStart*t + 0.5*k*t^2 )) * exp(j*2*pi*fOffset*t)
phase = 2*pi*( fStart*t + 0.5*k*(t.^2) ) + 2*pi*fOffset*t;
s0    = exp(1j*phase);

% Window/taper (does change MF coefficients)
w = makeWindow(winType, N, kaiserBeta, taylorNbar, taylorSLL);
s = w .* s0;

%% ---------------- MATCHED FILTER ----------------
h = conj(flipud(s));   % h[n] = conj(s[N-1-n])

%% ---------------- SIMULATE RECEIVED SIGNAL ----------------
Lr = delaySamp + N + 200;
r  = complex(zeros(Lr,1));
r(delaySamp + (1:N)) = alpha * s;

% Add AWGN
sigP   = mean(abs(r).^2);
noiseP = sigP / (10^(SNRdB/10));
noise  = sqrt(noiseP/2) * (randn(size(r)) + 1j*randn(size(r)));
r = r + noise;

%% ---------------- MATCH FILTER OUTPUT ----------------
y = conv(r, h);
ny = (0:length(y)-1).';

[pk, pkIdx] = max(abs(y));

%% ---------------- ALL PLOTS IN ONE FIGURE ----------------
figure('Name','LFM Matched Filtering (single figure)','Color','w');
tl = tiledlayout(3,2,'Padding','compact','TileSpacing','compact');
title(tl, sprintf(['LFM: PW=%.1f us, Fs=%.1f MHz, fStart=%.2f MHz, fEnd=%.2f MHz, ' ...
                   'k=%.2e Hz/s (%s), fOffset=%.2f MHz, win=%s'], ...
                   PW*1e6, Fs/1e6, fStart/1e6, fEnd/1e6, k, ...
                   ternary(k>=0,"UP","DOWN"), fOffset/1e6, winType));

% 1) s(t) real/imag
nexttile;
plot(t*1e6, real(s), t*1e6, imag(s));
grid on; xlabel('Time within pulse (\mus)'); ylabel('Amplitude');
title('Reference/Tx waveform s(t): Re/Im');
legend('Re\{s\}','Im\{s\}','Location','best');

% 2) s(t) instantaneous frequency (ideal)
% f_inst(t) = fStart + k*t + fOffset
nexttile;
f_inst = fStart + k*t + fOffset;
plot(t*1e6, f_inst/1e6);
grid on; xlabel('Time within pulse (\mus)'); ylabel('Freq (MHz)');
title('Instantaneous frequency f(t) = fStart + k t + fOffset');

% 3) Matched filter taps magnitude (first M taps)
nexttile;
M = min(N, 200);
stem(0:M-1, abs(h(1:M)), 'filled');
grid on; xlabel('Tap index n'); ylabel('|h[n]|');
title(sprintf('Matched filter taps |h[n]| (first %d taps)', M));

% 4) Matched filter taps phase (first M taps)
nexttile;
plot(0:M-1, unwrap(angle(h(1:M))));
grid on; xlabel('Tap index n'); ylabel('Phase (rad)');
title(sprintf('Matched filter tap phase angle(h[n]) (first %d taps)', M));

% 5) Input |r[n]| (zoom around echo)
nexttile;
nr = (0:length(r)-1).';
i1 = max(1, delaySamp - round(0.2*N));
i2 = min(length(r), delaySamp + round(1.6*N));
plot(nr(i1:i2), abs(r(i1:i2)));
grid on; xlabel('Sample index'); ylabel('|r[n]|');
title('Received magnitude |r[n]| (zoom)');

% 6) Output |y[n]| (zoom around peak)
nexttile;
zoomSpan = round(2.5*N);
j1 = max(1, pkIdx-zoomSpan);
j2 = min(length(y), pkIdx+zoomSpan);
plot(ny(j1:j2), abs(y(j1:j2)));
grid on; xlabel('Output sample index'); ylabel('|y[n]|');
title(sprintf('Matched filter output |y[n]| (zoom), peak=%.3g @ idx=%d', pk, pkIdx));

%% ---------------- HELPERS ----------------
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
