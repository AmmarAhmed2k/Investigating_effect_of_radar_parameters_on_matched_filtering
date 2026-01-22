%% LFM Matched Filtering: Compare TWO parameter sets + coefficient differences (single figure)
% - Time starts at 0
% - Chirp defined by fStart -> fEnd (+ optional fOffset)
% - Runs Case A and Case B
% - Plots both outputs + shows difference in matched-filter coefficients

clear; clc; close all;

%% ===================== CASE A (BASELINE) =====================
A.PW      = 40e-6;     % [s]
A.Fs      = 40e6;      % [Hz]
A.fStart  = 0e6;       % [Hz] (baseband start)
A.fEnd    = 10e6;      % [Hz] (baseband end)  (DOWN if < fStart)
A.fOffset = 0e6;       % [Hz]
A.winType = "rect";    % "rect","hamming","hann","taylor","kaiser"
A.kaiserBeta = 6;
A.taylorNbar = 4;
A.taylorSLL  = -30;

A.delaySamp = 600;
A.SNRdB     = 25;
A.alpha     = 1.0*exp(1j*0.7);

%% ===================== CASE B (CHANGED) ======================
% Try changing one or more parameters to see tap differences
B = A;
% B.PW      = 20e-6;     % change PW
  B.fStart  = 8e6;       % [Hz] (baseband start)
  B.fEnd    = 0e6;       % change bandwidth (end freq)
% B.fOffset = 0.5e6;   % add freq offset
% B.winType = "hamming"; % change window (will change tap magnitudes)
% B.delaySamp = 600;     % keep same delay for easier comparison
% B.SNRdB     = 50;
% B.alpha     = 1.0*exp(1j*0.7);

%% ===================== RUN BOTH CASES ========================
resA = runCase(A, 7);   % seed for repeatable noise
resB = runCase(B, 7);   % same seed -> fair compare

%% ===================== COEFFICIENT DIFFERENCE =================
% Coeff lengths may differ if PW or Fs differs. Compare over common length.
Lmin = min(length(resA.h), length(resB.h));

hA = resA.h(1:Lmin);
hB = resB.h(1:Lmin);

dh = hB - hA;

% Normalized difference metrics (simple + useful)
relL2 = norm(dh) / max(norm(hA), eps);        % relative L2 change
maxAbs = max(abs(dh));
maxRel = max(abs(dh) ./ max(abs(hA), eps));   % max relative pointwise change

%% ===================== PLOTS (SINGLE FIGURE) ==================
figure('Name','Two-case LFM MF Comparison','Color','w');
tl = tiledlayout(4,3,'Padding','compact','TileSpacing','compact');
title(tl, sprintf(['CASE A vs CASE B | Tap-diff metrics over first %d taps:  ' ...
                   'relL2=%.3g,  max|dh|=%.3g,  maxRel=%.3g'], ...
                   Lmin, relL2, maxAbs, maxRel));

% ---- Row 1: Waveforms ----
nexttile; plot(resA.t*1e6, real(resA.s), resA.t*1e6, imag(resA.s)); grid on;
xlabel('\mus'); ylabel('Amp'); title('Case A: s(t) Re/Im'); legend('Re','Im','Location','best');

nexttile; plot(resB.t*1e6, real(resB.s), resB.t*1e6, imag(resB.s)); grid on;
xlabel('\mus'); ylabel('Amp'); title('Case B: s(t) Re/Im'); legend('Re','Im','Location','best');

nexttile;
plot(resA.t*1e6, resA.f_inst/1e6, resB.t*1e6, resB.f_inst/1e6);
grid on; xlabel('\mus'); ylabel('MHz'); title('Instantaneous frequency (A vs B)');
legend('A','B','Location','best');

% ---- Row 2: Tap magnitudes and phases ----
M = min(200, Lmin);
nn = 0:M-1;

nexttile; stem(nn, abs(resA.h(1:M)), 'filled'); grid on;
xlabel('n'); ylabel('|h|'); title('Case A: |h[n]| (first taps)');

nexttile; stem(nn, abs(resB.h(1:M)), 'filled'); grid on;
xlabel('n'); ylabel('|h|'); title('Case B: |h[n]| (first taps)');

nexttile; stem(nn, abs(dh(1:M)), 'filled'); grid on;
xlabel('n'); ylabel('|h_B-h_A|'); title('Tap magnitude difference |dh[n]|');

nexttile; plot(nn, unwrap(angle(resA.h(1:M)))); grid on;
xlabel('n'); ylabel('rad'); title('Case A: angle(h[n])');

nexttile; plot(nn, unwrap(angle(resB.h(1:M)))); grid on;
xlabel('n'); ylabel('rad'); title('Case B: angle(h[n])');

nexttile; plot(nn, unwrap(angle(dh(1:M) + 1e-12))); grid on;
xlabel('n'); ylabel('rad'); title('angle(dh[n]) (for reference)');

% ---- Row 3: Received zoom ----
nexttile;
plot(resA.nr(resA.rZoomIdx), abs(resA.r(resA.rZoomIdx))); grid on;
xlabel('sample'); ylabel('|r|'); title('Case A: |r[n]| (zoom)');

nexttile;
plot(resB.nr(resB.rZoomIdx), abs(resB.r(resB.rZoomIdx))); grid on;
xlabel('sample'); ylabel('|r|'); title('Case B: |r[n]| (zoom)');

nexttile;
axis off;
text(0,0.85, "Parameter summary:", 'FontWeight','bold');
text(0,0.70, caseSummary("A", A));
text(0,0.35, caseSummary("B", B));

% ---- Row 4: Output zoom ----
nexttile;
plot(resA.ny(resA.yZoomIdx), abs(resA.y(resA.yZoomIdx))); grid on;
xlabel('sample'); ylabel('|y|'); title(sprintf('Case A: |y| zoom (peak=%.3g @ %d)', resA.pk, resA.pkIdx));

nexttile;
plot(resB.ny(resB.yZoomIdx), abs(resB.y(resB.yZoomIdx))); grid on;
xlabel('sample'); ylabel('|y|'); title(sprintf('Case B: |y| zoom (peak=%.3g @ %d)', resB.pk, resB.pkIdx));

nexttile;
% Overlay normalized outputs (for shape comparison)
yA = abs(resA.y); yB = abs(resB.y);
yA = yA / max(yA); yB = yB / max(yB);
plot(resA.ny, yA); hold on; plot(resB.ny, yB); hold off;
grid on; xlabel('sample'); ylabel('Normalized |y|');
title('Normalized |y| (A vs B)'); legend('A','B','Location','best');

%% ===================== HELPER FUNCTIONS ======================
function res = runCase(P, seed)
    % Derived
    N  = round(P.PW * P.Fs);
    if N < 8, error("PW*Fs too small."); end
    Ts = 1/P.Fs;

    n = (0:N-1).';
    t = n*Ts;

    k = (P.fEnd - P.fStart)/P.PW;           % Hz/s (sign indicates UP/DOWN)
    phase = 2*pi*( P.fStart*t + 0.5*k*(t.^2) ) + 2*pi*P.fOffset*t;

    s0 = exp(1j*phase);
    w  = makeWindow(P.winType, N, P.kaiserBeta, P.taylorNbar, P.taylorSLL);
    s  = w .* s0;

    h  = conj(flipud(s));

    % Receive buffer
    Lr = P.delaySamp + N + 200;
    r  = complex(zeros(Lr,1));
    r(P.delaySamp + (1:N)) = P.alpha * s;

    % Noise (repeatable)
    rng(seed);
    sigP   = mean(abs(r).^2);
    noiseP = sigP / (10^(P.SNRdB/10));
    r = r + sqrt(noiseP/2) * (randn(size(r)) + 1j*randn(size(r)));

    % MF output
    y  = conv(r, h);
    [pk, pkIdx] = max(abs(y));

    nr = (0:length(r)-1).';
    ny = (0:length(y)-1).';

    % Zoom indices for r and y
    r1 = max(1, P.delaySamp - round(0.2*N));
    r2 = min(length(r), P.delaySamp + round(1.6*N));
    rZoomIdx = r1:r2;

    span = round(2.5*N);
    y1 = max(1, pkIdx-span);
    y2 = min(length(y), pkIdx+span);
    yZoomIdx = y1:y2;

    f_inst = P.fStart + k*t + P.fOffset;

    % Pack results
    res.P = P;
    res.N = N;
    res.Ts = Ts;
    res.t = t;
    res.s = s;
    res.h = h;
    res.r = r;
    res.y = y;
    res.pk = pk;
    res.pkIdx = pkIdx;
    res.nr = nr;
    res.ny = ny;
    res.rZoomIdx = rZoomIdx;
    res.yZoomIdx = yZoomIdx;
    res.f_inst = f_inst;
end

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

function s = caseSummary(tag, P)
    dirStr = "UP"; 
    if (P.fEnd - P.fStart) < 0, dirStr = "DOWN"; end
    s = sprintf(['%s: PW=%.1fus, Fs=%.1fMHz, fStart=%.2fMHz, fEnd=%.2fMHz (%s), ' ...
                 'fOffset=%.2fMHz, win=%s'], ...
                 tag, P.PW*1e6, P.Fs/1e6, P.fStart/1e6, P.fEnd/1e6, dirStr, ...
                 P.fOffset/1e6, string(P.winType));
end
