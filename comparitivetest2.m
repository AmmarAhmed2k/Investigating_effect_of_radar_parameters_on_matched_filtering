%% LFM Matched Filtering Exercises:
% (1) Hold BANDWIDTH B constant while PW changes
% (2) Hold SLOPE k constant while PW changes
% - Time starts at 0
% - Chirp defined by fStart -> fEnd
% - Shows coefficient differences and output differences in ONE figure each

%%
%{
What you should observe

Exercise 1 (B constant, PW changes):
    -Mainlobe width (resolution) stays ~set by B, but peak/processing gain increases with longer PW.
    -MF tap length changes (more taps), and phase evolution differs because k=B/PW changes.
Exercise 2 (k constant, PW changes):
    -Bandwidth increases with PW (𝐵=𝑘⋅𝑃𝑊), so resolution improves (narrower mainlobe).
    -MF taps change in both length and phase law, and output peak shape changes noticeably.
%}


clear; clc; close all;

%% ===================== COMMON SETTINGS =====================
Fs      = 40e6;      % [Hz]
fStart  = 0e6;       % [Hz] baseband start
fOffset = 0e6;       % [Hz]
winType = "rect";    % "rect","hamming","hann","taylor","kaiser"

% RX sim (keep same for fair comparisons)
delaySamp = 600;
SNRdB     = 25;
alpha     = 1.0*exp(1j*0.7);
seed      = 7;

% Window params (if used)
kaiserBeta = 6;
taylorNbar = 4;
taylorSLL  = -30;

% Compare tap plots over first M taps
Mmax = 250;

%% =====================================================================
%% EXERCISE 1: Hold B constant, change PW
%% =====================================================================
Bconst = 10e6;      % fixed bandwidth [Hz]
PW_A   = 40e-6;     % [s]
PW_B   = 60e-6;     % [s] changed PW (B stays same)

A1 = makeParam(Fs,fStart,fOffset,winType,kaiserBeta,taylorNbar,taylorSLL,delaySamp,SNRdB,alpha,PW_A,fStart+Bconst);
B1 = makeParam(Fs,fStart,fOffset,winType,kaiserBeta,taylorNbar,taylorSLL,delaySamp,SNRdB,alpha,PW_B,fStart+Bconst);

resA1 = runCase(A1, seed);
resB1 = runCase(B1, seed);

plotCompare(resA1,resB1,"Exercise 1: Hold B constant, change PW");

%% =====================================================================
%% EXERCISE 2: Hold k constant, change PW  (B = k*PW changes)
%% =====================================================================
kConst = Bconst / PW_A;   % pick slope based on the first case
PW_A2  = 40e-6;
PW_B2  = 60e-6;

% For fixed slope: fEnd = fStart + k*PW
A2 = makeParam(Fs,fStart,fOffset,winType,kaiserBeta,taylorNbar,taylorSLL,delaySamp,SNRdB,alpha,PW_A2, fStart + kConst*PW_A2);
B2 = makeParam(Fs,fStart,fOffset,winType,kaiserBeta,taylorNbar,taylorSLL,delaySamp,SNRdB,alpha,PW_B2, fStart + kConst*PW_B2);

resA2 = runCase(A2, seed);
resB2 = runCase(B2, seed);

plotCompare(resA2,resB2,"Exercise 2: Hold slope k constant, change PW (so B changes)");

%% ===================== FUNCTIONS =====================
function P = makeParam(Fs,fStart,fOffset,winType,kaiserBeta,taylorNbar,taylorSLL,delaySamp,SNRdB,alpha,PW,fEnd)
    P.Fs = Fs; P.fStart = fStart; P.fEnd = fEnd; P.fOffset = fOffset;
    P.winType = winType; P.kaiserBeta = kaiserBeta; P.taylorNbar = taylorNbar; P.taylorSLL = taylorSLL;
    P.delaySamp = delaySamp; P.SNRdB = SNRdB; P.alpha = alpha;
    P.PW = PW;
end

function res = runCase(P, seed)
    N  = round(P.PW * P.Fs);
    if N < 8, error("PW*Fs too small."); end
    Ts = 1/P.Fs;

    n = (0:N-1).';
    t = n*Ts;

    k = (P.fEnd - P.fStart)/P.PW; % Hz/s (UP if +, DOWN if -)
    phase = 2*pi*( P.fStart*t + 0.5*k*(t.^2) ) + 2*pi*P.fOffset*t;

    s0 = exp(1j*phase);
    w  = makeWindow(P.winType, N, P.kaiserBeta, P.taylorNbar, P.taylorSLL);
    s  = w .* s0;

    h  = conj(flipud(s));

    Lr = P.delaySamp + N + 200;
    r  = complex(zeros(Lr,1));
    r(P.delaySamp + (1:N)) = P.alpha * s;

    rng(seed);
    sigP   = mean(abs(r).^2);
    noiseP = sigP / (10^(P.SNRdB/10));
    r = r + sqrt(noiseP/2) * (randn(size(r)) + 1j*randn(size(r)));

    y  = conv(r, h);
    [pk, pkIdx] = max(abs(y));

    nr = (0:length(r)-1).';
    ny = (0:length(y)-1).';

    span = round(2.5*N);
    y1 = max(1, pkIdx-span);
    y2 = min(length(y), pkIdx+span);

    % Pack
    res.P=P; res.N=N; res.Ts=Ts; res.t=t; res.k=k;
    res.s=s; res.h=h; res.r=r; res.y=y;
    res.pk=pk; res.pkIdx=pkIdx;
    res.nr=nr; res.ny=ny;
    res.yZoomIdx = y1:y2;
    res.f_inst = P.fStart + k*t + P.fOffset;
end

function plotCompare(resA, resB, figTitle)
    % Compare taps over common length
    Lmin = min(length(resA.h), length(resB.h));
    hA = resA.h(1:Lmin);
    hB = resB.h(1:Lmin);
    dh = hB - hA;

    relL2  = norm(dh)/max(norm(hA), eps);
    maxAbs = max(abs(dh));
    maxRel = max(abs(dh)./max(abs(hA), eps));

    % Tap display length
    M = min([Lmin, 250]);

    figure('Name',figTitle,'Color','w');
    tl = tiledlayout(3,3,'Padding','compact','TileSpacing','compact');
    title(tl, sprintf('%s | Tap-diff over first %d taps: relL2=%.3g, max|dh|=%.3g, maxRel=%.3g', ...
        figTitle, Lmin, relL2, maxAbs, maxRel));

    % Row 1: Instantaneous freq
    nexttile;
    plot(resA.t*1e6, resA.f_inst/1e6); grid on;
    xlabel('\mus'); ylabel('MHz'); title('Case A: f(t)');
    nexttile;
    plot(resB.t*1e6, resB.f_inst/1e6); grid on;
    xlabel('\mus'); ylabel('MHz'); title('Case B: f(t)');
    nexttile;
    plot(resA.t*1e6, resA.f_inst/1e6); hold on;
    plot(resB.t*1e6, resB.f_inst/1e6); hold off;
    grid on; xlabel('\mus'); ylabel('MHz'); title('f(t) overlay'); legend('A','B','Location','best');

    % Row 2: Taps magnitude
    nn = 0:M-1;
    nexttile; stem(nn, abs(hA(1:M)),'filled'); grid on; title('Case A: |h|'); xlabel('n'); ylabel('|h|');
    nexttile; stem(nn, abs(hB(1:M)),'filled'); grid on; title('Case B: |h|'); xlabel('n'); ylabel('|h|');
    nexttile; stem(nn, abs(dh(1:M)),'filled'); grid on; title('|dh|=|hB-hA|'); xlabel('n'); ylabel('|dh|');

    % Row 3: Output magnitude zoom + summary text
    nexttile;
    plot(resA.ny(resA.yZoomIdx), abs(resA.y(resA.yZoomIdx))); grid on;
    xlabel('sample'); ylabel('|y|'); title(sprintf('Case A: |y| zoom (peak=%.3g)', resA.pk));

    nexttile;
    plot(resB.ny(resB.yZoomIdx), abs(resB.y(resB.yZoomIdx))); grid on;
    xlabel('sample'); ylabel('|y|'); title(sprintf('Case B: |y| zoom (peak=%.3g)', resB.pk));

    nexttile; axis off;
    text(0,0.90, "Case summaries:", 'FontWeight','bold');
    text(0,0.70, summaryLine("A",resA));
    text(0,0.50, summaryLine("B",resB));
    text(0,0.25, sprintf("What changes here?  PW_A=%.1fus, PW_B=%.1fus", ...
        resA.P.PW*1e6, resB.P.PW*1e6));
end

function s = summaryLine(tag,res)
    B = abs(res.P.fEnd - res.P.fStart);
    s = sprintf('%s: PW=%.1fus, Fs=%.1fMHz, fStart=%.2fMHz, fEnd=%.2fMHz, B=%.2fMHz, k=%.2e, win=%s', ...
        tag, res.P.PW*1e6, res.P.Fs/1e6, res.P.fStart/1e6, res.P.fEnd/1e6, ...
        B/1e6, res.k, string(res.P.winType));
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
