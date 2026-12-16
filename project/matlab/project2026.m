%% Signal Processing Systems in Robotics - Project 2026
% Complete solution: signal generation, spectrum, STFT, FIR/IIR filters, DWT.
% Frequency set used: row 3 of the task  (100 150 210 270 320 390 Hz).
% Toolboxes needed: Signal Processing Toolbox, Wavelet Toolbox.
% Each section (%%) can be run on its own with "Run Section" (Ctrl+Enter).

clc; clear; close all;

%% ===================== PART I: SIGNAL GENERATION =====================
% 1. Amplitudes: call the formula ONCE, save to a file, then always load it
%    so that every run of the script uses the same A1..A6.
if ~isfile('Amplituda.mat')
    Amplituda = round(abs(randn(6,1)*1.3)+1.1,1);   % formula from the task
    save('Amplituda.mat','Amplituda');
end
load('Amplituda.mat','Amplituda');
A = Amplituda;            % e.g. [1.6 1.8 1.6 2.6 1.2 1.9]'
disp('Amplitudes A1..A6:'); disp(A');

% 2. Frequencies (set 3)
F = [100 150 210 270 320 390];          % [Hz]

% 3. Sampling: highest frequency 390 Hz -> Nyquist needs Fs > 780 Hz.
%    Fs = 1000 Hz gives margin (Nyquist frequency 500 Hz).
Fs = 1000;                % sampling frequency [Hz]
T  = 1/Fs;                % sampling period [s]
L  = 1500;                % number of samples (1.5 s)
t  = (0:L-1)*T;           % time vector [s]

% 4. Original signal X11 (note: the 2nd component is a COSINE)
X11 = A(1)*sin(2*pi*F(1)*t) + A(2)*cos(2*pi*F(2)*t) + A(3)*sin(2*pi*F(3)*t) ...
    + A(4)*sin(2*pi*F(4)*t) + A(5)*sin(2*pi*F(5)*t) + A(6)*sin(2*pi*F(6)*t);

% 5. Noisy signal X12 = X11 + white Gaussian noise (std 1.2)
rng(1);                                   % repeatable noise
X12 = X11 + 1.2*randn(size(t));

snr_in = 10*log10(sum(X11.^2)/sum((X12-X11).^2));
fprintf('SNR of noisy signal: %.2f dB\n', snr_in);

% Fig. 1 - time course
figure('Name','Fig1');
subplot(2,1,1); plot(1000*t,X11); xlim([0 100]); grid on
title('Fig. 1a  Original signal X_{11}(t)'); xlabel('t [ms]'); ylabel('X_{11}');
subplot(2,1,2); plot(1000*t,X12,'r'); xlim([0 100]); grid on
title('Fig. 1b  Noisy signal X_{12}(t)'); xlabel('t [ms]'); ylabel('X_{12}');

%% ===================== SPECTRUM (FFT) =====================
% Helper: single-sided amplitude spectrum
[f, P11] = amp_spectrum(X11, Fs);
[~, P12] = amp_spectrum(X12, Fs);

figure('Name','Fig2');
subplot(2,1,1); plot(f,P11,'LineWidth',1.2); grid on; xlim([0 Fs/2])
title('Fig. 2a  Amplitude spectrum of X_{11}'); xlabel('f [Hz]'); ylabel('|P1(f)|');
subplot(2,1,2); plot(f,P12,'r','LineWidth',1.2); grid on; xlim([0 Fs/2])
title('Fig. 2b  Amplitude spectrum of X_{12}'); xlabel('f [Hz]'); ylabel('|P1(f)|');
% Peaks sit at 100,150,...,390 Hz with height = A_i.
% Noise spreads over ALL frequencies as a low "floor" (white noise).

%% ===================== STFT: window length & type =====================
wins   = {'rectwin','hann','hamming'};
Nwin   = [32 128 512];  % try also 64, 256, 1024                    % short / medium / long window
for s = 1:2
    if s==1, x = X11; nm='X_{11}'; else, x = X12; nm='X_{12}'; end
    figure('Name',sprintf('Fig%d',2+s));
    k = 0;
    for i = 1:numel(wins)
        for j = 1:numel(Nwin)
            k = k+1;
            w = feval(wins{i}, Nwin(j));
            subplot(3,3,k);
            spectrogram(x, w, round(0.75*Nwin(j)), max(512,Nwin(j)), Fs, 'yaxis');
            title(sprintf('%s, %s, N=%d (\\Deltaf=%.1f Hz)', nm, wins{i}, Nwin(j), Fs/Nwin(j)));
            colorbar off
        end
    end
    sgtitle(sprintf('Fig. %d  STFT of %s: rows = window type, columns = window length',2+s,nm));
end
% Short window -> good time resolution, poor frequency resolution (lines smear).
% Long window  -> sharp frequency lines, poor time resolution.
% Rectangular  -> narrowest main lobe but high side lobes (leakage "stripes").
% Hann/Hamming -> lower side lobes, cleaner picture, slightly wider lines.

%% ===================== PART II-a: ELLIPTIC BAND-STOP (X11) =====================
% Pass F1,F2 (100,150) and F5,F6 (320,390); block F3,F4 (210,270).
Wp = [160 310]/(Fs/2);    % pass-band edges (normalised to Nyquist)
Ws = [195 285]/(Fs/2);    % stop-band edges
Rp = 1;                    % max pass-band ripple [dB]
Rs = 40;                   % min stop-band attenuation [dB]
[n_bs, Wn_bs] = ellipord(Wp, Ws, Rp, Rs);     % LOWEST order meeting specs
[b_bs, a_bs]  = ellip(n_bs, Rp, Rs, Wn_bs, 'stop');
fprintf('Elliptic band-stop: ellipord order n = %d (filter order %d)\n', n_bs, 2*n_bs);
Y_bs = filtfilt(b_bs, a_bs, X11);  % zero-phase filtering (no delay)

figure('Name','Fig5'); plot_filter(b_bs, a_bs, Fs, 'Fig. 5  Elliptic band-stop');
compare_plot(t, X11, Y_bs, Fs, 'Fig. 6  Band-stop: X_{11} before / after');

%% ===================== PART II-b: LOW-PASS FIR (X12) =====================
% Keep F1,F2,F3 (<=210 Hz), remove F4,F5,F6 (>=270 Hz).  Cut-off ~240 Hz.
fpass = 220; fstop = 260;

% (1) FIR - window method fir1 (Hamming window by default)
N_fir1 = 80;                                   % filter order
b_fir1 = fir1(N_fir1, 240/(Fs/2), 'low', hamming(N_fir1+1));

% (2) FIR - equiripple Parks-McClellan firpm, order from firpmord
dev = [(10^(Rp/20)-1)/(10^(Rp/20)+1)  10^(-Rs/20)];
[N_pm, fo, ao, wt] = firpmord([fpass fstop], [1 0], dev, Fs);
b_pm = firpm(N_pm, fo, ao, wt);
fprintf('FIR fir1 order = %d, FIR firpm order = %d\n', N_fir1, N_pm);

% (3) IIR - Yule-Walker
N_yw = 10;
f_yw = [0 fpass fstop Fs/2]/(Fs/2);
m_yw = [1 1 0 0];
[b_yw, a_yw] = yulewalk(N_yw, f_yw, m_yw);

Y_fir1 = filter(b_fir1, 1, X12);
Y_pm   = filter(b_pm,   1, X12);
Y_yw   = filter(b_yw, a_yw, X12);

figure('Name','Fig7');  plot_filter(b_fir1, 1, Fs, 'Fig. 7  FIR low-pass (fir1)');
figure('Name','Fig8');  plot_filter(b_pm,   1, Fs, 'Fig. 8  FIR low-pass (firpm)');
figure('Name','Fig9');  plot_filter(b_yw, a_yw, Fs, 'Fig. 9  IIR low-pass (yulewalk)');

compare_plot(t, X12, Y_fir1, Fs, 'Fig. 10  fir1: X_{12} before / after');
compare_plot(t, X12, Y_pm,   Fs, 'Fig. 11  firpm: X_{12} before / after');
compare_plot(t, X12, Y_yw,   Fs, 'Fig. 12  yulewalk: X_{12} before / after');

% Impulse responses
figure('Name','Fig13');
subplot(3,1,1); impz(b_fir1,1,100,Fs);  title('Fig. 13a  Impulse response fir1');
subplot(3,1,2); impz(b_pm,1,100,Fs);    title('Fig. 13b  Impulse response firpm');
subplot(3,1,3); impz(b_yw,a_yw,100,Fs); title('Fig. 13c  Impulse response yulewalk');

% Transfer functions H(z) = B(z)/A(z) shown in the editor/command window
disp('--- Transfer functions ---');
H_bs   = tf(b_bs, a_bs, T, 'Variable','z^-1')   %#ok<NOPTS>
H_fir1 = tf(b_fir1, 1,  T, 'Variable','z^-1');
H_pm   = tf(b_pm,   1,  T, 'Variable','z^-1');
H_yw   = tf(b_yw, a_yw, T, 'Variable','z^-1')   %#ok<NOPTS>
% (FIR ones are long: display with  H_fir1  or  b_fir1  if needed)
fprintf('IIR yulewalk stable? %d (all |poles|<1)\n', all(abs(roots(a_yw))<1));

% How good is each low-pass filter?  Compare with the IDEAL output: only
% F1,F2,F3, no noise, shifted by the filter delay D (FIR delay = N/2 samples).
ref = @(D) A(1)*sin(2*pi*F(1)*(t-D/Fs)) + A(2)*cos(2*pi*F(2)*(t-D/Fs)) ...
         + A(3)*sin(2*pi*F(3)*(t-D/Fs));
k   = 201:L-200;                                   % skip start-up transient
sel = @(v) v(k);                                  % keep samples k only
q   = @(y,D) 10*log10(sum(sel(ref(D)).^2)/sum((sel(y)-sel(ref(D))).^2));
Dg  = 0:0.1:30;                                    % IIR: search best delay
qyw = arrayfun(@(D) q(Y_yw,D), Dg);
fprintf('SNR vs ideal: input %.1f dB | fir1 %.1f | firpm %.1f | yulewalk %.1f dB\n', ...
        q(X12,0), q(Y_fir1,N_fir1/2), q(Y_pm,N_pm/2), max(qyw));

%% ===================== PART III: DWT DENOISING (X12) =====================
% Procedure: 1) decompose with wavedec  2) shrink (threshold) detail coeffs
%            3) rebuild with waverec.  Small coefficients = noise -> set to 0.

% (a) "Textbook" version: db4, 3 levels, universal threshold, noise level
%     estimated from the finest details d1 (MAD/0.6745).
[C0, L0] = wavedec(X12, 3, 'db4');
s0  = median(abs(detcoef(C0,L0,1)))/0.6745;
th0 = s0*sqrt(2*log(length(X12)));
C0d = C0;  C0d(L0(1)+1:end) = wthresh(C0(L0(1)+1:end), 's', th0);
X_naive = waverec(C0d, L0, 'db4');
fprintf('Naive DWT: sigma est = %.2f (true 1.2), thr = %.2f, SNR %.2f dB\n', ...
        s0, th0, 10*log10(sum(X11.^2)/sum((X_naive-X11).^2)));
% -> FAILS: d1 covers 250-500 Hz and contains the 270/320/390 Hz sines, so
%    the noise estimate is ~3x too big and the threshold wipes out the signal.

% (b) Improved version: sym8, 5 levels, level-dependent SURE threshold,
%     noise std known from the task (1.2).
wname = 'sym8';  lev = 5;  sig = 1.2;
[C, Lc] = wavedec(X12, lev, wname);
Cd = C;
thr = zeros(1,lev);
for k = 1:lev
    d      = detcoef(C, Lc, k);                       % details of level k
    thr(k) = sig*thselect(d/sig, 'rigrsure');         % SURE threshold
    idx    = sum(Lc(1:end-k-1)) + (1:Lc(end-k));      % where d_k sits in C
    Cd(idx) = wthresh(d, 's', thr(k));                % soft thresholding
end
X_dwt = waverec(Cd, Lc, wname);
snr_dwt = 10*log10(sum(X11.^2)/sum((X_dwt-X11).^2));
fprintf('DWT (sym8, L=5, SURE): SNR %.2f dB -> %.2f dB\n', snr_in, snr_dwt);

figure('Name','Fig17');
for k = 1:lev
    subplot(lev+1,1,k); plot(detcoef(C,Lc,k)); hold on; yline([thr(k) -thr(k)],'--k'); grid on
    title(sprintf('Fig. 17  d%d (band %.1f-%.0f Hz)',k,Fs/2^(k+1),Fs/2^k));
end
subplot(lev+1,1,lev+1); plot(appcoef(C,Lc,wname,lev)); grid on
title(sprintf('Approximation a%d (band 0-%.1f Hz)',lev,Fs/2^(lev+1)));
compare_plot(t, X12, X_dwt, Fs, 'Fig. 18  DWT denoising: X_{12} before / after');

%% ===================== Local functions =====================
function [f, P1] = amp_spectrum(x, Fs)
    L  = length(x);  Y = fft(x);
    P2 = abs(Y/L);   P1 = P2(1:floor(L/2)+1);
    P1(2:end-1) = 2*P1(2:end-1);
    f  = Fs*(0:floor(L/2))/L;
end

function plot_filter(b, a, Fs, ttl)
    [H, w] = freqz(b, a, 2048, Fs);
    subplot(3,1,1); plot(w, abs(H)); grid on; ylabel('|H| (linear)'); title(ttl);
    subplot(3,1,2); plot(w, 20*log10(abs(H)+eps)); grid on; ylim([-100 5]); ylabel('|H| [dB]');
    subplot(3,1,3); plot(w, unwrap(angle(H))*180/pi); grid on; ylabel('phase [deg]'); xlabel('f [Hz]');
end

function compare_plot(t, x, y, Fs, ttl)
    figure('Name',ttl);
    [f, Px] = amp_spectrum(x, Fs); [~, Py] = amp_spectrum(y, Fs);
    subplot(2,1,1); plot(1000*t, x, 'Color',[.7 .7 .7]); hold on; plot(1000*t, y,'b');
    xlim([0 100]); grid on; legend('before','after'); xlabel('t [ms]'); title(ttl);
    subplot(2,1,2); plot(f, Px, 'Color',[.7 .7 .7]); hold on; plot(f, Py,'b');
    grid on; legend('before','after'); xlabel('f [Hz]'); ylabel('|P1(f)|');
end
