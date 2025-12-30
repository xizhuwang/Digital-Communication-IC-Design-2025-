%% ================================================================
%  Digital Communication IC Design - HW5 Main 
%  Author: M11307409 王璽鑄
%  Notes:
%    - Q1 uses HW4.mat. Variable may be named OFDMTx / OFDM_Tx / x.
%    - Q2 uses HW5-2.mat with RxSignal. ZC: N=17, u=11. Long preamble uses 27 samples.
%      We build a 27-sample periodic extension and **do not wrap during LS** (indices 1..27).
%    - Q3 uses HW5-3.mat with SP16 (length 16, ±1), StorageSignal (1x26), StorageSignalwithNoise (1x26).
%      R(v) = sum_{n=1..16} StorageSignal(n+v+5) * SP16(n), v = -5..5. Decision v_hat = argmax |R(v)|.
%    - Q3 will export S0.10-quantized testbench data under ./tb/
% ================================================================
clear; close all; clc;
rng(9,'twister');

outdir = 'figs';
if ~exist(outdir,'dir'), mkdir(outdir); end
set(0,'DefaultLineLineWidth',1.2);
set(0,'DefaultAxesFontSize',12);

fprintf('== HW5 Main ==\n');

%% ------------------------- Q1 -----------------------------------
% CFO ambiguity check with repeated preamble (best case: no channel/noise)
N  = 128;             % FFT size
L  = 64;              % repetition length for metric
R  = 96;              % correlation window
epsilon_true = -2.7;  % normalized CFO ε

fprintf('\n[Q1] CFO estimation from repeated preamble (Schmidl–Cox style)\n');

% ---- Load tx waveform from HW4.mat ----
x = [];
if exist('HW4.mat','file'); S = load('HW4.mat'); else; S = struct(); end
% try common variable names
if isfield(S,'OFDMTx'),     x = S.OFDMTx(:).';
elseif isfield(S,'OFDM_Tx'),x = S.OFDM_Tx(:).';
elseif isfield(S,'x'),      x = S.x(:).';
end
% fallback demo (still valid for debugging)
if isempty(x)
    warning('HW4.mat not found or variable name mismatch. Using a demo preamble.');
    Ls = 64; pre = exp(1j*2*pi*(0:Ls-1)/7);
    preamble = [pre pre]; ofdm_syms = zeros(1, 3*N);
    x = [preamble ofdm_syms];
end

% normalized CFO model: Δf * n * Ts = ε * n / N
n = 0:length(x)-1;
y = x .* exp(1j*2*pi*epsilon_true*(n/N));

% compute delay-and-correlation metric |Phi_DD(n)|
valid_n = (L+R) : (length(y)-1);
Phi = zeros(size(valid_n));
for ii = 1:length(valid_n)
    nn = valid_n(ii);
    seg1 = y(nn-(0:R-1));        % length R
    seg2 = y(nn-L-(0:R-1));      % length R, delayed by L
    Phi(ii) = abs(sum(seg1 .* conj(seg2)));
end

[peakY, idx] = max(Phi);
peakX = valid_n(idx);
nDD_hat = peakX;

% CFO estimate (fractional part within ±N/(2L))
seg1 = y(nDD_hat-(0:R-1));
seg2 = y(nDD_hat-L-(0:R-1));
epsilon_hat = (N/(2*pi*L)) * angle(sum(seg1 .* conj(seg2)));

% ambiguity interval and folded value
cfo_range = N/(2*L); % ± N/(2L)
epsilon_fold = fold_to_interval(epsilon_true, -cfo_range, +cfo_range);

fprintf('  Peak at n = %d, |Phi| = %.4f\n', nDD_hat, peakY);
fprintf('  n_DD^ (argmax) = %d\n', nDD_hat);
fprintf('  Estimated epsilon_hat = %.6f\n', epsilon_hat);
fprintf('  Measurable range: ±N/(2L) = ±%.3f -> ambiguity of integer CFO\n', cfo_range);
fprintf('  True epsilon = %.2f folds to fractional part ≈ %.2f.\n', epsilon_true, epsilon_fold);

% plot and save
figure; plot(valid_n, Phi, 'LineWidth',1.4); grid on;
hold on; plot(peakX, peakY, 'ro','MarkerSize',6,'LineWidth',1.4);
xlabel('n'); ylabel('| \Phi_{DD}(n) |');
title(sprintf('Q1: Delay-and-correlation metric (L=%d, R=%d, N=%d)',L,R,N));
text(peakX, peakY, sprintf('  (n=%d, %.3f)', peakX, peakY));
safe_savefig(gcf, fullfile(outdir,'Q1_Phi_metric.png'));

%% ------------------------- Q2 -----------------------------------
% Channel estimation with Zadoff–Chu (CAZAC) long preamble (4 taps)
fprintf('\n[Q2] ZC-based channel estimation (LS, 4 taps)\n');

% expected: HW5-2.mat containing RxSignal (complex, length ~103)
RxSignal = [];
if exist('HW5-2.mat','file')
    S2 = load('HW5-2.mat');
    if isfield(S2,'RxSignal'), RxSignal = S2.RxSignal(:).'; end
end
if isempty(RxSignal)
    warning('HW5-2.mat / RxSignal missing. Synthesizing a demo so the code runs.');
    % demo: 3x repeated ZC through 4-tap channel + noise + some tail
    Nzc = 17; u = 11; s_zc = zc_seq(Nzc, u);
    h_true = [1.0 0.4*exp(1j*0.6) 0.2*exp(-1j*1.0) 0.1*exp(1j*2.0)];
    pre_rep = repmat(s_zc, [1, 3]); z_clean = filter(h_true, 1, pre_rep);
    SNRdB = 25; z_noisy = awgn_like(z_clean, SNRdB);
    RxSignal = [z_noisy, 0.2*exp(1j*2*pi*(0:30)/13)];
end

% ZC parameters & construct 27-sample "long preamble sequence" (periodic extension)
Nzc = 17; u = 11;
sN = zc_seq(Nzc, u);              % length 17
s27 = sN(mod((0:26), Nzc)+1);     % 27 samples, periodic extension
% (a) find preamble start by correlating with the 17-sample kernel
[c_arr, k_arr] = sliding_corr(RxSignal, sN);
[~, iBest] = max(abs(c_arr));
k0 = k_arr(iBest);   % 1-based start of the 17-sample match
fprintf('  Preamble start (best match to N=%d,u=%d) at sample k0 = %d (1-based)\n', Nzc, u, k0);

% We will use the next 27 received samples as the long preamble window
% z(m) = RxSignal(k0-1 + m), m = 1..27 corresponds to s_i, i=1..27
if (k0 + 27 - 1) > numel(RxSignal)
    error('RxSignal too short to extract 27-sample long preamble starting at k0.');
end
z_win = RxSignal(k0 + (0:26));    % length 27, 1-based in MATLAB

% (a) Maximum usable m-range without touching user data when Lh=4
% Non-circular: z(m) = sum_{r=0..3} h_r * s_{m-r}, require (m-r)∈[1..27]
m1 = 4; m2 = 27;                   % 1-based inside the 27-sample window
fprintf('  (a) Max index range usable: m in [%d, %d] within the 27-sample preamble (1-based)\n', m1, m2);
fprintf('      Corresponding RxSignal indices: [%d .. %d]\n', k0 + (m1-1), k0 + (m2-1));

% (b) Build LS system z = S h for Lh=4 with **non-wrap** indices (use only 1..27 of s)
Lh = 4;
m_vec = m1:m2;                     % all usable equations
M = numel(m_vec);
Smat = zeros(M, Lh);
z = zeros(M,1);
for ii = 1:M
    m = m_vec(ii);                 % 1..27
    z(ii) = z_win(m);              % received at index m
    for r = 0:(Lh-1)
        i = m - r;                 % i must be 1..27 (guaranteed by m-range)
        Smat(ii, r+1) = s27(i);
    end
end
% LS estimate (overdetermined: M=24, Lh=4)
h_hat = (Smat' * Smat) \ (Smat' * z);

% Print the (b) requested index ranges for each tap
for r = 0:(Lh-1)
    ia = m1 - r; ib = m2 - r;      % i-range used for tap h_r (1..27)
    fprintf('  (b) For h_%d, s_i used with i in [%d, %d] (within 1..27), z(m) with m in [%d, %d]\n', ...
        r, ia, ib, m1, m2);
end

% reconstruction check
z_hat = Smat * h_hat;
nmse = norm(z - z_hat)^2 / max(eps, norm(z)^2);

fprintf('  Estimated taps h = [h0 h1 h2 h3]:\n'); disp(h_hat(:).');
fprintf('  NMSE (reconstruction on used window) = %.3e\n', nmse);

% plot: h[n] time-domain
figure; 
stem(0:Lh-1, real(h_hat), 'filled'); hold on;
stem(0:Lh-1, imag(h_hat), 'filled','Marker','s');
grid on; xlabel('tap index n'); ylabel('value');
legend('Re\{h\}','Im\{h\}','Location','best');
title('Q2: Estimated 4-tap impulse response $\hat{h}$','Interpreter','latex');
safe_savefig(gcf, fullfile(outdir,'Q2_h_time.png'));

% plot frequency response over 128 subcarriers
Hf = fft(h_hat, 128);
figure;
plot(20*log10(abs(Hf) + 1e-12)); grid on;
xlabel('subcarrier index'); ylabel('|H| (dB)');
title('Q2: Estimated channel frequency response (128-pt)');
safe_savefig(gcf, fullfile(outdir,'Q2_H_freq.png'));

% (c) Max number of channel taps Lh_max (non-circular):
% M = 27 - (Lh-1);  require M >= Lh  => 28 >= 2*Lh  => Lh_max = 14
Lh_max = floor(28/2);
fprintf('  (c) Maximum number of channel taps this system can estimate: Lh_max = %d\n', Lh_max);

%% ------------------------- Q3 -----------------------------------
% Fine symbol timing: correlator bank per assignment (v ∈ [-5..5], 16-pt kernel SP16)
fprintf('\n[Q3] Fine symbol timing by correlator bank (per SP16, 16-pt, v=-5..5)\n');

SP16 = []; StorageSignal = []; StorageSignalwithNoise = [];
if exist('HW5-3.mat','file')
    S3 = load('HW5-3.mat');
    if isfield(S3,'SP16'), SP16 = S3.SP16(:).'; end         % expect 1x16, real ±1
    if isfield(S3,'StorageSignal'), StorageSignal = S3.StorageSignal(:).'; end % 1x26 complex
    if isfield(S3,'StorageSignalwithNoise'), StorageSignalwithNoise = S3.StorageSignalwithNoise(:).'; end
end
if isempty(SP16) || numel(SP16)~=16
    error('SP16 not found or length ~=16 in HW5-3.mat');
end
if isempty(StorageSignal) || numel(StorageSignal)~=26
    error('StorageSignal not found or length ~=26 in HW5-3.mat');
end
if isempty(StorageSignalwithNoise) || numel(StorageSignalwithNoise)~=26
    warning('StorageSignalwithNoise missing or not 26; noisy case will be skipped.');
end

v_set = -5:5; Nv = numel(v_set);

% (a) noiseless case
R_clean = zeros(1,Nv);
for k = 1:Nv
    v = v_set(k);
    idx = (1:16) + (v + 5);       % 1..26 guaranteed for v in [-5..5]
    R_clean(k) = sum( StorageSignal(idx) .* SP16(1:16) );
end
[~,imax] = max(abs(R_clean)); vhat_clean = v_set(imax);
fprintf('  (a) v_hat (clean) = %d\n', vhat_clean);

% Plot |R(v)| (clean)
figure; stem(v_set, abs(R_clean), 'filled'); grid on;
xlabel('v'); ylabel('|R(v)|'); title('Q3: |R(v)| (clean)');
safe_savefig(gcf, fullfile(outdir,'Q3_Rv_clean.png'));

% (b) noisy case
if ~isempty(StorageSignalwithNoise)
    R_noisy = zeros(1,Nv);
    for k = 1:Nv
        v = v_set(k);
        idx = (1:16) + (v + 5);
        R_noisy(k) = sum( StorageSignalwithNoise(idx) .* SP16(1:16) );
    end
    [vals,ord] = sort(abs(R_noisy),'descend');
    vhat_noisy = v_set(ord(1));
    margin_dB = 20*log10( vals(1) / max(vals(2), eps) );
    fprintf('  (b) v_hat (noisy) = %d, detection margin = %.2f dB (vs 2nd best at v=%d)\n', ...
            vhat_noisy, margin_dB, v_set(ord(2)));
    % Plot |R(v)| (noisy)
    figure; stem(v_set, abs(R_noisy), 'filled'); grid on;
    xlabel('v'); ylabel('|R(v)|'); title('Q3: |R(v)| (noisy)');
    safe_savefig(gcf, fullfile(outdir,'Q3_Rv_noisy.png'));
else
    vhat_noisy = NaN; margin_dB = NaN;
end

%% ------------------------- Q3 TB export --------------------
tbdir = 'tb';
if ~exist(tbdir,'dir'), mkdir(tbdir); end

% (1) SP16 -> 16-bit mask (bit0 = SP16[1], 0=+1, 1=-1), write hex
sp_bits = uint16(0);
for n = 1:16
    if SP16(n) < 0
        sp_bits = bitor(sp_bits, bitshift(uint16(1), n-1));
    end
end
fn_sphex = fullfile(tbdir,'tb_sp16_bits.hex');
fid = fopen(fn_sphex,'w'); fprintf(fid,'16''h%04X\n', sp_bits); fclose(fid);

% (2) StorageSignal / StorageSignalwithNoise -> S0.10 two's-complement binary (11 bits)
[ci, cq] = quant_s0_10_to_bin(StorageSignal);
write_mem_bin(fullfile(tbdir,'tb_in_clean_i.mem'), ci);
write_mem_bin(fullfile(tbdir,'tb_in_clean_q.mem'), cq);

if ~isnan(vhat_noisy)
    [ni, nq] = quant_s0_10_to_bin(StorageSignalwithNoise);
    write_mem_bin(fullfile(tbdir,'tb_in_noisy_i.mem'), ni);
    write_mem_bin(fullfile(tbdir,'tb_in_noisy_q.mem'), nq);
end

% (3) Expectations
fn_ec = fullfile(tbdir,'tb_expect_clean.txt');
fid = fopen(fn_ec,'w');
fprintf(fid,'v_hat_clean = %d\n', vhat_clean);
fclose(fid);

if ~isnan(vhat_noisy)
    fn_en = fullfile(tbdir,'tb_expect_noisy.txt');
    fid = fopen(fn_en,'w');
    fprintf(fid,'v_hat_noisy = %d\nmargin_dB = %.3f\n', vhat_noisy, margin_dB);
    fclose(fid);
end

fprintf('\n[Q3] Testbench files written under %s :\n', tbdir);
fprintf('  - tb_sp16_bits.hex (LSB=SP16[1], 0=+1,1=-1, hex)\n');
fprintf('  - tb_in_clean_i.mem / tb_in_clean_q.mem (26 lines, 11-bit two''s complement, binary)\n');
if ~isnan(vhat_noisy)
    fprintf('  - tb_in_noisy_i.mem / tb_in_noisy_q.mem (26 lines, 11-bit two''s complement, binary)\n');
end
fprintf('  - tb_expect_clean.txt / tb_expect_noisy.txt\n');

fprintf('\n== Done. Figures saved under ./figs, TB data under ./tb ==\n');

%% ======================= Local functions =========================
function e_fold = fold_to_interval(e, a, b)
% fold real scalar e into (a, b] interval
L = b - a; e_fold = mod(e - a, L) + a;
end

function s = zc_seq(N,u)
% Zadoff–Chu root-u, length-N
n = 0:N-1;
s = exp(-1j*pi*u.*(n.*(n+1))/N);
end

function [c_arr, k_arr] = sliding_corr(x, s)
% slide length-|s| template over x; return sum x(k:k+N-1)*conj(s)
Nx = numel(x); Ns = numel(s);
M = Nx - Ns + 1; c_arr = zeros(1, max(M,0)); k_arr = 1:M;
for k = 1:M
    seg = x(k:k+Ns-1);
    c_arr(k) = sum(seg .* conj(s));
end
end

function y = awgn_like(x, SNRdB)
Px = mean(abs(x).^2);
N0 = Px / (10.^(SNRdB/10));
noise = sqrt(N0/2) * (randn(size(x)) + 1j*randn(size(x)));
y = x + noise;
end

function safe_savefig(fig_handle, fullpath_png)
% Hide axes toolbar then save (robust)
try
    ax = get(fig_handle,'CurrentAxes');
    if ~isempty(ax) && isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
catch
    % ignore
end
try
    exportgraphics(fig_handle, fullpath_png, 'Resolution', 220);
catch
    warning('exportgraphics not available, using saveas instead.');
    saveas(fig_handle, fullpath_png);
end
end

% ===== TB helpers =====
function [bi, bq] = quant_s0_10_to_bin(xc)
% Quantize complex xc to S0.10 (11-bit two's complement) and return
% 26x1 string arrays of binary tokens (11 chars per line) for $readmemb.
xr = real(xc); xi = imag(xc);
% clip to [-1, 1-2^-10]
xr = min(1-2^-10, max(-1, xr));
xi = min(1-2^-10, max(-1, xi));
% scale to integers
Qr = round(xr * 2^10);  % in [-1024, +1023]
Qi = round(xi * 2^10);
% two's complement wrap for negatives
Qr_tc = mod(Qr, 2^11);
Qi_tc = mod(Qi, 2^11);
% to binary strings width 11
bi = string(dec2bin(Qr_tc, 11));
bq = string(dec2bin(Qi_tc, 11));
end

function write_mem_bin(fn, bin_lines)
fid = fopen(fn,'w');
for k = 1:numel(bin_lines)
    fprintf(fid,'%s\n', bin_lines(k));
end
fclose(fid);
end
