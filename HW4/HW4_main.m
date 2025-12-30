
%% Digital Communication IC Design - HW4 
% Author: 王璽鑄
% Student ID: M11307409

%% ========================================================================
clear; close all; clc;
rng(9,'twister');

outdir = 'figs';
if ~exist(outdir,'dir'), mkdir(outdir); end
set(0,'DefaultLineLineWidth',1.2);
set(0,'DefaultAxesFontSize',12);

fprintf('== Reproducibility ==\n'); s=rng; fprintf('RNG type: %s, Seed: %d\n',s.Type,s.Seed);
%% ========================================================================
%% ---------------- Q1. ULA & Beamforming ----------------
%% ========================================================================
N = 16; kd = pi; n = (0:N-1).';
theta_r = 0.30; theta_t = -0.20;  % rad
fprintf('\n=== Q1: Parameters ===\n');
fprintf('Rx AoA theta_r = %.4f rad (%.2f deg)\n', theta_r, rad2deg(theta_r));
fprintf('Tx AoD theta_t = %.4f rad (%.2f deg)\n', theta_t, rad2deg(theta_t));

aULA = @(theta) exp(1j * n * (kd * sin(theta))); % N x 1 steering
H1   = aULA(theta_r) * (aULA(theta_t))';          % for Q1(a) table only

% ----- Q1(a): 把 a_r, a_t^H, H1 放到同一頁表格圖 -----
ar  = aULA(theta_r);
atH = (aULA(theta_t))';
C_ar  = complexToCell(ar,  '%.4f%+ .4fi');
C_atH = complexToCell(atH, '%.4f%+ .4fi');
C_H1  = complexToCell(H1,  '%.4f%+ .4fi');

fig = figure('Name','Q1(a) — tables','Units','normalized',...
             'Position',[0.05 0.05 0.9 0.85],'Color','w');
axes('Parent',fig,'Position',[0.02 0.10 0.22 0.85],'Visible','off'); title('a_{ULA}(\theta_r)');
uitable('Parent',fig,'Data',C_ar,'Units','normalized','Position',[0.02 0.10 0.22 0.80],...
        'FontName','Consolas','FontSize',9,'ColumnName',[],'RowName',[]);
axes('Parent',fig,'Position',[0.27 0.86 0.71 0.10],'Visible','off'); title('a_{ULA}(\theta_t)^{H}');
uitable('Parent',fig,'Data',C_atH,'Units','normalized','Position',[0.27 0.86 0.71 0.10],...
        'FontName','Consolas','FontSize',9,'ColumnName',[],'RowName',[]);
axes('Parent',fig,'Position',[0.27 0.10 0.71 0.73],'Visible','off'); title('H_1 = a_r(\theta_r)a_t(\theta_t)^{H}');
uitable('Parent',fig,'Data',C_H1,'Units','normalized','Position',[0.27 0.10 0.71 0.73],...
        'FontName','Consolas','FontSize',9,'ColumnName',[],'RowName',[]);
try
    exportgraphics(fig, fullfile(outdir,'Q1a_tables_onepage.png'), 'Resolution',300);
    exportgraphics(fig, fullfile(outdir,'Q1a_tables_onepage.pdf'), 'ContentType','vector');
catch
    print(fig, fullfile(outdir,'Q1a_tables_onepage.png'), '-dpng', '-r300');
    print(fig, fullfile(outdir,'Q1a_tables_onepage.pdf'), '-dpdf', '-bestfit');
end

% helper
function C = complexToCell(M, fmt)
    if nargin<2, fmt = '%.4f%+ .4fi'; end
    C = cell(size(M));
    for r = 1:size(M,1)
        for c = 1:size(M,2)
            C{r,c} = sprintf(fmt, real(M(r,c)), imag(M(r,c)));
        end
    end
end

%% ----- Q1(b): DFT codebook search -----
mset = -N/2:N/2-1;           % {-8,...,7}
cvec = @(m) exp(1j*2*pi*n*(m/N));

gain_tx = arrayfun(@(m) abs(cvec(m)'*aULA(theta_t)), mset);
[~,idx_mt]=max(gain_tx); m_t=mset(idx_mt);
gain_rx = arrayfun(@(m) abs(cvec(m)'*aULA(theta_r)), mset);
[~,idx_mr]=max(gain_rx); m_r=mset(idx_mr);

m_t_hand = round((N/2)*sin(theta_t));
m_r_hand = round((N/2)*sin(theta_r));
fprintf('\n(b) DFT Codebook selection:\n');
fprintf('m_t = %d (hand ~ %d)\n', m_t, m_t_hand);
fprintf('m_r = %d (hand ~ %d)\n', m_r, m_r_hand);

%% ----- Q1(c):beampattern 輸出 -----
theta_grid = linspace(-pi/2, pi/2, 2001);
cmr = cvec(m_r);
cmt = cvec(m_t);

gr  = abs(arrayfun(@(th) cmr' * aULA(th), theta_grid)); % |c(m_r)^H a(theta)|
gt  = abs(arrayfun(@(th) cmt' * aULA(th), theta_grid)); % |c(m_t)^H a(theta)|

% Normalize each pattern
grn = gr/(max(gr)+eps);
gtn = gt/(max(gt)+eps);

% 預測
th_pred_r = asin(2*m_r/N); % rad
th_pred_t = asin(2*m_t/N); % rad

% (1) Rx polar
figure; polarplot(theta_grid, grn, 'LineWidth',1.2);
title(sprintf('Q1(c) Rx Beampattern (m_r=%d), normalized', m_r));
saveas(gcf, fullfile(outdir,'Q1c_rx_beam_polar_norm.png'));

% (2) Rx Cartesian（輔助）
figure; plot(rad2deg(theta_grid), grn, 'LineWidth',1.4); grid on;
xlabel('\theta (deg)'); ylabel('|c(m_r)^H a(\theta)| (normalized)');
title(sprintf('Q1(c) Rx Beampattern (m_r=%d)', m_r));
xline(rad2deg(th_pred_r),'--r','pred','LabelVerticalAlignment','bottom');
saveas(gcf, fullfile(outdir,'Q1c_rx_beam_cartesian_norm.png'));

% (3) Tx polar（對稱畫法，方便比較）
figure; polarplot(theta_grid, gtn, 'LineWidth',1.2);
title(sprintf('Q1(c) Tx Beampattern (m_t=%d), normalized', m_t));
saveas(gcf, fullfile(outdir,'Q1c_tx_beam_polar_norm.png'));

% (4) Tx Cartesian（輔助）
figure; plot(rad2deg(theta_grid), gtn, 'LineWidth',1.4); grid on;
xlabel('\theta (deg)'); ylabel('|c(m_t)^H a(\theta)| (normalized)');
title(sprintf('Q1(c) Tx Beampattern (m_t=%d)', m_t));
xline(rad2deg(th_pred_t),'--r','pred','LabelVerticalAlignment','bottom');
saveas(gcf, fullfile(outdir,'Q1c_tx_beam_cartesian_norm.png'));

% (d) L=2 @Rx with given thetas and alphas
theta1r = 0.40; theta2r = 0.16;
alpha1_L2 = 0.5 - 0.5j; alpha2_L2 = 0.27 + 0.73j;
fprintf('\nQ1(d) Filled values:\n'); 
fprintf('alpha1 = %.2f%+.2fj, alpha2 = %.2f%+.2fj\n', real(alpha1_L2), imag(alpha1_L2), real(alpha2_L2), imag(alpha2_L2));

h_eq = alpha1_L2 * aULA(theta1r) + alpha2_L2 * aULA(theta2r);  % N x 1
gain_rx_L2 = arrayfun(@(m) abs(cvec(m)'*h_eq), mset);
[~, idx_mr_L2] = max(gain_rx_L2); m_r_L2 = mset(idx_mr_L2);

fprintf('\n(d) L=2: choose one m_r to maximize |c^H h_eq|\n');
fprintf('Chosen m_r (L=2) = %d\n', m_r_L2);
fprintf('Reason: it maximizes |c(m)^H h_eq| among DFT beams. Peak value = %.4f\n', gain_rx_L2(idx_mr_L2));

figure; stem(mset, gain_rx_L2, 'filled'); grid on;
xlabel('m'); ylabel('|c(m)^H h_{eq}|');
title('Q1(d) |c(m)^H h_{eq}| over DFT beams (L=2)');
saveas(gcf, fullfile(outdir, 'Q1d_codebook_gain_L2.png'));

% (e) Beamforming gain
w = cvec(m_r_L2) / sqrt(N);
G_rx = (abs( w' * h_eq )^2) / ( (norm(h_eq)^2) / N );
G_rx_alt = (abs( (cvec(m_r_L2)' * h_eq) )^2) / (norm(h_eq)^2);
fprintf('\n(e) Beamforming gain (vs single-antenna average):\n');
fprintf('G_rx (ratio)     = %.4f (%.2f dB)\n', G_rx, 10*log10(G_rx));
fprintf('G_rx (alt, same) = %.4f (%.2f dB)\n', G_rx_alt, 10*log10(G_rx_alt));
fprintf('A = %.4f , B = %.4f\n',  (abs( (cvec(m_r_L2)' * h_eq) )^2), (norm(h_eq)^2));

%% ========================================================================
%% Q2. QPSK + CFO  (with oversampling: 4Ts = Tsym)
%% ========================================================================
bits = [0 1 1 0 1 0 1 1 0 0 1 1 0 1 0 0 1 0 0 1];   % b0..b19
assert(mod(numel(bits),2)==0, 'bits length must be even.'); bits = bits(:).';

% Mapping per PDF:
% (0,0)->( 1,+1)/√2, (1,0)->(-1,+1)/√2, (0,1)->( 1,-1)/√2, (1,1)->(-1,-1)/√2
map = containers.Map( ...
  {'00','10','01','11'}, ...
  {(1+1j)/sqrt(2), (-1+1j)/sqrt(2), (1-1j)/sqrt(2), (-1-1j)/sqrt(2)});

Nsym = numel(bits)/2;
s = arrayfun(@(k) map(sprintf('%d%d', bits(2*k-1), bits(2*k))), 1:Nsym);

% Oversampling: 4Ts = Tsym -> repeat each symbol 4 times
OS = 4;                 % oversampling factor
x_os = repelem(s, OS);  % each symbol repeated 4 times

% Plot first 40 samples as required
Nplot = 40;
x = x_os(1:Nplot);

% Discrete-time CFO: omega = 2*pi*Delta_f*Ts, with Ts = Tsym/OS
Tsym = 1;                    % normalized
Ts = Tsym/OS;
Delta_f_small = 0.01/Tsym;   % per PDF
Delta_f_large = 0.2 /Tsym;   % per PDF
omega_small = 2*pi*Delta_f_small*Ts;   % = 0.005*pi
omega_large = 2*pi*Delta_f_large*Ts;   % = 0.1*pi

y_small = x .* exp(1j * omega_small * (0:Nplot-1));
y_large = x .* exp(1j * omega_large * (0:Nplot-1));

figure; 
subplot(2,1,1); stem(0:Nplot-1, real(x), 'filled'); grid on; ylabel('Re\{x[n]\}');
subplot(2,1,2); stem(0:Nplot-1, imag(x), 'filled'); grid on; ylabel('Im\{x[n]\}'); xlabel('n');
sgtitle(sprintf('Q2(a) QPSK baseband x[n] (oversampling OS=%d, \\Delta f=0)', OS));
saveas(gcf, fullfile(outdir, 'Q2a_xn_stem_40.png'));

figure; 
subplot(2,1,1); stem(0:Nplot-1, real(y_small), 'filled'); grid on; ylabel('Re\{y[n]\}');
subplot(2,1,2); stem(0:Nplot-1, imag(y_small), 'filled'); grid on; ylabel('Im\{y[n]\}'); xlabel('n');
sgtitle(sprintf('Q2(b) y[n] with CFO (\\omega=%.4f\\pi rad/sample, OS=%d)', omega_small/pi, OS));
saveas(gcf, fullfile(outdir, 'Q2b_yn_stem_smallCFO.png'));

%% ========================================================================
%% Q3. Decision-Directed Costas Error (recomputed with corrected inputs)
%% ========================================================================
signnz = @(v) sign(v) + (sign(v)==0);

theta_e_small = real(y_small).*signnz(imag(y_small)) - imag(y_small).*signnz(real(y_small));
theta_e_large = real(y_large).*signnz(imag(y_large)) - imag(y_large).*signnz(real(y_large));

figure;
subplot(2,1,1); plot(0:Nplot-1, theta_e_small, '-o'); grid on; ylabel('\theta_e[n]');
title(sprintf('Q3(a) DD-Costas error (\\omega=%.4f\\pi)', omega_small/pi));
subplot(2,1,2); plot(0:Nplot-1, theta_e_large, '-o'); grid on; ylabel('\theta_e[n]'); xlabel('n');
title(sprintf('Q3(b) DD-Costas error (\\omega=%.4f\\pi)', omega_large/pi));
saveas(gcf, fullfile(outdir, 'Q3_theta_e_compare.png'));

fprintf('\nQ3(c) Observation:\n');
fprintf('- Larger CFO (omega=0.1*pi) produces stronger/faster oscillations in theta_e[n].\n');
fprintf('- This indicates more challenging phase tracking for a Costas loop with fixed loop bandwidth.\n');

%% ========================================================================
%% Q4. OFDM Preamble Delay-Correlation
%% ========================================================================
cand = {'HW4.mat','hw4.mat','/mnt/data/HW4.mat'};
loaded = false;
for kf = 1:numel(cand)
    p = cand{kf};
    if exist(p, 'file'), S = load(p); loaded = true; break; end
end
if ~loaded, error('Cannot find HW4.mat.'); end
if isfield(S, 'OFDMTx'), OFDMTx = S.OFDMTx; else, error('Variable OFDMTx not found in HW4.mat'); end

z = OFDMTx(:); zpad = [0; z];
Mmax = min(640, numel(z));
Ng = 32; Nfft = 128;

getz = @(idx) (idx>=1 & idx<=numel(zpad)) .* zpad( max(1, min(idx, numel(zpad))) );

% (a) R=64, L=32
R = 64; L = 32; PhiDC_a = zeros(1,Mmax);
for m = 1:Mmax
    acc = 0;
    for r = 0:R-1
        acc = acc + getz(m - r + 1) * conj(getz(m - r - L + 1));
    end
    PhiDC_a(m) = abs(acc);
end
[peakY_a, peakX_a] = max(PhiDC_a);

figure; plot(1:Mmax, PhiDC_a, 'LineWidth',1.2); hold on;
plot(peakX_a, peakY_a, 'ro', 'MarkerSize',7,'LineWidth',1.4);
grid on; xlabel('m'); ylabel('\Phi_{DC}(m)');
title(sprintf('Q4(a) R=%d, L=%d: Delay-Correlation (peak at m=%d)', R, L, peakX_a));
legend('\Phi_{DC}(m)','peak','Location','best');
saveas(gcf, fullfile(outdir, 'Q4a_PhiDC_R64_L32.png'));

fprintf('\nQ4(a)(b): R=64, L=32 → peak at m = %d, value = %.4f\n', peakX_a, peakY_a);
fprintf('Decision: m_hat_DC = %d\n', peakX_a);

% (c) R=32, L=128
R = 32; L = 128; PhiDC_c = zeros(1,Mmax); PhiND_c = zeros(1,Mmax);
for m = 1:Mmax
    acc = 0; en = 0;
    for r = 0:R-1
        x1 = getz(m - r + 1);
        x2 = getz(m - r - L + 1);
        acc = acc + x1 * conj(x2);
        en  = en  + abs(x1)^2;
    end
    PhiDC_c(m) = abs(acc);
    PhiND_c(m) = (abs(acc)^2) / max(en^2, eps);
end

figure; 
plot(1:Mmax, PhiDC_c, 'LineWidth',1.2); hold on;
plot(1:Mmax, PhiND_c, '--', 'LineWidth',1.2);
grid on; xlabel('m'); ylabel('Metric value');
title(sprintf('Q4(c) R=%d, L=%d: DC vs ND', R, L));
legend('\Phi_{DC}(m)','\Phi_{ND}(m)','Location','best');
symLen = Nfft + Ng; edges = [1, symLen+1, 2*symLen+1, 3*symLen+1, 4*symLen+1];
for e = edges, xline(e, ':'); end
saveas(gcf, fullfile(outdir, 'Q4c_PhiDC_vs_PhiND_R32_L128.png'));

% per-symbol decisions
mhat_DC = zeros(1,4);  mhat_ND = zeros(1,4);
for sidx = 1:4
    win = edges(sidx) : min(edges(sidx+1)-1, Mmax);
    [~, ix1] = max(PhiDC_c(win)); mhat_DC(sidx) = win(ix1);
    [~, ix2] = max(PhiND_c(win)); mhat_ND(sidx) = win(ix2);
end

fprintf('Q4(c): per-symbol decisions (R=32, L=128)\n');
for sidx = 1:4
    fprintf(' Symbol %d: m_hat_DC = %3d, m_hat_ND = %3d\n', sidx, mhat_DC(sidx), mhat_ND(sidx));
end

figure; 
plot(1:Mmax, PhiDC_c, 'LineWidth',1.2); hold on;
colors = lines(4);
for sidx = 1:4
    xdc = mhat_DC(sidx); ynd = PhiDC_c(xdc);
    plot(xdc, ynd, 'o', 'MarkerSize',7, 'Color', colors(sidx,:), 'LineWidth',1.4);
end
for e = edges, xline(e, ':'); end
grid on; xlabel('m'); ylabel('\Phi_{DC}(m)');
title('Q4(c) \Phi_{DC}(m) with per-symbol decisions');
legend({'\Phi_{DC}(m)','decisions','window edges'},'Location','best');
saveas(gcf, fullfile(outdir, 'Q4c_PhiDC_mark_per_symbol.png'));
