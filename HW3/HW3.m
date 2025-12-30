%% ================================================================
%  Digital Communication IC Design - HW3 
%  Author: M11307409 王璽鑄
% ================================================================
clear; close all; clc;
rng(9,'twister');     % 亂數種子

%% ------------------ 共用參數 -------------------------
% Scenario 1: PDP（延遲與功率）
tau_ns = [0, 5, 25, 65];           % ns
P_dB   = [0, -3, -5, -10];         % dB
P_lin  = 10.^(P_dB/10);            % 轉線性增益
tau_s  = tau_ns * 1e-9;            % sec

% For OFDM (Q4 / Q5)
fs     = 200e6;                    % Hz, sampling rate
Ts     = 1/fs;                     % 5 ns
N      = 128;                      % IFFT size
CP     = 32;                       % samples
df     = fs/N;                     % 1.5625 MHz

c0     = 3e8;                      % 光速

%% ============================== Q1 ===============================
% (a) tau_max
tau_max = max(tau_s) - min(tau_s);

% (b) 平均延遲與RMS延遲
tau_bar = sum(P_lin .* tau_s) / sum(P_lin);
tau_rms = sqrt( sum(P_lin .* (tau_s - tau_bar).^2) / sum(P_lin) );

fprintf('\n==== Q1: PDP 統計 ====\n');
fprintf('最大超額延遲 tau_max = %.2f ns\n', tau_max*1e9);
fprintf('平均延遲 tau_bar      = %.4f ns\n', tau_bar*1e9);
fprintf('RMS 延遲 tau_rms      = %.4f ns\n', tau_rms*1e9);

%% ============================== Q2 ===============================
% 依 PDP 產生瑞利衰落通道 tap（複高斯 CN(0,1) 乘上 sqrt(P) 再正規化）
Ltap = numel(tau_s);
gamma = (randn(1,Ltap)+1j*randn(1,Ltap))/sqrt(2); % ~CN(0,1)
g     = sqrt(P_lin) .* gamma;
Knorm = 1/sqrt(sum(abs(g).^2));
h_c   = Knorm * g;   % 連續時間tap複係數

% 顯示四個 tap 的數值
fprintf('\n==== Q2: Rayleigh 通道 Tap（已正規化，Σ|h|^2=1）====\n');
for i = 1:Ltap
    fprintf('h(%2dns) = % .5f %+.5fj  |h|=%.5f\n', tau_ns(i), real(h_c(i)), imag(h_c(i)), abs(h_c(i)));
end
% 
alpha_i = sqrt(P_lin);            % 由 PDP 直接開根號
K = Knorm;                        % 正規化係數
fprintf('\nQ2(a) 需提供的參數：\n');
fprintf('alpha_i = [%.6f  %.6f  %.6f  %.6f]\n', alpha_i);
fprintf('K (normalization) = %.6f\n', K);
fprintf('sum |h_i|^2 = %.6f (應≈1)\n', sum(abs(h_c).^2));


% 頻域響應 H(f) = Σ h_i * exp(-j 2π f τ_i)
fspan = linspace(-150e6, 150e6, 4096);   % Hz
% 利用隱式展開計算 (4096 x Ltap) 指數矩陣再與 h_c 相乘
E = exp(-1j*2*pi*(fspan.').*tau_s);      % size: [4096, Ltap]
Hf = E * h_c.';                          % size: [4096, 1]

% 繪 |H(f)| 與 ∠H(f)
figure('Name','Q2 |H(f)|','Color','w'); 
plot(fspan/1e6, abs(Hf), 'LineWidth',1.3); grid on;
xlabel('Frequency (MHz)'); ylabel('|H(f)|'); title('Q2: |H(f)| over [-150,150] MHz');

figure('Name','Q2 ∠H(f)','Color','w'); 
plot(fspan/1e6, angle(Hf), 'LineWidth',1.3); grid on;
xlabel('Frequency (MHz)'); ylabel('∠H(f) (rad)'); title('Q2: ∠H(f) over [-150,150] MHz');

% 相干頻寬（粗略定義）：Bc = 1/(5 * tau_rms)
Bc = 1/(5 * tau_rms);       % Hz
Nmin = ceil(200e6 / Bc);    % 200 MHz 頻寬要讓 Δf <= Bc

fprintf('\n==== Q2: 相干頻寬與子載波數 ====\n');
fprintf('RMS 延遲 tau_rms = %.4f ns → Bc ≈ %.3f MHz\n', tau_rms*1e9, Bc/1e6);
fprintf('為使 Δf <= Bc（200 MHz 頻寬），N >= %.0f（建議用 16 或 32 的 2 次冪）\n', Nmin);

%% ============================== Q3 ===============================
% 5 GHz、v = 120 km/h，Scenario 2 的都卜勒為 0.7fm 與 0.3fm
fc = 5e9;                  % Hz
v  = 120/3.6;              % m/s
fm = (v/c0) * fc;          % 最大都卜勒

fd = [0.7, 0.3] * fm;      % 兩徑的都卜勒
Tc = 0.2 / fm;             % 相干時間
fs_q3 = 20e6;                          % 題目指定的取樣率
Nmax  = floor(Tc * fs_q3);             % 使 1 OFDM 符號 < Tc 的最大 DFT 點數

fprintf('\n==== Q3: 都卜勒與相干時間 ====\n');
fprintf('fm = v*fc/c = %.2f Hz\n', fm);
fprintf('兩徑都卜勒: [0.7fm, 0.3fm] = [%.2f, %.2f] Hz\n', fd(1), fd(2));
fprintf('相干時間 Tc ≈ %.2f ms\n', Tc*1e3);
fprintf('若 fs = 20 MHz，N_max ≈ Tc*fs = %.0f\n', Nmax);

%% ============================== Q4 ===============================
% 參數：fs=200 MHz, N=128, CP=32, QPSK
M = 4;   % QPSK
bits = randi([0 1], 1, 2*N);                     % 2 bits per symbol
sym  = (2*bits(1:2:end)-1) + 1j*(2*bits(2:2:end)-1);  % {±1 ± j}
Xk   = sym / sqrt(2);                            % 單位能量 QPSK

% IFFT → 時域符號（改為直欄）
x  = ifft(Xk, N).';             % 128x1 column
cp = x(end-CP+1:end);           % 32x1 column
x_cp = [cp; x];                 % 160x1 column, n = -CP .. N-1

% 把連續時間 tap 映射到離散（Scenario1: 0/5/25/65 ns）
n_delays = round(tau_s / Ts);   % [0,1,5,13]
Lh_disc  = max(n_delays)+1;
h_disc   = zeros(Lh_disc,1);    % column
h_disc(n_delays+1) = h_c.';     % 對齊連續 tap

% 線性卷積
y = conv(h_disc, x_cp);         % column

% 建立時間索引（改成 column，長度要對齊資料）
n_xcp = (-CP:(N-1)).';                         % 160x1
n_y   = (-CP:(N-1 + Lh_disc - 1)).';           % 173x1，約 -32..140
% ====== Q4(a) — 列印 Xk 與位元映射 ======
fprintf('\n==== Q4(a): Xk (QPSK, N=%d) ====\n', N);
fprintf('Mapping: bits (b_I, b_Q) -> Xk = ((2*b_I-1) + j*(2*b_Q-1)) / sqrt(2)\n');

% 顯示列印全部 Xk
pairs = [bits(1:2:end); bits(2:2:end)].';
fprintf(' pairs [b_I b_Q]:\n');
for t = 1:min(128, N)
    fprintf('k=%3d: [%d %d]\n', t-1, pairs(t,1), pairs(t,2));
end

% (b) 畫 Re/Im(x_cp[n])
figure('Name','Q4(b) 時域 OFDM Symbol（含CP）','Color','w');
subplot(2,1,1);
plot(n_xcp, real(x_cp), 'LineWidth',1.2); grid on;
xlabel('n (sample)'); ylabel('Re\{x_{CP}[n]\}');
title('Q4(b): 時域 OFDM Symbol（含 CP）- 實部');
xline(-CP,'--','n=-32'); 
xline(-1,'--','n=-1');
xticks([-CP:8:0 N/2 N-1]); 
xlim([-CP, N-1]);

xticks([-CP:8:0 N/2 N-1]);    % 讓 -32..-1 有 tick；也標出中間與尾端
xlim([-CP, N-1]);

subplot(2,1,2);
plot(n_xcp, imag(x_cp), 'LineWidth',1.2); grid on;
xlabel('n (sample)'); ylabel('Im\{x_{CP}[n]\}');
title('Q4(b): 時域 OFDM Symbol（含 CP）- 虛部');
xline(-CP,'--','n=-32'); 
xline(-1,'--','n=-1');
xticks([-CP:8:0 N/2 N-1]); 
xlim([-CP, N-1]);

% (c) 接收 y[n]（線性卷積）
figure('Name','Q4(c) 接收波形 y[n]（線性卷積）','Color','w');
subplot(2,1,1);
plot(n_y, real(y), 'LineWidth',1.1); grid on;
xlabel('n (sample)'); ylabel('Re\{y[n]\}'); title('Q4(c): 接收 y[n]（實部）');
subplot(2,1,2);
plot(n_y, imag(y), 'LineWidth',1.1); grid on;
xlabel('n (sample)'); ylabel('Im\{y[n]\}'); title('Q4(c): 接收 y[n]（虛部）');

% (d) 去 CP，取 n=0..N-1 的一段做 FFT → Yk，並估 Hk = Yk./Xk
y_n0N_1 = y(CP+1 : CP+N);         % 這段對應「有用符號」位置（column, 128x1）
Yk = fft(y_n0N_1, N);             % 128x1
Hk = Yk ./ Xk(:);                 % 保證除以 128x1 column

% 畫 |Hk| 與 ∠Hk（fftshift 排成 -N/2..N/2-1）
k  = (0:N-1).';                   % column
fk = ((k - N/2) * df);            % Hz, column
Hk_shift = fftshift(Hk);

figure('Name','Q4(d) |H_k|','Color','w');
plot(fk/1e6, abs(Hk_shift), 'LineWidth',1.3); grid on;
xlabel('Frequency (MHz)'); ylabel('|H_k|');
title('Q4(d): |H_k| 對應頻率座標（已 fftshift）');

figure('Name','Q4(d) ∠H_k','Color','w');
plot(fk/1e6, angle(Hk_shift), 'LineWidth',1.3); grid on;
xlabel('Frequency (MHz)'); ylabel('∠H_k (rad)');
title('Q4(d): ∠H_k 對應頻率座標（已 fftshift）');

% (e) 用 fk 重建連續 H(f) 對照
Efk = exp(-1j*2*pi*(fk).*tau_s);   % [N x Ltap] 隱式展開
Hf_on_fk = Efk * h_c.';            % [N x 1]
Hf_on_fk_shift = fftshift(Hf_on_fk);

amp_err = mean(abs(abs(Hk_shift)-abs(Hf_on_fk_shift)));
phs_err = mean(abs( angle(Hk_shift) - angle(Hf_on_fk_shift) ));
fprintf('\n==== Q4(e): H_k 與 連續 H(f) 在 fk 之對照 ====\n');
fprintf('平均幅度差 ≈ %.3e，平均相位差 ≈ %.3e (rad)\n', amp_err, phs_err);

%% ============================== Q5 ===============================
% Zero-Padded OFDM：ZP = 32，連續送兩個符號 → 總長 (128+32)*2 = 320
bits1 = randi([0 1], 1, 2*N);
bits2 = randi([0 1], 1, 2*N);
X1 = ((2*bits1(1:2:end)-1) + 1j*(2*bits1(2:2:end)-1)) / sqrt(2);
X2 = ((2*bits2(1:2:end)-1) + 1j*(2*bits2(2:2:end)-1)) / sqrt(2);

% IFFT → 直欄
x1 = ifft(X1,N).';  x2 = ifft(X2,N).';

ZP = 32;
x_zp_two = [x1; zeros(ZP,1); x2; zeros(ZP,1)];   % 320x1 column

yz = conv(h_disc, x_zp_two);        % column
nz = (0:(numel(yz)-1)).';           % column

figure('Name','Q5: ZP-OFDM 兩Symbol接收波形 (stem)','Color','w');
subplot(2,1,1);
stem(nz, real(yz), 'filled'); grid on;
xlabel('n (sample)'); ylabel('Re\{y_ZP[n]\}');
title('Q5: ZP-OFDM 兩Symbol接收（實部）');
subplot(2,1,2);
stem(nz, imag(yz), 'filled'); grid on;
xlabel('n (sample)'); ylabel('Im\{y_ZP[n]\}');
title('Q5: ZP-OFDM 兩Symbol接收（虛部）');

%% ============ print ===========
fprintf('\n=========================================================\n');
fprintf('[Q1] tau_max = %.2f ns, tau_bar = %.4f ns, tau_rms = %.4f ns\n', ...
    tau_max*1e9, tau_bar*1e9, tau_rms*1e9);
fprintf('[Q2] Bc ≈ %.3f MHz, 200MHz 頻寬至少需 N >= %.0f (建議 16/32)\n', Bc/1e6, Nmin);
fprintf('[Q3] fm = %.2f Hz, 兩徑 = [%.2f, %.2f] Hz, Tc ≈ %.2f ms, N_max ≈ %.0f\n', ...
    fm, fd(1), fd(2), Tc*1e3, Nmax);
fprintf('[Q4] fs=200MHz, N=%d, CP=%d, Δf=%.4f MHz, 線性卷積 y 長度 = %d\n', ...
    N, CP, df/1e6, numel(y));
fprintf('[Q4] H_k 與 H(f) 在 fk 的平均幅度差 ≈ %.2e, 相位差 ≈ %.2e rad\n', ...
    amp_err, phs_err);
fprintf('[Q5] ZP-OFDM 兩符號總傳送長度 = %d（samples）\n', numel(x_zp_two));
fprintf('=========================================================\n');
