%% HW1 Q3–Q4: OFDM 
% Author: M11307409
% Seed: 09

clear; close all; clc;
%% ======================== Parameters ========================
SEED_ID = 9;              
rng(SEED_ID, 'twister');

N  = 16;                   % number of subcarriers
T_ofdm = 50e-9;            % useful OFDM symbol duration (without GI)
f_sub = 1/T_ofdm;          % subcarrier spacing (20 MHz expected)
Ts = T_ofdm / N;           % baseband sampling period (IFFT domain)
Fs = 1/Ts;                 % baseband sampling rate
k_vec = 0:N-1;             % subcarrier indices

% For continuous-time visualization (parts b & c):
% choose a high Fs_cont so that the highest tone (k=15 -> 300 MHz) has >= 16 pts/period.
f_max = 15 * f_sub;                      % 300 MHz
Fs_cont = max(5e9, 32*f_max);           % >= 9.6 GHz; cap to 5 GHz minimum for speed
Ts_cont = 1/Fs_cont;

lw = 1.4; fs = 12;

%% ============================= Q3 =============================
% Generate 32 random bits b0..b31
bits32 = randi([0 1], [1 32]);
fprintf('Q3 bits (b0..b31): ');
disp(bits32);

%% ============================= Q4 ============================
% BPSK mapping: Xk = (-1)^{bk}
Xk1 = 1 - 2*bits32(1:16);          % symbol #1: b0..b15 -> +1/-1
Xk2 = 1 - 2*bits32(17:32);         % symbol #2: b16..b31

%% ---------- Q4(a) subcarrier spacing & Ts -------------------
fprintf('\nQ4(a) Results:\n');
fprintf('  Subcarrier spacing f_sub = %.2f MHz\n', f_sub/1e6);
fprintf('  Sampling interval Ts = %.3f ns (Fs = %.2f MHz)\n', Ts*1e9, Fs/1e6);

%% ---------- Q4(b) k=0 and k=3 single-subcarrier signals -----
% Continuous-time signals over one useful OFDM symbol
t1 = 0:Ts_cont:(T_ofdm - Ts_cont);

% k = 0 (DC)
xk0 = Xk1(1) * ones(size(t1));
% k = 3 -> 60 MHz
k3 = 3; f3 = k3 * f_sub;
xk3 = Xk1(k3+1) * exp(1j*2*pi*f3*t1);

figure('Name','Q4(b) Single subcarriers','Color','w');
subplot(2,1,1);
plot(t1*1e9, real(xk0), 'LineWidth', lw); hold on;
plot(t1*1e9, imag(xk0), '--', 'LineWidth', lw);
grid on; ylabel('Amplitude'); set(gca,'FontSize',fs);
title('k=0 (DC) subcarrier, Re/Im');
legend('Re','Im');

subplot(2,1,2);
plot(t1*1e9, real(xk3), 'LineWidth', lw); hold on;
plot(t1*1e9, imag(xk3), '--', 'LineWidth', lw);
grid on; xlabel('Time (ns)'); ylabel('Amplitude'); set(gca,'FontSize',fs);
title(sprintf('k=3 (f=%.0f MHz) subcarrier, Re/Im', f3/1e6));
legend('Re','Im');

%% ---------- Q4(c) Sum of all 16 subcarriers, continuous -----
% y(t) = sum_{k=0}^{15} Xk * exp(j 2π k f_sub t)
tC = 0:Ts_cont:(T_ofdm - Ts_cont);
y_cont = zeros(size(tC));
for kk = 0:N-1
    y_cont = y_cont + Xk1(kk+1) * exp(1j*2*pi*(kk*f_sub)*tC);
end

figure('Name','Q4(c) Sum of 16 subcarriers (continuous)','Color','w');
subplot(2,1,1);
plot(tC*1e9, real(y_cont), 'LineWidth', lw); grid on; ylabel('Re\{y(t)\}');
title('OFDM sum (symbol #1), continuous-time view'); set(gca,'FontSize',fs);
subplot(2,1,2);
plot(tC*1e9, imag(y_cont), 'LineWidth', lw); grid on; ylabel('Im\{y(t)\}'); xlabel('Time (ns)'); set(gca,'FontSize',fs);

%% ---------- Q4(d) Sample at nTs, stem -----------------------
n = 0:N-1;
t_samp = n * Ts;
y_samp = zeros(size(n));
for kk = 0:N-1
    y_samp = y_samp + Xk1(kk+1) * exp(1j*2*pi*kk.*n/N); % since f_sub=1/T, and t=nTs -> e^{j2π kn/N}
end

figure('Name','Q4(d) Sampled y[n]','Color','w');
subplot(2,1,1);
stem(n, real(y_samp), 'filled'); grid on; ylabel('Re\{y[n]\}'); set(gca,'FontSize',fs);
title('Sampled OFDM (y[n] = y(nT_s))');
subplot(2,1,2);
stem(n, imag(y_samp), 'filled'); grid on; ylabel('Im\{y[n]\}'); xlabel('n'); set(gca,'FontSize',fs);

%% ---------- Q4(e) 16-pt IFFT of Xk --------------------------
% MATLAB ifft: x = ifft(X) = (1/N) * sum_k Xk e^{j 2π kn/N}
x_ifft = ifft(Xk1, N);

figure('Name','Q4(e) IFFT x[n]','Color','w');
subplot(2,1,1);
stem(n, real(x_ifft), 'filled'); grid on; ylabel('Re\{x[n]\}'); set(gca,'FontSize',fs);
title('IFFT of X_k (symbol #1)');
subplot(2,1,2);
stem(n, imag(x_ifft), 'filled'); grid on; ylabel('Im\{x[n]\}'); xlabel('n'); set(gca,'FontSize',fs);

%% ---------- Q4(f) Compare (d) vs (e) -------------------------
diff_vec = y_samp - N * x_ifft;      
max_abs_err = max(abs(diff_vec));
fprintf('\nQ4(f) Max | y[n] - N*x_ifft[n] | = %.3e\n', max_abs_err);

figure('Name','Q4(f) Overlay y[n] vs N*x[n]','Color','w');
subplot(2,1,1);
stem(n, real(y_samp), 'filled'); hold on;
stem(n, real(N*x_ifft), 'o'); grid on; ylabel('Real'); set(gca,'FontSize',fs);
legend('y[n]','N*x[n]'); title('Compare y[n] and N*x[n] (Real)');
subplot(2,1,2);
stem(n, imag(y_samp), 'filled'); hold on;
stem(n, imag(N*x_ifft), 'o'); grid on; ylabel('Imag'); xlabel('n'); set(gca,'FontSize',fs);
legend('y[n]','N*x[n]'); title('Compare y[n] and N*x[n] (Imag)');

%% ---------- Q4(g) Two OFDM symbols + GI (no xlines + |x| compare) ----------
% 1) two OFDM symbols (complex baseband)
x1 = ifft(Xk1, N);    % Sym1
x2 = ifft(Xk2, N);    % Sym2

Ng = N/4;             % GI length
assert(mod(N,4)==0, 'N must be divisible by 4 for Ng=N/4.');

% 2) build CP / ZP sequences (by definition)
cp1 = [x1(end-Ng+1:end), x1];      % [CP1 | Sym1]
cp2 = [x2(end-Ng+1:end), x2];      % [CP2 | Sym2]
seq_cp = [cp1, cp2];               % [CP1|Sym1|CP2|Sym2]

zp1 = [x1, zeros(1,Ng)];           % [Sym1 | ZP1]
zp2 = [x2, zeros(1,Ng)];           % [Sym2 | ZP2]
seq_zp = [zp1, zp2];               % [Sym1|ZP1|Sym2|ZP2]

% 3) time axes
t_cp = (0:numel(seq_cp)-1) * Ts;   t_cp_ns = t_cp*1e9;
t_zp = (0:numel(seq_zp)-1) * Ts;   t_zp_ns = t_zp*1e9;

% 4) segment indices (1-based)
% CP: [1..Ng]=CP1, [Ng+1..Ng+N]=Sym1, [Ng+N+1..Ng+N+Ng]=CP2, [Ng+N+Ng+1..end]=Sym2
idx_CP1 = 1:Ng;  idx_S1 = (Ng+1):(Ng+N);
idx_CP2 = (Ng+N+1):(Ng+N+Ng);  idx_S2 = (Ng+N+Ng+1):(Ng+N+Ng+N);
% ZP: [1..N]=Sym1, [N+1..N+Ng]=ZP1, [N+Ng+1..N+Ng+N]=Sym2, [N+Ng+N+1..end]=ZP2
idx_ZP_S1 = 1:N;  idx_ZP1 = (N+1):(N+Ng);
idx_ZP_S2 = (N+Ng+1):(N+Ng+N);  idx_ZP2 = (N+Ng+N+1):(N+Ng+N+Ng);

% 5) numeric verification
tol = 1e-12;
err_cp1 = max(abs(seq_cp(idx_CP1) - x1(end-Ng+1:end)));
err_cp2 = max(abs(seq_cp(idx_CP2) - x2(end-Ng+1:end)));
err_zp1 = max(abs(seq_zp(idx_ZP1)));
err_zp2 = max(abs(seq_zp(idx_ZP2)));
fprintf('\n[Q4(g) numeric checks]\n');
fprintf('Sym1: max|CP1 - tail1| = %.3e\n', err_cp1);
fprintf('Sym2: max|CP2 - tail2| = %.3e\n', err_cp2);
fprintf('ZP1 guard max|sample|  = %.3e\n', err_zp1);
fprintf('ZP2 guard max|sample|  = %.3e\n\n', err_zp2);

% 6) CP figure (Re/Im) 
figure('Name','Q4(g) CP waveform (verified, no xlines)','Color','w');
subplot(2,1,1); hold on; grid on; set(gca,'FontSize',fs);
plot(t_cp_ns, real(seq_cp), 'LineWidth', lw, 'DisplayName','Re');
stem(t_cp_ns(idx_CP1), real(seq_cp(idx_CP1)), 'filled', 'DisplayName','Re CP1');
stem(t_cp_ns(idx_CP2), real(seq_cp(idx_CP2)), 'filled', 'DisplayName','Re CP2');
ylabel('Re'); title(sprintf('CP waveform (N=%d, Ng=%d)', N, Ng)); legend('show');

subplot(2,1,2); hold on; grid on; set(gca,'FontSize',fs);
plot(t_cp_ns, imag(seq_cp), 'LineWidth', lw, 'DisplayName','Im');
stem(t_cp_ns(idx_CP1), imag(seq_cp(idx_CP1)), 'filled', 'DisplayName','Im CP1');
stem(t_cp_ns(idx_CP2), imag(seq_cp(idx_CP2)), 'filled', 'DisplayName','Im CP2');
ylabel('Im'); xlabel('Time (ns)'); legend('show');

% 7) ZP figure (Re/Im) 
figure('Name','Q4(g) ZP waveform (verified, no xlines)','Color','w');
subplot(2,1,1); hold on; grid on; set(gca,'FontSize',fs);
plot(t_zp_ns, real(seq_zp), 'LineWidth', lw, 'DisplayName','Re');
stem(t_zp_ns(idx_ZP1), zeros(1,Ng), 'filled', 'DisplayName','Re ZP1 (=0)');
stem(t_zp_ns(idx_ZP2), zeros(1,Ng), 'filled', 'DisplayName','Re ZP2 (=0)');
ylabel('Re'); title(sprintf('ZP waveform (N=%d, Ng=%d)', N, Ng)); legend('show');

subplot(2,1,2); hold on; grid on; set(gca,'FontSize',fs);
plot(t_zp_ns, imag(seq_zp), 'LineWidth', lw, 'DisplayName','Im');
stem(t_zp_ns(idx_ZP1), zeros(1,Ng), 'filled', 'DisplayName','Im ZP1 (=0)');
stem(t_zp_ns(idx_ZP2), zeros(1,Ng), 'filled', 'DisplayName','Im ZP2 (=0)');
ylabel('Im'); xlabel('Time (ns)'); legend('show');

% 8a) |x| (CP only)
figure('Name','Q4(g) |x| (CP only)','Color','w'); hold on; grid on; set(gca,'FontSize',fs);
plot(t_cp_ns, abs(seq_cp), 'LineWidth', lw, 'DisplayName','|x_{CP}|');
% 在 CP1/CP2 區段用 stem 標示實際幅度
stem(t_cp_ns(idx_CP1), abs(seq_cp(idx_CP1)), 'filled', 'HandleVisibility','off');
stem(t_cp_ns(idx_CP2), abs(seq_cp(idx_CP2)), 'filled', 'HandleVisibility','off');
xlabel('Time (ns)'); ylabel('|x|'); legend('show','Location','best');
title('|x| of CP sequence: guard repeats tail (nonzero)');

% 8b)|x| (ZP only)
figure('Name','Q4(g) |x| (ZP only)','Color','w'); hold on; grid on; set(gca,'FontSize',fs);
plot(t_zp_ns, abs(seq_zp), 'LineWidth', lw, 'DisplayName','|x_{ZP}|');
% 在 ZP1/ZP2 區段用 stem 標示 0
stem(t_zp_ns(idx_ZP1), zeros(1,Ng), 'filled', 'HandleVisibility','off');
stem(t_zp_ns(idx_ZP2), zeros(1,Ng), 'filled', 'HandleVisibility','off');
xlabel('Time (ns)'); ylabel('|x|'); legend('show','Location','best');
title('|x| of ZP sequence: guard is zero');

% guard checks 
if err_cp1 > tol || err_cp2 > tol
    warning('CP != tail beyond tolerance (%.1e). Check upstream data.', tol);
end
if err_zp1 > tol || err_zp2 > tol
    warning('ZP guard not zero beyond tolerance (%.1e).', tol);
end

%% --------------------- print settings ----------------------
fprintf('\nSettings:\n');
fprintf('  Seed ID: %d\n', SEED_ID);
fprintf('  N = %d, T_ofdm = %.2f ns, f_sub = %.2f MHz\n', N, T_ofdm*1e9, f_sub/1e6);
fprintf('  Ts = %.3f ns (Fs = %.2f MHz)\n', Ts*1e9, Fs/1e6);
fprintf('  Fs_{cont} = %.2f MHz (for continuous-time plots)\n\n', Fs_cont/1e6);
