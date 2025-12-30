%% HW1 Q1
% ID: <M11307409>
% Seed: 9

clear; close all; clc;

%% ======================== Parameters ========================
SEED_ID = 9;               % 
rng(SEED_ID, 'twister');

T  = 50e-9;                % symbol/bit duration (50 ns)
fc = 60e6;                 % carrier frequency for passband plots (60 MHz)
df = 20e6;                 % FSK frequency deviation (±20 MHz)
phi0_fsk = -pi/4;          % initial carrier phase for FSK
phi_init_dqpsk = pi/4;     % initial phase for differential QPSK

% Sampling for continuous-time plots
% Ensure >=16 samples per highest-frequency period (max 80 MHz in FSK part).
Fs = 2.0e9;                % 2 GHz (>= 25 samples per 80 MHz cycle)
Ts = 1/Fs;

% Styles
lw = 1.4; fs = 12;

%% ============================= Q1 =============================
% Generate 20 random bits b0..b19 (Q2 will use b0..b11 )
bits20 = randi([0 1], [1 20]);
fprintf('Q1 bits (b0..b19): ');
disp(bits20);

% For Q2, per spec: use first 12 bits -> b0..b11 (6 dibits)
bits12 = bits20(1:12);
fprintf('Q2 will use bits (b0..b11): ');
disp(bits12);

%% ============================= Q2 ============================
% Per problem: (b2i, b2i+1) for i=0..5 => 6 symbols => 12 bits
Nbits_Q2 = numel(bits12);       % 12
tQ2 = 0:Ts:(Nbits_Q2*T - Ts);

%% -------- Q2(a) FSK passband waveform -----------------------
% bi=0 -> +df, bi=1 -> -df; passband cos with initial phase -pi/4.
s_fsk = zeros(size(tQ2));
for i = 1:Nbits_Q2
    ti0 = (i-1)*T; ti1 = i*T;
    idx = (tQ2 >= ti0) & (tQ2 < ti1);
    bi = bits12(i);
    dfi = (bi==0)*(+df) + (bi==1)*(-df);
    s_fsk(idx) = cos(2*pi*(fc + dfi).*tQ2(idx) + phi0_fsk);
end

figure('Name','Q2(a) FSK passband','Color','w');
plot(tQ2*1e9, s_fsk, 'LineWidth', lw);
grid on; xlabel('Time (ns)'); ylabel('Amplitude');
title('Q2(a) FSK Passband Waveform (fc ± 20 MHz, \phi_0 = -\pi/4)');
set(gca,'FontSize',fs);

%% -------- Mapping for QPSK (6 symbols from 12 bits) ----------
dibits = reshape(bits12, 2, []).';   % size = [6,2]

% Black constellation (Gray): {00,01,11,10} -> {(+1,+1),(+1,-1),(-1,-1),(-1,+1)}
map_black = containers.Map( ...
    {'00','01','11','10'}, ...
    {[+1,+1], [+1,-1], [-1,-1], [-1,+1]} );

% White constellation for pi/4-QPSK:
% Rotate black points by +pi/4 on the unit circle
rot = exp(1j*pi/4);
map_white = containers.Map;
keysBW = {'00','01','11','10'};
for k = 1:numel(keysBW)
    v = map_black(keysBW{k});
    c = (v(1) + 1j*v(2)) * rot;     % rotate by +pi/4
    % Quantize to axis-aligned signs (allowing zeros)
    xr = real(c); xi = imag(c);
    epsq = 1e-12;                   % avoid -0.0
    xr(abs(xr)<epsq) = 0; xi(abs(xi)<epsq) = 0;
    map_white(keysBW{k}) = [sign(xr), sign(xi)];
end

%% -------- Q2(b) O-QPSK baseband I/Q and phase ---------------
% Use black constellation; prepend a previous symbol (0,0) at i=-1; delay Q by T/2.
dibits_OQPSK = [[0 0]; dibits];      % i = -1..5 -> 7 symbols
[I_b, Q_b] = map_dibits(dibits_OQPSK, map_black);

Nsym_O = numel(I_b);
tO = 0:Ts:(Nsym_O*T + T/2 - Ts);     % extend +T/2 for delayed Q coverage

% Build rectangular pulse-shaped I and Q streams
I_oqpsk = zeros(size(tO));
Q_oqpsk = zeros(size(tO));
for n = 1:Nsym_O
    ti0 = (n-1)*T; ti1 = n*T;
    idxI = (tO >= ti0) & (tO < ti1);
    I_oqpsk(idxI) = I_b(n);
end
% Q delayed by T/2: symbol n contributes over [ (n-1)*T + T/2, n*T + T/2 )
for n = 1:Nsym_O
    tq0 = (n-1)*T + T/2; tq1 = n*T + T/2;
    idxQ = (tO >= tq0) & (tO < tq1);
    Q_oqpsk(idxQ) = Q_b(n);
end
phase_oqpsk = atan2(Q_oqpsk, I_oqpsk);

figure('Name','Q2(b) O-QPSK baseband','Color','w');
subplot(3,1,1);
plot(tO*1e9, I_oqpsk, 'LineWidth', lw); grid on;
ylabel('I'); title('Q2(b) O-QPSK: I/Q (Q delayed by T/2)'); set(gca,'FontSize',fs);
subplot(3,1,2);
plot(tO*1e9, Q_oqpsk, 'LineWidth', lw); grid on; ylabel('Q'); set(gca,'FontSize',fs);
subplot(3,1,3);
plot(tO*1e9, phase_oqpsk, 'LineWidth', lw); grid on;
xlabel('Time (ns)'); ylabel('Phase (rad)'); set(gca,'FontSize',fs);

%% -------- Q2(c) pi/4-QPSK baseband I/Q and phase -------------
% Rule: even-indexed symbols (0-based) use WHITE constellation,
%       odd-indexed symbols use BLACK constellation.
Nsym = size(dibits,1);   % 6
I_p = zeros(1,Nsym); Q_p = zeros(1,Nsym);
for n = 1:Nsym
    key = sprintf('%d%d', dibits(n,1), dibits(n,2));
    if mod(n-1,2)==0
        v = map_white(key);   % even -> white
    else
        v = map_black(key);   % odd  -> black
    end
    I_p(n) = v(1); Q_p(n) = v(2);
end

% Build rectangular pulse-shaped sequences over 6*T
tP = 0:Ts:(Nsym*T - Ts);
I_pi4 = zeros(size(tP)); Q_pi4 = zeros(size(tP));
for n = 1:Nsym
    ti0 = (n-1)*T; ti1 = n*T;
    idx = (tP >= ti0) & (tP < ti1);
    I_pi4(idx) = I_p(n);
    Q_pi4(idx) = Q_p(n);
end
phase_pi4 = atan2(Q_pi4, I_pi4);

figure('Name','Q2(c) pi/4-QPSK baseband','Color','w');
subplot(3,1,1);
plot(tP*1e9, I_pi4, 'LineWidth', lw); grid on;
ylabel('I'); title('Q2(c) \pi/4-QPSK: I/Q and Phase'); set(gca,'FontSize',fs);
subplot(3,1,2);
plot(tP*1e9, Q_pi4, 'LineWidth', lw); grid on; ylabel('Q'); set(gca,'FontSize',fs);
subplot(3,1,3);
plot(tP*1e9, phase_pi4, 'LineWidth', lw); grid on;
xlabel('Time (ns)'); ylabel('Phase (rad)'); set(gca,'FontSize',fs);

%% -------- Q2(d) Differential QPSK + passband ----------------
% Common Gray differential mapping:
%   00 -> 0,  01 -> +pi/2,  11 ->  pi,  10 -> -pi/2
% Initial absolute phase theta_-1 = phi_init_dqpsk.
dmap = containers.Map( ...
    {'00','01','11','10'}, [0, +pi/2, pi, -pi/2] );

theta = zeros(1, Nsym);
prev = phi_init_dqpsk;
for n = 1:Nsym
    key = sprintf('%d%d', dibits(n,1), dibits(n,2));
    dphi = dmap(key);
    theta(n) = angle(exp(1j*(prev + dphi)));  % wrap to [-pi,pi)
    prev = theta(n);
end

% Baseband phase as rectangular steps over 6*T
tD = 0:Ts:(Nsym*T - Ts);
theta_t = zeros(size(tD));
for n = 1:Nsym
    ti0 = (n-1)*T; ti1 = n*T;
    idx = (tD >= ti0) & (tD < ti1);
    theta_t(idx) = theta(n);
end

% Passband waveform: s(t) = cos(2π fc t + theta[n])
s_dqpsk = cos(2*pi*fc.*tD + theta_t);

figure('Name','Q2(d) DQPSK','Color','w');
subplot(2,1,1);
plot(tD*1e9, theta_t, 'LineWidth', lw); grid on;
ylabel('Phase (rad)'); title('Q2(d) Differential QPSK: Baseband Phase'); set(gca,'FontSize',fs);
subplot(2,1,2);
plot(tD*1e9, s_dqpsk, 'LineWidth', lw); grid on;
xlabel('Time (ns)'); ylabel('Amplitude');
title('Q2(d) DQPSK Passband Waveform (fc=60 MHz)'); set(gca,'FontSize',fs);

%% -------- Q2(e) Phase comparison summary ---------------------
% Align to same 6T window: take the LAST 6T of O-QPSK (to match pi/4 & DQPSK length)
idx_align = (tO >= (Nsym_O-6)*T);   % last 6T in O-QPSK trace
t_cmp = tO(idx_align);
pO_cmp = phase_oqpsk(idx_align);

% Downsample only for plotting clarity (~1 ns step)
step = max(1, round(1e-9 / Ts));
t_cmp_ds = t_cmp(1:step:end);  pO_ds = pO_cmp(1:step:end);
tP_ds    = tP(1:step:end);     pP_ds = phase_pi4(1:step:end);
tD_ds    = tD(1:step:end);     pD_ds = theta_t(1:step:end);

figure('Name','Q2(e) Phase comparison','Color','w');
plot(t_cmp_ds*1e9, pO_ds, '-',  'LineWidth', lw); hold on;
plot(tP_ds*1e9,    pP_ds, '--', 'LineWidth', lw);
plot(tD_ds*1e9,    pD_ds, ':',  'LineWidth', lw);
grid on; xlabel('Time (ns)'); ylabel('Phase (rad)'); set(gca,'FontSize',fs);
legend('O-QPSK (Q delayed T/2)','\pi/4-QPSK (alt constellations)','DQPSK (diff phase)');
title('Q2(e) Phase Trajectory Comparison (aligned to 6T)');

%% --------------------- Print settings ----------------------
fprintf('\nSettings:\n');
fprintf('  Seed ID: %d\n', SEED_ID);
fprintf('  T = %.3f ns, fc = %.1f MHz, Fs = %.1f MHz\n', T*1e9, fc/1e6, Fs/1e6);
fprintf('  FSK df = %.1f MHz, phi0_fsk = %.2f rad\n', df/1e6, phi0_fsk);
fprintf('  DQPSK initial phase = %.2f rad\n\n', phi_init_dqpsk);

%% ====== Local function(s) MUST be at the end of the script ======
function [I,Q] = map_dibits(dibits, map_tbl)
    N = size(dibits,1);
    I = zeros(1,N); Q = zeros(1,N);
    for n = 1:N
        key = sprintf('%d%d', dibits(n,1), dibits(n,2));
        v = map_tbl(key);
        I(n) = v(1); Q(n) = v(2);
    end
end
