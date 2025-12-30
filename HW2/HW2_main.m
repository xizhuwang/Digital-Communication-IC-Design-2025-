%% Digital Communication IC Design - HW2
% Author: B11307409 王璽鑄

clear; close all; clc;

m = 9;  

%% ==== Q1. OTFS baseband signals =======================================
% Given: M=8 subcarriers, N=6 time slots, BPSK mapping for 48 bits
M = 8; N = 6;

bits48 = load_vector_from_mat('HW2-1.mat');            
bits48 = bits48(:).';                                  % make row
assert(numel(bits48) >= 48, 'HW2-1.mat must contain >=48 bits');
bits48 = bits48(1:48) > 0;                             % ensure logical (allow 0/1 or any numeric)
% BPSK: 0->+1, 1->-1
symBPSK = 1 - 2*bits48;                                % +1/-1

% Put in delay-Doppler domain x_DD(k,l): k (0..N-1) Doppler/time-slot, l (0..M-1) delay/subcarrier
x_DD = reshape(symBPSK, [M, N]).'; % (N x M) with first 8 to time-slot 1 (row1), subcarrier 0..7 (cols1..8)

% --- (a) ISFFT (k,l -> m,n), then IFFT over m to time-domain ---
% ISFFT per slide: X_TF(m,n) = (1/(NM)) sum_{k,l} x_DD(k,l) * exp{ j2π( n k / N - m l / M ) }
[kGrid, lGrid] = ndgrid(0:N-1, 0:M-1);
[mGrid, nGrid] = ndgrid(0:M-1, 0:N-1);

X_TF_a = zeros(M, N);
for n = 0:N-1
    for msc = 0:M-1
        ph = 2*pi*( (n.*kGrid)/N - (msc.*lGrid)/M );
        X_TF_a(msc+1,n+1) = (1/(N*M)) * sum( x_DD(:) .* exp(1j*ph(:)) );
    end
end

% OFDM modulation: per time slot n, IFFT across subcarriers m
x_time_a = [];
for n = 1:N
    x_ofdm = ifft(X_TF_a(:,n), M);   % length M samples per OFDM symbol (no CP)
    x_time_a = [x_time_a; x_ofdm];   %
end
x_time_a = x_time_a(:).';            % row vector (N*M samples)

% --- (b) IFFT only along Doppler (k -> n), then IFFT over m as OFDM ---
%1D IFFT along k dimension for each l (Doppler->time index n)
X_partial = zeros(N, M); % n x l
for l = 0:M-1
    % sequence over k at fixed l:
    xkl = x_DD(:, l+1);                          % length N (k=0..N-1)
    X_partial(:, l+1) = ifft(xkl, N);            % now index is n
end
% Now treat (m<->l) mapping: frequency index m corresponds to delay index l.
% Build X_TF_b(m,n) by applying phase term exp(-j*2π m l/M) implicit in SFFT/ISFFT pair:
X_TF_b = zeros(M,N);
for n = 0:N-1
    % Take across l -> across subcarriers m by IDFT relationship
    % X_TF_b(m,n) = (1/M) * sum_l X_partial(n,l) * exp(-j*2π m l / M)
    X_TF_b(:,n+1) = (1/M) * fft( X_partial(n+1,:).', M ); 
end

% OFDM modulation again (per time slot n)
x_time_b = [];
for n = 1:N
    x_ofdm = ifft(X_TF_b(:,n), M);
    x_time_b = [x_time_b; x_ofdm];  
end
x_time_b = x_time_b(:).';

% Compare
fprintf('[Q1] Time-domain waveforms (a) vs (b): max|diff| = %.3e\n', max(abs(x_time_a - x_time_b)));

% Plot
figure('Name','Q1 OTFS Baseband','Color','w'); 
t = 0:numel(x_time_a)-1;
subplot(2,1,1); plot(t, real(x_time_a)); grid on; title('Q1(a) Time-domain (real)'); xlabel('sample'); ylabel('amp');
subplot(2,1,2); plot(t, real(x_time_b)); grid on; title('Q1(b) Time-domain (real)'); xlabel('sample'); ylabel('amp');

%% ==== Q2. Zadoff-Chu (N=71, u=m+1) ===================================
Nzc = 71; u = m + 1;  % u must be coprime to N (true for N prime unless u=0 or multiple of N)
n = (0:Nzc-1).';
S_u  = exp(-1j*pi*u.*(n.*(n+1))/Nzc);

% (a) Autocorrelation (periodic/circular)
lvec = -Nzc:Nzc;
phi = zeros(size(lvec));
for idx = 1:numel(lvec)
    l = lvec(idx);
    S_shift = circshift(S_u, -l); % S(n-l)
    phi(idx) = (1/Nzc) * sum( S_u .* conj(S_shift) );
end
figure('Name','Q2(a) ZC Autocorr','Color','w'); stem(lvec, abs(phi), 'filled'); grid on;
xlabel('l'); ylabel('| \Phi_s(l) |'); title(sprintf('ZC Autocorrelation |u=%d, N=%d|', u, Nzc));

% (b) Cross-correlation vs u1
u1_all = 0:Nzc;                                   % as required
Omega = zeros(size(u1_all));
for ii = 1:numel(u1_all)
    u1i = u1_all(ii);
    S_u1 = exp(-1j*pi*u1i.*(n.*(n+1))/Nzc);
    Omega(ii) = (1/Nzc) * sum( S_u1 .* conj(S_u) );
end
figure('Name','Q2(b) ZC Crosscorr','Color','w'); stem(u1_all, abs(Omega), 'filled'); grid on;
xlabel('u_1'); ylabel('| \Omega_s(u_1) |'); title(sprintf('ZC Cross-correlation vs u_1 (ref u=%d)', u));

% (c) ID detection from received p(n) (SNR=-6dB) in HW2-2.mat
p = load_vector_from_mat('HW2-2.mat');
p = p(:);
% Search over all valid roots (1..N-1 with gcd(u1,N)=1). For N prime, it's 1..N-1.
candidates = 1:(Nzc-1);
metric = zeros(size(candidates));
for ii = 1:numel(candidates)
    uu = candidates(ii);
    Suu = exp(-1j*pi*uu.*(n.*(n+1))/Nzc);
    metric(ii) = abs( (1/Nzc) * sum( Suu .* conj(p(1:Nzc)) ) );
end
[pk,idxMax] = max(metric);
u_hat = candidates(idxMax);
fprintf('[Q2] Detected ZC root u'' = %d (peak metric = %.3f)\n', u_hat, pk);

figure('Name','Q2(c) Root Detection','Color','w');
stem(candidates, metric, 'filled'); grid on; xlabel('u'' candidate'); ylabel('corr magnitude');
title(sprintf('Detected u'' = %d', u_hat));

%% ==== Q3. PN (m-seq) & Gold code (degree-5, 45_8 & 75_8) ==============
Npn = 31;                             % 2^5 - 1
poly_45 = [1 0 0 1 0 1];              % 100101 (a5..a0) => 1 + D^2 + D^5
poly_75 = [1 1 1 1 0 1];              % 111101 (a5..a0) => 1 + D^2 + D^3 + D^4 + D^5

% Initial states (5-bit) from (m+1) and (m+11), MSB..LSB, avoid all-zero
s_init  = dec2bin_nonzero(m+1, 5);    % [s4 s3 s2 s1 s0]
s2_init = dec2bin_nonzero(m+11,5);

% (a) m-sequence from 45_8
d = lfsr_galois_generate(poly_45, s_init, Npn); % output bits d0..d30 from s0 (rightmost) each tick
fprintf('[Q3(a)] m-sequence (45_8), init=%s:\n', num2str(s_init));
disp(d);

% (b) periodic autocorrelation (map to +/-1)
b  = (-1).^double(d);
lvec = -Npn:Npn;
Phi = zeros(size(lvec));
for ii = 1:numel(lvec)
    l = lvec(ii);
    Phi(ii) = (1/Npn) * sum( b .* b( 1+mod((0:Npn-1)+l, Npn) ) );
end
figure('Name','Q3(b) m-seq Autocorr','Color','w');
stem(lvec, Phi, 'filled'); grid on; xlabel('l'); ylabel('\Phi_s(l)');
title('m-sequence periodic autocorrelation');

% (c) Gold code = XOR of 45_8 and 75_8 sequencesS
d2 = lfsr_galois_generate(poly_75, s2_init, Npn);
qprime = xor(d, d2);          % 31 bits
fprintf('[Q3(c)] Gold code bits q''_0..q''_30:\n');
disp(qprime);

% (d) Cross-correlation between b and b' where b' = (-1)^{q'}
bp = (-1).^double(qprime);
lvec2 = 0:Npn;
Omega_bb = zeros(size(lvec2));
for ii = 1:numel(lvec2)
    l = lvec2(ii);
    Omega_bb(ii) = (1/Npn) * sum( b .* bp( 1+mod((0:Npn-1)+l,Npn) ) );
end
figure('Name','Q3(d) Crosscorr Gold vs m-seq','Color','w');
stem(lvec2, Omega_bb, 'filled'); grid on; xlabel('l'); ylabel('\Omega_{bb''}(l)');
title('Cross-correlation between m-seq and Gold code');

disp('=== ALL DONE ===');

%% ===================== Local functions =================================
function v = load_vector_from_mat(fname)
    S = load(fname);
    names = fieldnames(S);
    assert(~isempty(names), 'MAT file seems empty: %s', fname);
    % pick the first vector-like numeric variable
    for k = 1:numel(names)
        x = S.(names{k});
        if isnumeric(x) && isvector(x)
            v = x;
            return;
        end
    end
    % else, try to linearize first numeric
    for k = 1:numel(names)
        x = S.(names{k});
        if isnumeric(x)
            v = x(:);
            return;
        end
    end
    error('No numeric vector found in %s', fname);
end

function s = dec2bin_nonzero(val, width)
    s = de2bi(mod(val, 2^width), width, 'left-msb'); % row vector [MSB..LSB]
    if ~any(s), s(end) = 1; end % avoid all-zero
end

function bits = lfsr_galois_generate(poly_a5_to_a0, stateMSB2LSB, L)
% Galois-form degree-5 LFSR (right shift, output = s0 each tick)
% poly_a5_to_a0: [a5 a4 a3 a2 a1 a0], with a5=1 and a0=1
% stateMSB2LSB: [s4 s3 s2 s1 s0] initial state
    assert(numel(poly_a5_to_a0)==6 && poly_a5_to_a0(1)==1 && poly_a5_to_a0(end)==1, 'Bad polynomial');
    assert(numel(stateMSB2LSB)==5, 'State must be 5 bits');
    s = logical(stateMSB2LSB(:).'); % [s4 s3 s2 s1 s0]
    bits = false(1,L);
    taps = logical(poly_a5_to_a0(2:5)); % a4..a1 -> inject at stages s3,s2,s1,s0 predecessors
    for n = 1:L
        out = s(5);          % s0 (rightmost) as output
        f   = out;           % feedback bit
        % right shift with Galois injections
        % positions: [s4 s3 s2 s1 s0]
        s4n = f;
        s3n = xor(s(1), f & taps(1));  % inject at D^4
        s2n = xor(s(2), f & taps(2));  % inject at D^3
        s1n = xor(s(3), f & taps(3));  % inject at D^2
        s0n = xor(s(4), f & taps(4));  % inject at D^1
        s = [s4n s3n s2n s1n s0n];
        bits(n) = out;
    end
    bits = double(bits); % 0/1
end
