%% Final_main.m 3x3 MIMO, 16-QAM  M11307409
% Q1: ML exhaustive search baseline
% Q2: RVD + K-best (floating-point)
% Q3: fixed-point K-best
clear; clc; close all;
rng(9,'twister');   % 亂數種子

%% ===================== TA Pattern 檔案設定 =====================
% 助教提供的 R~ 與 processed signal (z) 檔案
TA_R_file = 'TriangularizedChannelMatrix-2.mat';
TA_z_file = 'ProcessedSignal-2.mat';

% 輸出檔名後綴
TA_suffix = '_TA';


%% 參數設定
SNR_dB_list = 5:0.1:40;    % SNR 範圍
K           = 4;           % K-best 的 K 值
targetBER   = 1e-4;        % 要量 SNR degradation 的 BER 目標

% Channel 數量與每個 channel 的 symbol 數
Nch     = 1000;            % 不同的 channel matrix 個數 
NsPerCh = 50;              % 每個 channel 在每個 SNR 下傳幾個 MIMO symbol
Ntrials = Nch * NsPerCh;   % 每個 SNR 總共的 MIMO symbol 數 

% Fixed-point wordlength 設定 (Q3)
fix_cfg.WL_R   = 8;  fix_cfg.FL_R   = 4;   % R matrix  
fix_cfg.WL_z   = 10; fix_cfg.FL_z   = 4;   % z 向量    
fix_cfg.WL_T   = 12; fix_cfg.FL_T   = 6;   % 單層 T(i) 
fix_cfg.WL_PED = 16; fix_cfg.FL_PED = 9;   % PED/ED    

%% 產生 16-QAM，和所有 3x3 candidate 向量 (for ML)
[S_const, Es] = qam16_constellation();      % S_const: 16x1, Es: 平均功率
Xcand         = generate_all_candidates(S_const);  % 3x4096

%% 預先產生一批 channel matrix H_all，所有 SNR 共用
H_all = (randn(3,3,Nch) + 1j*randn(3,3,Nch)) / sqrt(2);  % CN(0,1)

%% 宣告 BER 陣列
ber_ml        = zeros(size(SNR_dB_list));
ber_kbest     = zeros(size(SNR_dB_list));
ber_kbest_fix = zeros(size(SNR_dB_list));

% Q2 debug：第一個 (SNR, channel, symbol) 的 K-best leaf PED
debug_kb_leaf_PED = [];

%% 
for iSNR = 1:numel(SNR_dB_list)
    snr_db = SNR_dB_list(iSNR);   % 單一 SNR

    err_ml        = 0;
    err_kb        = 0;
    err_kb_fix    = 0;
    nBits_total   = 0;
    
    % 對每一個 channel matrix
    for ich = 1:Nch
        H = H_all(:,:,ich);       % 固定 H
        
        % 根據題目定義 SNR 計算雜訊變異數 sigma^2
        % SNR = E{ || Hx ||^2 } / sigma^2
        traceHH    = trace(H*H');    % real scalar, tr(H H^H)
        sigma2     = (Es * traceHH) / (10^(snr_db/10));
        noise_sigma = sqrt(sigma2/2);   % 每個 complex dimension 的 std
        
        % 在這個 H 底下傳 NsPerCh 個 symbol
        for it = 1:NsPerCh
            % === 1. 產生隨機 bits & 對應的 3x1 symbol 向量 x ===
            [bits_tx, x_tx] = tx_bits_and_symbols(S_const);
            % bits_tx: 12x1, x_tx: 3x1 complex
            
            % === 2. 加雜訊 v 產生 y ===
            noise = noise_sigma * (randn(3,1) + 1j*randn(3,1));
            y_rx  = H * x_tx + noise;
            
            % === Q1: ML full-search 偵測 ===
            if (iSNR == 1 && ich == 1 && it == 1)
                % 第一次順便把所有候選的 cost 取出來畫圖
                [xhat_ml, metric_all] = ml_detector(H, y_rx, Xcand);
                figure;
                stem(0:numel(metric_all)-1, metric_all, '.');
                xlabel('候選向量 index');
                ylabel('ML metric = ||y - H x_hat||^2');
                title('Q1: ML cost vs candidate index');
                grid on;
            else
                xhat_ml = ml_detector(H, y_rx, Xcand);
            end
            
            bits_hat_ml = qam_vec2bits(xhat_ml, S_const);
            err_ml      = err_ml + sum(bits_hat_ml ~= bits_tx);
            
            % === Q2: RVD + K-best (浮點版) ===
            if (iSNR == 1 && ich == 1 && it == 1)
                [xhat_kb, dbg_kb] = kbest_detector_complex(H, y_rx, K, true);
                debug_kb_leaf_PED = dbg_kb.leaf_PED;
            else
                xhat_kb = kbest_detector_complex(H, y_rx, K, false);
            end
            
            bits_hat_kb = qam_vec2bits(xhat_kb, S_const);
            err_kb      = err_kb + sum(bits_hat_kb ~= bits_tx);
            
            % === Q3: Fixed-point K-best ===
            xhat_kb_fix     = kbest_detector_complex_fixed(H, y_rx, K, fix_cfg);
            bits_hat_kb_fix = qam_vec2bits(xhat_kb_fix, S_const);
            err_kb_fix      = err_kb_fix + sum(bits_hat_kb_fix ~= bits_tx);
            
            nBits_total = nBits_total + numel(bits_tx);  % 每次 12 bits
        end
    end
    
    ber_ml(iSNR)        = err_ml        / nBits_total;
    ber_kbest(iSNR)     = err_kb        / nBits_total;
    ber_kbest_fix(iSNR) = err_kb_fix    / nBits_total;
    
    fprintf('SNR = %6.2f dB: BER_ML = %.3e, BER_K = %.3e, BER_K_fix = %.3e\n', ...
        snr_db, ber_ml(iSNR), ber_kbest(iSNR), ber_kbest_fix(iSNR));
end

%% 先算在 BER = 1e-4 的 SNR，等等畫圖要用
fprintf('\n===== SNR points at BER = %.1e =====\n', targetBER);

SNR_ML      = snr_at_targetBER(SNR_dB_list, ber_ml,        targetBER, 'ML');
SNR_Kbest   = snr_at_targetBER(SNR_dB_list, ber_kbest,     targetBER, 'K-best(float)');
SNR_KbestFx = snr_at_targetBER(SNR_dB_list, ber_kbest_fix, targetBER, 'K-best(fixed)');

% (1) 演算法損失：K-best (float) vs ML
if ~isnan(SNR_ML) && ~isnan(SNR_Kbest)
    d_alg = SNR_Kbest - SNR_ML;
    fprintf('Algorithmic loss (K-best float vs ML) = %.3f dB\n', d_alg);
else
    fprintf('Algorithmic loss: 無法估 (ML 或 K-best 沒有降到目標 BER)。\n');
end

% (2) 量化損失：K-best (fixed) vs K-best (float)
if ~isnan(SNR_Kbest) && ~isnan(SNR_KbestFx)
    d_fix = SNR_KbestFx - SNR_Kbest;
    fprintf('Quantization loss (K-best fixed vs float) = %.3f dB\n', d_fix);
    
    if d_fix < 0.5
        D = 0;
    elseif d_fix < 1.0
        D = -1;
    elseif d_fix < 1.5
        D = -2;
    else
        D = -3;
    end
    fprintf('According to grading rule, D (for fixed-point) = %d\n', D);
else
    fprintf('Warning: K-best(float) 或 K-best(fixed) 沒有降到 %.1e，無法估 quantization loss。\n', targetBER);
end

%% Q2: 畫 K-best 在底層的 leaf PED
if ~isempty(debug_kb_leaf_PED)
    figure;
    stem(0:numel(debug_kb_leaf_PED)-1, debug_kb_leaf_PED, 'filled');
    xlabel('Leaf index (K-best survivors)');
    ylabel('PED = metric(xtilde)');
    title(sprintf('Q2: K-best bottom-layer leaf PED (K = %d)', K));
    grid on;
end

%% === 分開畫 Q1 / Q2 / Q3 的 BER 圖 ===
eps_ber = 1e-6;
ber_ml_plot        = max(ber_ml,        eps_ber);
ber_kbest_plot     = max(ber_kbest,     eps_ber);
ber_kbest_fix_plot = max(ber_kbest_fix, eps_ber);

% ---- 圖 1：Q1 – 只有 ML exhaustive 的 BER ----
figure;
semilogy(SNR_dB_list, ber_ml_plot, '-o','LineWidth',1.2);
grid on;
xlabel('SNR (dB)');
ylabel('BER');
ylim([1e-6 1]);
title(sprintf('Q1: ML exhaustive (3x3 MIMO, 16-QAM), N_{ch} = %d, N_{sym/ch} = %d', ...
    Nch, NsPerCh));
yline(targetBER,'k--','BER = 10^{-4}', ...
    'LabelHorizontalAlignment','left');
if ~isnan(SNR_ML)
    xline(SNR_ML,'--','ML','LabelOrientation','horizontal', ...
        'LabelVerticalAlignment','bottom');
end

% ---- 圖 2：Q2 – ML vs K-best (floating-point) ----
figure;
semilogy(SNR_dB_list, ber_ml_plot,    '-o','LineWidth',1.2); hold on;
semilogy(SNR_dB_list, ber_kbest_plot,'-s','LineWidth',1.2);
grid on;
xlabel('SNR (dB)');
ylabel('BER');
ylim([1e-6 1]);
legend('ML exhaustive','K-best (float)', 'Location','southwest');
title(sprintf('Q2: ML vs K-best (float), K = %d', K));
yline(targetBER,'k--','BER = 10^{-4}', ...
    'LabelHorizontalAlignment','left');
if ~isnan(SNR_ML)
    xline(SNR_ML,'--','ML','LabelOrientation','horizontal', ...
        'LabelVerticalAlignment','bottom');
end
if ~isnan(SNR_Kbest)
    xline(SNR_Kbest,'--','K-best float','LabelOrientation','horizontal', ...
        'LabelVerticalAlignment','bottom');
end

% ---- 圖 3：Q3 – K-best (float) vs K-best (fixed-point) ----
figure;
semilogy(SNR_dB_list, ber_kbest_plot,    '-s','LineWidth',1.2); hold on;
semilogy(SNR_dB_list, ber_kbest_fix_plot,'-^','LineWidth',1.2);
grid on;
xlabel('SNR (dB)');
ylabel('BER');
ylim([1e-6 1]);
legend('K-best (float)','K-best (fixed-point)', 'Location','southwest');
title(sprintf('Q3: K-best (float) vs fixed-point, K = %d', K));
yline(targetBER,'k--','BER = 10^{-4}', ...
    'LabelHorizontalAlignment','left');
if ~isnan(SNR_Kbest)
    xline(SNR_Kbest,'--','K-best float','LabelOrientation','horizontal', ...
        'LabelVerticalAlignment','bottom');
end
if ~isnan(SNR_KbestFx)
    xline(SNR_KbestFx,'--','K-best fixed','LabelOrientation','horizontal', ...
        'LabelVerticalAlignment','bottom');
end

%% ===================================================================== %%
%% Pattern 產生器：給 Q4~Q9 硬體模擬用 (R~, z_i, bits)
%% 這裡同時產生：
%%   1) pattern_R_fix_bin.txt          (6x6 R)
%%   2) pattern_z_fix_bin.txt          (Npat x 6 z)
%%   3) pattern_bits_tx_bin.txt        (Npat x 12 送出的 bits)
%%   4) pattern_bits_kbest_fix_bin.txt (Npat x 12 MATLAB fixed K-best 決策 bits)
%% ===================================================================== %%

% 目標：找出 K-best (fixed) 在 BER ≈ 10^-2 時對應的 SNR，當作硬體模擬的 SNR
targetBER_hw = 1e-2;
SNR_hw       = snr_at_targetBER(SNR_dB_list, ber_kbest_fix, ...
                  targetBER_hw, 'K-best(fixed) for HW pattern');

% 若無法插值，就 fallback 到 30 dB 當作測試 SNR
if isnan(SNR_hw)
    SNR_hw = 30;
    fprintf('[Pattern] Warning: 無法從 BER 曲線找到 1e-2，改用預設 SNR = %.2f dB\n', SNR_hw);
end

% 就近取到 SNR_dB_list 上的 grid
[~, idx_hw] = min(abs(SNR_dB_list - SNR_hw));
snr_db_hw   = SNR_dB_list(idx_hw);
fprintf('\n[Pattern] 使用 SNR = %.2f dB (約對應 K-best(fixed) 的 BER ≈ 1e-2)\n', snr_db_hw);

% 選一個 channel matrix 產生 pattern：這邊用第 1 個 H
ich_pat = 1;
H_pat   = H_all(:,:,ich_pat);

% 對該 channel 計算 noise variance
traceHH_pat     = trace(H_pat * H_pat');
sigma2_pat      = (Es * traceHH_pat) / (10^(snr_db_hw/10));
noise_sigma_pat = sqrt(sigma2_pat/2);

% 先把這個 H 做 real-value decomposition + QR，得到 R~
[H_tilde_pat, ~] = rvd(H_pat, zeros(3,1));
[Q_pat, R_pat]   = qr(H_tilde_pat, 0);

% 量化 R~ (double, Q 格式)
R_pat_fix = quant_fix(R_pat, fix_cfg.WL_R, fix_cfg.FL_R);  % 6x6, double Q-format

% Pattern 數量 (作業要求 500 組)
Npat = 500;

pattern_bits_tx        = zeros(Npat, 12);   % 每列 12 bits (TX bits)
pattern_bits_kbest_fix = zeros(Npat, 12);   % 每列 12 bits (MATLAB fixed K-best 決策)
pattern_z_fix          = zeros(Npat, 6);    % 每列 6 維 real z (已經 Q 格式)

for ip = 1:Npat
    % 產生一個 3x1 MIMO symbol & 對應 12 bits
    [bits_tx, x_tx] = tx_bits_and_symbols(S_const);
    
    % 加雜訊產生 y
    noise = noise_sigma_pat * (randn(3,1) + 1j*randn(3,1));
    y_rx  = H_pat * x_tx + noise;
    
    % 不必重算 QR，只用同一個 Q_pat 就好
    y_tilde = [real(y_rx); imag(y_rx)];  % 6x1
    z       = Q_pat.' * y_tilde;         % 6x1 real
    z_fix   = quant_fix(z, fix_cfg.WL_z, fix_cfg.FL_z);   % double, Q(WL_z,FL_z)
    
    pattern_bits_tx(ip,:) = bits_tx.';   % 存成 row
    pattern_z_fix(ip,:)   = z_fix.';     % 存成 row

    % === 用「同一個」 R_pat_fix, z_fix 做 fixed-point K-best (MATLAB golden) ===
    xtilde_hat_fix   = kbest_search_fixed(R_pat_fix, z_fix, K, fix_cfg);  % 6x1 real
    xhat_complex_fix = xtilde_hat_fix(1:3) + 1j*xtilde_hat_fix(4:6);      % 還原成 3x1 complex
    bits_hat_fix     = qam_vec2bits(xhat_complex_fix, S_const);           % 12x1 bits
    
    pattern_bits_kbest_fix(ip,:) = bits_hat_fix.';   % 存成 row
end

%======================================================================%
% 把 R_pat_fix / pattern_z_fix 轉成「對應 Q-format 的整數」，再轉 2 進位字串
%======================================================================%

SF_R = 2^fix_cfg.FL_R;
SF_z = 2^fix_cfg.FL_z;

R_int = round(R_pat_fix * SF_R);     % 6x6 integer
z_int = round(pattern_z_fix * SF_z); % Npatx6 integer

% 保護一下：clip 到合法範圍
R_int = max(min(R_int,  2^(fix_cfg.WL_R-1)-1), -2^(fix_cfg.WL_R-1));
z_int = max(min(z_int,  2^(fix_cfg.WL_z-1)-1), -2^(fix_cfg.WL_z-1));

% 轉成 2 進位字串 (two's complement)，每個欄位對應一個定點數
R_bin = strings(6,6);
for r = 1:6
    for c = 1:6
        R_bin(r,c) = int_to_bin_str(R_int(r,c), fix_cfg.WL_R);
    end
end

z_bin = strings(Npat,6);
for i = 1:Npat
    for j = 1:6
        z_bin(i,j) = int_to_bin_str(z_int(i,j), fix_cfg.WL_z);
    end
end

% bits_tx：一行一個 12-bit 字串
bits_tx_bin = strings(Npat,1);
for i = 1:Npat
    bits_tx_bin(i) = strjoin(string(pattern_bits_tx(i,:)), '');
end

% MATLAB fixed-point K-best 決策 bits：一行一個 12-bit 字串
bits_kbest_fix_bin = strings(Npat,1);
for i = 1:Npat
    bits_kbest_fix_bin(i) = strjoin(string(pattern_bits_kbest_fix(i,:)), '');
end

% 寫出 2 進位 pattern 檔案（原本 500 組）
writematrix(R_bin,     'pattern_R_fix_bin.txt',          'FileType','text','Delimiter',' ');
writematrix(z_bin,     'pattern_z_fix_bin.txt',          'FileType','text','Delimiter',' ');
writematrix(bits_tx_bin,        'pattern_bits_tx_bin.txt',        'FileType','text');
writematrix(bits_kbest_fix_bin, 'pattern_bits_kbest_fix_bin.txt', 'FileType','text');

fprintf('[Pattern] 已輸出 pattern_R_fix_bin.txt, pattern_z_fix_bin.txt,\n');
fprintf('          pattern_bits_tx_bin.txt, pattern_bits_kbest_fix_bin.txt\n');

%% ===================================================================== %%
%% =================== TA Pattern 另外一組測資 ===================
%% 使用助教給的：
%%   TriangularizedChannelMatrix-2.mat : 6x6 real upper-triangular (R~)
%%   ProcessedSignal-2.mat             : 6x1 real processed signal (z)
%% 並輸出到獨立檔案（加 _TA 後綴）：
%%   pattern_R_fix_bin_TA.txt
%%   pattern_z_fix_bin_TA.txt
%%   pattern_bits_tx_bin_TA.txt        (若無TX bits則輸出 placeholder)
%%   pattern_bits_kbest_fix_bin_TA.txt (MATLAB fixed K-best golden)
%% ===================================================================== %%

if exist(TA_R_file,'file') && exist(TA_z_file,'file')
    fprintf('\n[TA Pattern] 偵測到助教 pattern 檔案，開始產生另外一組測資...\n');

    sR = load(TA_R_file);
    sz = load(TA_z_file);

    % 兼容變數命名（以你提供的檔案為主）
    if isfield(sR,'TriangularizedChannelMatrix')
        R_ta = sR.TriangularizedChannelMatrix;
    else
        error('[TA Pattern] 找不到變數 TriangularizedChannelMatrix in %s', TA_R_file);
    end

    if isfield(sz,'ProcessedSignal')
        z_ta = sz.ProcessedSignal;
    else
        error('[TA Pattern] 找不到變數 ProcessedSignal in %s', TA_z_file);
    end

    % 檢查尺寸
    if ~isequal(size(R_ta), [6 6])
        error('[TA Pattern] R_ta size mismatch, expect 6x6, got %dx%d', size(R_ta,1), size(R_ta,2));
    end
    z_ta = z_ta(:); % force column
    if ~isequal(size(z_ta), [6 1])
        error('[TA Pattern] z_ta size mismatch, expect 6x1, got %dx%d', size(z_ta,1), size(z_ta,2));
    end

    % 量化到同一套 Q-format（確保跟硬體一致）
    R_ta_fix = quant_fix(R_ta, fix_cfg.WL_R, fix_cfg.FL_R);
    z_ta_fix = quant_fix(z_ta, fix_cfg.WL_z, fix_cfg.FL_z);

    % MATLAB fixed-point K-best golden 決策
    xtilde_hat_fix_ta   = kbest_search_fixed(R_ta_fix, z_ta_fix, K, fix_cfg);  % 6x1 real
    xhat_complex_fix_ta = xtilde_hat_fix_ta(1:3) + 1j*xtilde_hat_fix_ta(4:6);  % 3x1 complex
    bits_hat_fix_ta     = qam_vec2bits(xhat_complex_fix_ta, S_const);          % 12x1 bits

    % 轉整數再轉 bin
    SF_R = 2^fix_cfg.FL_R;
    SF_z = 2^fix_cfg.FL_z;

    R_ta_int = round(R_ta_fix * SF_R);
    z_ta_int = round(z_ta_fix.' * SF_z);   % 1x6 row

    R_ta_int = max(min(R_ta_int,  2^(fix_cfg.WL_R-1)-1), -2^(fix_cfg.WL_R-1));
    z_ta_int = max(min(z_ta_int,  2^(fix_cfg.WL_z-1)-1), -2^(fix_cfg.WL_z-1));

    R_ta_bin = strings(6,6);
    for r = 1:6
        for c = 1:6
            R_ta_bin(r,c) = int_to_bin_str(R_ta_int(r,c), fix_cfg.WL_R);
        end
    end

    z_ta_bin = strings(1,6);
    for j = 1:6
        z_ta_bin(1,j) = int_to_bin_str(z_ta_int(1,j), fix_cfg.WL_z);
    end

    bits_kbest_fix_bin_ta = strjoin(string(bits_hat_fix_ta.'), '');

    % TX bits：如果助教檔案有提供 BitsTx（12x1 或 1x12），就用；沒有就用 placeholder
    bits_tx_bin_ta = "000000000000";
    if isfield(sz,'BitsTx')
        b = sz.BitsTx(:).';
        if numel(b) == 12 && all((b==0)|(b==1))
            bits_tx_bin_ta = strjoin(string(b), '');
            fprintf('[TA Pattern] 讀到 BitsTx，將輸出真正的 TX bits。\n');
        else
            fprintf('[TA Pattern] BitsTx 格式不符，仍使用 placeholder 000...0。\n');
        end
    else
        fprintf('[TA Pattern] 注意：助教 mat 未提供 TX bits，pattern_bits_tx_bin%s.txt 將輸出 placeholder 000...0。\n', TA_suffix);
    end

    % 寫檔（獨立檔名）
    writematrix(R_ta_bin, sprintf('pattern_R_fix_bin%s.txt', TA_suffix), 'FileType','text','Delimiter',' ');
    writematrix(z_ta_bin, sprintf('pattern_z_fix_bin%s.txt', TA_suffix), 'FileType','text','Delimiter',' ');

    writematrix(string(bits_tx_bin_ta), ...
        sprintf('pattern_bits_tx_bin%s.txt', TA_suffix), 'FileType','text');

    writematrix(string(bits_kbest_fix_bin_ta), ...
        sprintf('pattern_bits_kbest_fix_bin%s.txt', TA_suffix), 'FileType','text');

    fprintf('[TA Pattern] 已輸出：pattern_R_fix_bin%s.txt, pattern_z_fix_bin%s.txt,\n', TA_suffix, TA_suffix);
    fprintf('             pattern_bits_tx_bin%s.txt, pattern_bits_kbest_fix_bin%s.txt\n', TA_suffix, TA_suffix);

    fprintf('[TA Pattern] MATLAB fixed K-best golden bits = %s\n', bits_kbest_fix_bin_ta);

else
    fprintf('\n[TA Pattern] 找不到 %s 或 %s，略過 TA pattern 產生。\n', TA_R_file, TA_z_file);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 以下是用到的 local functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [S_const, Es] = qam16_constellation()
    % 題目指定的 16-QAM 星座：
    % {±1 ± 1j, ±1 ± 3j, ±3 ± 1j, ±3 ± 3j}
    re = [-3 -1 1 3];
    im = [-3 -1 1 3];
    [Re, Im] = meshgrid(re, im);
    S_const = Re(:) + 1j*Im(:);  % 16x1
    Es = mean(abs(S_const).^2);  % 平均 symbol 能量
end

function Xcand = generate_all_candidates(S_const)
    % 所有 3x1 16-QAM 向量組合，共 16^3 = 4096 個
    M = numel(S_const);
    numCand = M^3;
    Xcand   = zeros(3, numCand);
    idx = 1;
    for i = 1:M
        for j = 1:M
            for k = 1:M
                Xcand(:,idx) = [S_const(i); S_const(j); S_const(k)];
                idx = idx + 1;
            end
        end
    end
end

function [bits_tx, x_tx] = tx_bits_and_symbols(S_const)
    % 隨機產生 12 bits -> 3 個 16-QAM 符號 -> 3x1 x_tx
    nSym    = 3;
    bits_tx = randi([0 1], 4*nSym, 1);  % 12 bits
    bits_mat = reshape(bits_tx, 4, []).';  % nSym x 4
    
    symIdx = zeros(nSym,1);
    for k = 1:nSym
        symIdx(k) = bits2int(bits_mat(k,:));  % 0..15
    end
    % 保持 column vector (3x1)
    x_tx = S_const(symIdx+1);
end

function d = bits2int(bvec)
    % 1xM bits (left-msb) -> 整數 0..2^M-1
    M = numel(bvec);
    pow2 = 2.^(M-1:-1:0);
    d = sum(bvec(:).' .* pow2);
end

function bvec = int2bits(d, M)
    % 整數 d (0..2^M-1) -> 1xM bits (left-msb)
    bvec = zeros(1,M);
    for i = 1:M
        bitPos   = M - i;               % 從 MSB 開始
        bvec(i)  = bitget(d, bitPos+1); % bitget 第1位是 LSB
    end
end

function [xhat_ml, metric_all] = ml_detector(H, y, Xcand)
    % ML full-search: 找出最小 ||y - H x||^2
    res        = y - H * Xcand;              % 3 x 4096
    metric_all = sum(abs(res).^2, 1);        % 1 x 4096
    [~, idx]   = min(metric_all);
    xhat_ml    = Xcand(:,idx);
    
    if nargout < 2
        metric_all = [];
    end
end

function bits_hat = qam_vec2bits(x_vec, S_const)
    % 3x1 QAM 向量 -> 12 bits
    nSym = numel(x_vec);
    bits_hat = zeros(4*nSym,1);
    for k = 1:nSym
        [~, idx] = min(abs(x_vec(k) - S_const));  % 找最近
        b = int2bits(idx-1, 4);
        bits_hat((k-1)*4+1 : k*4) = b.';
    end
end

function [H_tilde, y_tilde] = rvd(H, y)
    % Real-Value Decomposition: (3x3 complex) -> (6x6 real)
    % [Re{y}; Im{y}] = [Re{H} -Im{H}; Im{H} Re{H}] [Re{x}; Im{x}] + ...
    Hre = real(H);
    Him = imag(H);
    H_tilde = [Hre -Him;
               Him  Hre];    % 6x6
    
    y_tilde = [real(y); imag(y)];   % 6x1
end

function [xhat_complex, debug] = kbest_detector_complex(H, y, K, do_debug)
    % Q2: 浮點版 K-best detector (在 real domain 上跑)
    if nargin < 4
        do_debug = false;
    end

    [H_tilde, y_tilde] = rvd(H, y);          % 6x6, 6x1
    [Q, R]             = qr(H_tilde, 0);     % R: 6x6, Q: 6x6
    z                  = Q.' * y_tilde;      % 6x1
    
    [xtilde_hat, dbg]  = kbest_search(R, z, K, do_debug);  % 6x1
    xhat_complex       = xtilde_hat(1:3) + 1j*xtilde_hat(4:6);
    
    if do_debug
        debug = dbg;
    else
        debug = struct();
    end
end

function xhat_complex = kbest_detector_complex_fixed(H, y, K, cfg)
    % Q3: Fixed-point K-best detector
    [H_tilde, y_tilde] = rvd(H, y);
    [Q, R]             = qr(H_tilde, 0);
    z                  = Q.' * y_tilde;
    
    % 量化 R, z (double Q-format)
    Rq = quant_fix(R, cfg.WL_R, cfg.FL_R);
    zq = quant_fix(z, cfg.WL_z, cfg.FL_z);
    
    xtilde_hat   = kbest_search_fixed(Rq, zq, K, cfg);
    xhat_complex = xtilde_hat(1:3) + 1j*xtilde_hat(4:6);
end

function [xtilde_hat, debug] = kbest_search(R, z, K, do_debug)
    % 浮點版 K-best tree search (real domain, L=6, PAM4 = {-3,-1,1,3})
    if nargin < 4
        do_debug = false;
    end

    L = 6;
    pam4 = [-3 -1 1 3];
    nSymReal = numel(pam4);
    
    % ---- 第 L 層初始化 ----
    paths_x = zeros(nSymReal, L);
    PED     = zeros(nSymReal, 1);
    level   = L;
    for sIdx = 1:nSymReal
        x_vec = zeros(1, L);
        x_vec(level) = pam4(sIdx);
        T = z(level) - R(level,level) * x_vec(level);
        PED(sIdx)   = T^2;
        paths_x(sIdx,:) = x_vec;
    end
    
    [PED, idxSort] = sort(PED);
    Kkeep          = min(K, length(PED));
    PED            = PED(1:Kkeep);
    paths_x        = paths_x(idxSort(1:Kkeep), :);
    
    % ---- 往上跑到 level=1 ----
    for level = L-1:-1:1
        nParent   = size(paths_x, 1);
        new_paths = zeros(nParent*nSymReal, L);
        new_PED   = zeros(nParent*nSymReal, 1);
        cnt = 0;
        
        for p = 1:nParent
            parent_x = paths_x(p,:);
            for sIdx = 1:nSymReal
                cnt = cnt + 1;
                child_x = parent_x;
                child_x(level) = pam4(sIdx);
                
                T = z(level) - R(level,level:end) * child_x(level:end).';
                ped_child = PED(p) + T^2;
                
                new_paths(cnt,:) = child_x;
                new_PED(cnt)     = ped_child;
            end
        end
        
        [new_PED, idxSort] = sort(new_PED);
        Kkeep   = min(K, length(new_PED));
        PED     = new_PED(1:Kkeep);
        paths_x = new_paths(idxSort(1:Kkeep), :);
    end
    
    [~, bestIdx] = min(PED);
    xtilde_hat   = paths_x(bestIdx,:).';
    
    if do_debug
        debug.leaf_PED = PED;
    else
        debug = struct();
    end
end

function xtilde_hat = kbest_search_fixed(R, z, K, cfg)
    % Fixed-point 版本的 K-best search
    L = 6;
    pam4 = [-3 -1 1 3];
    nSymReal = numel(pam4);
    
    % ---- 第 L 層初始化 ----
    paths_x = zeros(nSymReal, L);
    PED     = zeros(nSymReal, 1);
    level   = L;
    for sIdx = 1:nSymReal
        x_vec = zeros(1, L);
        x_vec(level) = pam4(sIdx);
        T = z(level) - R(level,level) * x_vec(level);
        T = quant_fix(T, cfg.WL_T, cfg.FL_T);
        ped = T.^2;
        ped = quant_fix(ped, cfg.WL_PED, cfg.FL_PED);
        
        PED(sIdx)       = ped;
        paths_x(sIdx,:) = x_vec;
    end
    
    [PED, idxSort] = sort(PED);
    Kkeep          = min(K, length(PED));
    PED            = PED(1:Kkeep);
    paths_x        = paths_x(idxSort(1:Kkeep), :);
    
    % ---- 往上到 level=1 ----
    for level = L-1:-1:1
        nParent   = size(paths_x, 1);
        new_paths = zeros(nParent*nSymReal, L);
        new_PED   = zeros(nParent*nSymReal, 1);
        cnt = 0;
        
        for p = 1:nParent
            parent_x = paths_x(p,:);
            for sIdx = 1:nSymReal
                cnt = cnt + 1;
                child_x = parent_x;
                child_x(level) = pam4(sIdx);
                
                T = z(level) - R(level,level:end) * child_x(level:end).';
                T = quant_fix(T, cfg.WL_T, cfg.FL_T);
                
                ped_child = PED(p) + T.^2;
                ped_child = quant_fix(ped_child, cfg.WL_PED, cfg.FL_PED);
                
                new_paths(cnt,:) = child_x;
                new_PED(cnt)     = ped_child;
            end
        end
        
        [new_PED, idxSort] = sort(new_PED);
        Kkeep   = min(K, length(new_PED));
        PED     = new_PED(1:Kkeep);
        paths_x = new_paths(idxSort(1:Kkeep), :);
    end
    
    [~, bestIdx] = min(PED);
    xtilde_hat   = paths_x(bestIdx,:).';
end

function yq = quant_fix(x, WL, FL)
    % Q-format 量化:
    % WL: 總 bits (含 sign)
    % FL: 小數 bits
    SF     = 2^FL;
    maxInt = 2^(WL-1)-1;
    minInt = -2^(WL-1);
    
    x_int = round(x * SF);
    x_int = min(max(x_int, minInt), maxInt);
    
    yq = x_int / SF;
end

function binStr = int_to_bin_str(val, WL)
    % 把「有號整數 val」轉成「WL-bit two's complement 2 進位字串」
    maxInt = 2^(WL-1)-1;
    minInt = -2^(WL-1);
    val = round(val);
    val = min(max(val, minInt), maxInt);
    if val < 0
        val_mod = 2^WL + val;
    else
        val_mod = val;
    end
    binStr = dec2bin(val_mod, WL);
end

function SNR_at = snr_at_targetBER(SNR_dB_list, ber_curve, targetBER, name)
    % 用插值找在特定 BER 下的 SNR (dB)
    SNR_at = NaN;
    
    idx = find(ber_curve <= targetBER);
    if isempty(idx)
        fprintf('[%s] BER 還沒低到 %.1e，無法插值 SNR。\n', name, targetBER);
        return;
    end
    
    idx0 = idx(1);
    if idx0 == 1
        SNR_at = SNR_dB_list(idx0);
        fprintf('[%s] Approx. SNR @ BER=%.1e ≈ %.3f dB (no interp)\n', ...
            name, targetBER, SNR_at);
        return;
    end
    
    eps_val = 1e-12;
    x1 = log10(max(ber_curve(idx0-1), eps_val));  y1 = SNR_dB_list(idx0-1);
    x2 = log10(max(ber_curve(idx0),   eps_val));  y2 = SNR_dB_list(idx0);
    xt = log10(targetBER);
    
    if x2 == x1
        SNR_at = y2;
    else
        SNR_at = y1 + (y2-y1) * (xt - x1) / (x2 - x1);
    end
    
    fprintf('[%s] SNR @ BER=%.1e ≈ %.3f dB\n', name, targetBER, SNR_at);
end
