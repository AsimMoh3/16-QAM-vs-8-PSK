% =====================================================================
% EE322 Digital Communications - MATLAB Mini Project (Group 3019)
% Topic 4: M-ary PSK vs M-ary QAM - power and bandwidth efficiency
%
% d = 4 = last digit of the first student's ID (441108684). d is even, so
%   8-PSK is compared with 16-QAM, with QPSK as the common reference.
%   16-PSK is added as an extra scheme to compare PSK and QAM at equal M.
%
% Running this script (about 1-2 minutes) reproduces every figure and every
% numerical table of the report:
%   figures/  fig1 ... fig10 (PNG, 300 dpi) in report order
%   results/  *.csv tables and summary.txt
%   audio/    received speech files (only if runSpeech = true)
% Only base MATLAB is used for the simulation (randi, randn, min, erfc).
% Tested in MATLAB-compatible GNU Octave 8.4.
% =====================================================================
clear; clc; close all;
tStart = tic;

d = 4;                              % last digit of first student's ID
rng(d);                             % fixed seed -> reproducible results
Q = @(x) 0.5*erfc(x/sqrt(2));       % Q-function (base MATLAB only)
runSpeech = true;                   % set false to skip the speech test

here = fileparts(mfilename('fullpath'));    % run inside this script's folder
if ~isempty(here), cd(here); end
for f = {'figures', 'results', 'audio'}     % output folders, full paths so that
    out = fullfile(pwd, f{1});               % folders of the same name elsewhere
    if exist(out, 'dir') ~= 7, mkdir(out); end   % on the MATLAB path are ignored
end
try, set(groot, 'defaultFigureTheme', 'light'); catch, end   % white figures in MATLAB R2025a+
set(0, 'DefaultAxesFontSize', 15, 'DefaultTextFontSize', 15, ...
       'DefaultLineLineWidth', 1.3);

% Figure 1: the idea of M-PSK and M-QAM; Figure 2: block diagrams
draw_psk_qam_intro('figures/fig1_psk_qam_intro.png');
draw_block_diagram('figures/fig2_block_diagrams.png');

%% 1) Parameters ------------------------------------------------------
if mod(d, 2) == 0
    pairPSK = 8;  pairQAM = 16;     % d even
else
    pairPSK = 16; pairQAM = 64;     % d odd
end
% name, type, M  (rows 1-3: required schemes, row 4: extra)
schemes = { 'QPSK',                     'psk', 4;
            sprintf('%d-PSK', pairPSK), 'psk', pairPSK;
            sprintf('%d-QAM', pairQAM), 'qam', pairQAM;
            '16-PSK',                   'psk', 16 };
nS = size(schemes, 1);

EbN0dB   = 0:1:20;          % simulation grid (dB)
EbN0fine = 0:0.01:22;       % fine grid for theory and read-off
minErr   = 100;             % >= 100 bit errors per point
maxBits  = 6e7;             % safety limit per point
blockSym = 2e5;             % symbols per vectorised block
berFloor = 2e-6;            % skip points whose theoretical BER < this
targets  = [1e-3 1e-4];     % BER targets for the read-off table
EsN0scatter_dB = 12;        % Es/N0 of the noisy-constellation plot
nScatter = 4000;            % symbols in the noisy-constellation plot
alphaRC  = [0 0.25 0.5 0.75 1];   % raised-cosine roll-off factors
RbExample = 10e6;           % example bit rate for the bandwidth table

col = [0 0.45 0.74; 0.85 0.33 0.10; 0.20 0.60 0.20; 0.50 0.50 0.50];
mrk = {'o', 's', '^', 'd'};

%% 2) Transmitter: constellations and automatic checks ----------------
pts = cell(nS, 1);
Es = zeros(nS,1); dmin = Es; grayOK = false(nS,1); papr = Es;
fprintf('Scheme   Es      d_min   d_min(theory)  Gray  PAPR(dB)\n');
for s = 1:nS
    M = schemes{s,3};
    if strcmp(schemes{s,2}, 'psk')
        pts{s} = psk_constellation(M);   dTh = 2*sin(pi/M);
    else
        pts{s} = qam_constellation(M);   dTh = sqrt(6/(M - 1));
    end
    [Es(s), dmin(s), grayOK(s), papr(s)] = check_constellation(pts{s});
    fprintf('%-8s %.4f  %.4f  %.4f         %d     %.2f\n', schemes{s,1}, ...
            Es(s), dmin(s), dTh, grayOK(s), papr(s));
    if abs(Es(s) - 1) > 1e-12 || abs(dmin(s) - dTh) > 1e-12 || ~grayOK(s)
        error('Constellation check failed for %s', schemes{s,1});
    end
end

% Figure 3 (Task 1): constellations, bit labels and ML decision regions
figure('Position', [100 100 1200 430]);
for s = 1:3
    axes('Position', [0.075 + (s-1)*0.33, 0.14, 0.255, 0.76]); hold on;
    p = pts{s};  M = numel(p);  k = log2(M);
    plot_decision_regions(p, schemes{s,2}, 1.4);
    plot(real(p), imag(p), 'o', 'MarkerSize', 8, 'MarkerFaceColor', ...
         col(1,:), 'MarkerEdgeColor', col(1,:));
    for L = 0:M-1
        text(real(p(L+1)), imag(p(L+1)) + 0.15, dec2bin(L, k), ...
             'HorizontalAlignment', 'center', 'FontSize', 14);
    end
    axis equal; box on; xlim([-1.4 1.4]); ylim([-1.4 1.4]);
    xlabel('In-phase (normalised)'); ylabel('Quadrature (normalised)');
    title(sprintf('%s (d_{min} = %.3f)', schemes{s,1}, dmin(s)));
end
print('-dpng', '-r300', 'figures/fig3_constellations.png');

%% 3)+4) Channel and receiver: Monte-Carlo SER / BER ------------------
SER = nan(nS, numel(EbN0dB));  BER = SER;
NB = zeros(nS, numel(EbN0dB));  NE = NB;
SERth = zeros(nS, numel(EbN0fine));  BERth = SERth;
for s = 1:nS
    M = numel(pts{s});  k = log2(M);
    SERth(s,:) = theory_ser(schemes{s,2}, M, k*10.^(EbN0fine/10));
    BERth(s,:) = SERth(s,:) / k;            % Gray approximation
    thGrid = theory_ser(schemes{s,2}, M, k*10.^(EbN0dB/10)) / k;
    grid_s = EbN0dB;  grid_s(thGrid < berFloor) = NaN;   % skipped points
    tic;
    [SER(s,:), BER(s,:), NB(s,:), NE(s,:)] = simulate_awgn_link( ...
        pts{s}, grid_s, minErr, maxBits, blockSym);
    skipped = EbN0dB(isnan(grid_s));
    fprintf('%-8s %.2e bits in %5.1f s; skipped Eb/N0 = %d..%d dB\n', ...
        schemes{s,1}, sum(NB(s,:)), toc, min(skipped), max(skipped));
end

%% 5) Results: figures ------------------------------------------------
% Figures 5 and 6: SER and BER, simulation vs theory
names = {'SER', 'BER'};  data = {SER, BER};  theo = {SERth, BERth};
fname = {'figures/fig5_ser.png', 'figures/fig6_ber.png'};   % Tasks 2 and 3
for f = 1:2
    figure('Position', [100 100 540 430]);      % sized for a half-width figure
    h = new_handles(nS);
    for s = 1:nS
        ls = '-';  if s == 4, ls = '--'; end
        semilogy(EbN0fine, theo{f}(s,:), ls, 'Color', col(s,:)); hold on;
        h(s) = semilogy(EbN0dB, data{f}(s,:), mrk{s}, 'Color', col(s,:), ...
                 'MarkerFaceColor', col(s,:), 'MarkerSize', 6);
    end
    grid on; axis([0 20 1e-6 1]);
    xlabel('E_b/N_0 (dB)'); ylabel(names{f});
    legend(h, {'QPSK', schemes{2,1}, schemes{3,1}, '16-PSK'}, ...
           'Location', 'southwest');
    title('Markers: simulation, lines: theory');
    print('-dpng', '-r300', fname{f});
end

% Required Eb/N0 at the BER targets (simulation and theory)
req = nan(nS, 2, 2);                % scheme x target x (sim, theory)
for s = 1:nS
    for t = 1:2
        req(s,t,1) = ebn0_at_ber(EbN0dB,   BER(s,:),   targets(t));
        req(s,t,2) = ebn0_at_ber(EbN0fine, BERth(s,:), targets(t));
    end
end

% Figure 7: power-bandwidth plane at BER = 1e-4 with the Shannon limit
figure('Position', [100 100 540 430]);
etaS = linspace(0.05, 6, 300);
EbN0Sh = 10*log10((2.^etaS - 1)./etaS);         % Shannon boundary
fill([EbN0Sh -2 -2], [etaS 6 0.05], [0.93 0.93 0.93], 'EdgeColor', 'none');
hold on;
hS = plot(EbN0Sh, etaS, 'k-', 'LineWidth', 1.6);
text(-1.5, 5.4, 'not achievable', 'FontSize', 13, 'Color', [0.4 0.4 0.4]);
h = new_handles(nS);
for s = 1:nS
    eta = log2(numel(pts{s}));
    h(s) = plot(req(s,2,1), eta, mrk{s}, 'Color', col(s,:), ...
                'MarkerFaceColor', col(s,:), 'MarkerSize', 10);
    text(req(s,2,1), eta + 0.35, schemes{s,1}, 'FontSize', 13, ...
         'HorizontalAlignment', 'center');      % label above the marker
end
grid on; box on; xlim([-2 20]); ylim([0 6]);
xlabel('Required E_b/N_0 at BER = 10^{-4} (dB)');
ylabel('\eta = log_2M (bit/s/Hz)');
legend([hS h], [{'Shannon limit'}, schemes(:,1).'], 'Location', 'southeast');
title('Power-bandwidth plane');
print('-dpng', '-r300', 'figures/fig7_power_bandwidth.png');   % Task 4

% Figure 8: noisy constellations at the same Es/N0, errors in red
figure('Position', [100 100 900 470]);
sigma = sqrt((1/10^(EsN0scatter_dB/10))/2);     % Es = 1
serScatter = zeros(1, 2);
for j = 1:2
    s = j + 1;                                  % 8-PSK and 16-QAM
    p = pts{s};  M = numel(p);
    lab = randi([0 M-1], nScatter, 1);
    r = p(lab + 1) + sigma*(randn(nScatter,1) + 1j*randn(nScatter,1));
    [~, idx] = min(abs(r - p.').^2, [], 2);
    wrong = (idx - 1) ~= lab;
    serScatter(j) = mean(wrong);
    axes('Position', [0.07 + (j-1)*0.49, 0.25, 0.40, 0.66]); hold on;
    hB = plot_decision_regions(p, schemes{s,2}, 1.5);
    hC = plot(real(r(~wrong)), imag(r(~wrong)), '.', 'Color', col(s,:), 'MarkerSize', 4);
    hW = plot(real(r(wrong)), imag(r(wrong)), '.', 'Color', [0.85 0 0], 'MarkerSize', 9);
    hI = plot(real(p), imag(p), 'k+', 'MarkerSize', 10, 'LineWidth', 1.8);
    axis equal; box on; xlim([-1.5 1.5]); ylim([-1.5 1.5]);
    xlabel('In-phase (normalised)'); ylabel('Quadrature (normalised)');
    title(sprintf('%s: SER = %.3f', schemes{s,1}, serScatter(j)));
    if j == 1                                   % one legend, below both panels
        lg = legend([hC hW hI hB], {'Correct decision', 'Wrong decision', ...
             'Ideal point', 'Decision boundary'}, 'Orientation', 'horizontal', 'FontSize', 13);
    end
end
set(lg, 'Position', [0.12 0.015 0.76 0.07]);
print('-dpng', '-r300', 'figures/fig8_noisy_constellations.png');   % Task 5

%% 6) Results: tables (CSV files) -------------------------------------
% (a) all BER points with 95 % confidence intervals
fid = fopen('results/ber_results.csv', 'w');
fprintf(fid, 'scheme,EbN0_dB,bits,bit_errors,SER_sim,BER_sim,BER_theory,CI95_low,CI95_high\n');
for s = 1:nS
    M = numel(pts{s});  k = log2(M);
    for n = 1:numel(EbN0dB)
        if isnan(BER(s,n))
            fprintf(fid, '%s,%d,0,0,not simulated,not simulated,%.3e,,\n', schemes{s,1}, ...
                    EbN0dB(n), theory_ser(schemes{s,2}, M, k*10^(EbN0dB(n)/10))/k);
            continue;
        end
        hw = 1.96*sqrt(BER(s,n)*(1 - BER(s,n))/NB(s,n));   % normal approx.
        fprintf(fid, '%s,%d,%d,%d,%.4e,%.4e,%.4e,%.4e,%.4e\n', schemes{s,1}, ...
            EbN0dB(n), NB(s,n), NE(s,n), SER(s,n), BER(s,n), ...
            theory_ser(schemes{s,2}, M, k*10^(EbN0dB(n)/10))/k, BER(s,n)-hw, BER(s,n)+hw);
    end
end
fclose(fid);

% (b) required Eb/N0, simulation vs theory
fid = fopen('results/required_ebn0.csv', 'w');
fprintf(fid, 'scheme,eta,sim_1e-3,theory_1e-3,diff_1e-3,sim_1e-4,theory_1e-4,diff_1e-4\n');
r2 = round(req*100)/100;            % differences of the printed values
for s = 1:nS
    fprintf(fid, '%s,%d,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f\n', schemes{s,1}, ...
        log2(numel(pts{s})), r2(s,1,1), r2(s,1,2), abs(r2(s,1,1)-r2(s,1,2)), ...
        r2(s,2,1), r2(s,2,2), abs(r2(s,2,1)-r2(s,2,2)));
end
fclose(fid);

% (c) engineering comparison table
fid = fopen('results/comparison_table.csv', 'w');
fprintf(fid, 'quantity');  fprintf(fid, ',%s', schemes{:,1});  fprintf(fid, '\n');
rowsC = {'bits_per_symbol', 'eta_bit_per_s_per_Hz', 'Es', 'dmin', 'dmin2_over_Eb', ...
         'EbN0_req_1e-3_dB', 'EbN0_req_1e-4_dB', 'amplitude_levels', ...
         'symbol_PAPR_dB', 'distance_computations_per_symbol'};
for rr = 1:numel(rowsC)
    fprintf(fid, '%s', rowsC{rr});
    for s = 1:nS
        M = numel(pts{s});  k = log2(M);
        v = [k, k, Es(s), dmin(s), dmin(s)^2*k, req(s,1,1), req(s,2,1), ...
             numel(unique(round(abs(pts{s})*1e9))), papr(s), M];
        fprintf(fid, ',%.4g', v(rr));
    end
    fprintf(fid, '\n');
end
fclose(fid);

% (d) bandwidth with raised-cosine pulses: eta = log2(M)/(1+alpha)
fid = fopen('results/rolloff_table.csv', 'w');
fprintf(fid, 'alpha');
for s = 1:nS, fprintf(fid, ',eta_%s,B_%s_MHz', schemes{s,1}, schemes{s,1}); end
fprintf(fid, '\n');
for a = alphaRC
    fprintf(fid, '%.2f', a);
    for s = 1:nS
        k = log2(numel(pts{s}));
        fprintf(fid, ',%.3f,%.3f', k/(1 + a), RbExample*(1 + a)/k/1e6);
    end
    fprintf(fid, '\n');
end
fclose(fid);

% (e) validation against the exact QPSK result BER = Q(sqrt(2 Eb/N0))
okQ = ~isnan(BER(1,:));
berExact = Q(sqrt(2*10.^(EbN0dB(okQ)/10)));
hwQ = 1.96*sqrt(BER(1,okQ).*(1 - BER(1,okQ))./NB(1,okQ));
inCI = abs(BER(1,okQ) - berExact) <= hwQ;
fid = fopen('results/summary.txt', 'w');
fprintf(fid, 'QPSK exact-BER check: max relative deviation = %.1f %%, %d of %d points inside 95%% CI\n', ...
        100*max(abs(BER(1,okQ) - berExact)./berExact), sum(inCI), sum(okQ));
fprintf(fid, 'Scatter test at Es/N0 = %d dB: SER %s = %.4f, SER %s = %.4f\n', ...
        EsN0scatter_dB, schemes{2,1}, serScatter(1), schemes{3,1}, serScatter(2));
for s = 1:nS
    ok = ~isnan(BER(s,:));
    fprintf(fid, '%s: %d points simulated (%d..%d dB), total bits %.3g, min errors %d\n', ...
        schemes{s,1}, sum(ok), min(EbN0dB(ok)), max(EbN0dB(ok)), sum(NB(s,:)), min(NE(s,ok)));
end
fclose(fid);
type('results/required_ebn0.csv');  type('results/summary.txt');

%% 7) Extra: transmitting a real speech signal (optional) -------------
if runSpeech
    nPCM = 8;                                   % bits per sample
    [x, fsx] = audioread('speech.wav');
    x = x(:,1);                                 % mono
    if fsx ~= 8000                              % resample to 8 kHz
        tOld = (0:numel(x)-1)/fsx;  tNew = 0:1/8000:tOld(end);
        x = interp1(tOld, x, tNew).';  fsx = 8000;
    end
    x = x / max(abs(x));                        % full scale = +-1

    % PCM encoder: uniform 8-bit quantiser -> bits (MSB first)
    Lq   = 2^nPCM;
    q    = round((x + 1)/2 * (Lq - 1));         % integer 0..255
    xq   = 2*q/(Lq - 1) - 1;                    % quantised speech
    pcmB = mod(floor(q ./ 2.^(nPCM-1:-1:0)), 2);
    pcmB = reshape(pcmB.', [], 1);
    nBitsSp = numel(pcmB);
    SNRq = 10*log10(sum(x.^2)/sum((x - xq).^2));   % quantisation only
    msbErrShare = nan(3, 1);

    EbN0sp = 0:2:16;
    nTrial = 20;                                % independent noise trials
    SNRout = zeros(3, numel(EbN0sp));  BERsp = SNRout;  EsSp = zeros(3,1);
    SNRmin = SNRout;  SNRmax = SNRout;  BER1 = SNRout;   % BER1 = trial 1 only
    xr = cell(3, numel(EbN0sp));                % trial 1 is kept for listening
    for s = 1:3
        k   = log2(numel(pts{s}));
        pad = mod(-nBitsSp, k);                 % pad to a multiple of k
        for e = 1:numel(EbN0sp)
            nErr = 0;  errPow = zeros(nTrial, 1);
            msbPow = 0;  totPow = 0;
            for tr = 1:nTrial
                [bh, EsSp(s)] = awgn_link_bits([pcmB; zeros(pad,1)], pts{s}, EbN0sp(e));
                bh = bh(1:nBitsSp);
                nErr = nErr + sum(bh ~= pcmB);
                % PCM decoder: bits -> integer -> amplitude
                qh = reshape(bh, nPCM, []).' * 2.^(nPCM-1:-1:0).';
                y  = 2*qh/(Lq - 1) - 1;
                if tr == 1, xr{s,e} = y;  BER1(s,e) = mean(bh ~= pcmB); end
                errPow(tr) = sum((x - y).^2);
                if EbN0sp(e) == 10              % share of error from MSB
                    msbWrong = reshape(bh, nPCM, []).';
                    msbWrong = msbWrong(:,1) ~= floor(q/128);
                    msbPow = msbPow + sum((xq(msbWrong) - y(msbWrong)).^2);
                    totPow = totPow + sum((xq - y).^2);
                end
            end
            BERsp(s,e)  = nErr / (nTrial*nBitsSp);
            SNRtr       = 10*log10(sum(x.^2) ./ errPow);
            SNRout(s,e) = 10*log10(sum(x.^2) / mean(errPow));   % average
            SNRmin(s,e) = min(SNRtr);  SNRmax(s,e) = max(SNRtr);
            if EbN0sp(e) == 10, msbErrShare(s) = msbPow / totPow; end
        end
    end
    % first Eb/N0 where the speech SNR is within 1 dB of the PCM limit
    thr = nan(3,1);
    for s = 1:3
        i1 = find(SNRout(s,:) >= SNRq - 1, 1);
        if ~isempty(i1), thr(s) = EbN0sp(i1); end
    end

    fid = fopen('results/speech_results.csv', 'w');
    fprintf(fid, 'samples,%d\nbits,%d\nfs_Hz,%d\nbit_rate_kbps,%d\nSNR_PCM_dB,%.2f\ntrials,%d\n', ...
            numel(x), nBitsSp, fsx, fsx*nPCM/1000, SNRq, nTrial);
    fprintf(fid, 'scheme,Es_measured,threshold_dB,MSB_error_share_at_10dB,BERtrial1_8dB');
    fprintf(fid, ',SNR_%ddB', EbN0sp);  fprintf(fid, ',BERspeech_%ddB', EbN0sp);
    fprintf(fid, ',BERrandom_%ddB', EbN0sp);
    fprintf(fid, ',SNRmin_%ddB', EbN0sp);  fprintf(fid, ',SNRmax_%ddB', EbN0sp);  fprintf(fid, '\n');
    for s = 1:3
        fprintf(fid, '%s,%.4f,%d,%.3f,%.3e', schemes{s,1}, EsSp(s), thr(s), msbErrShare(s), BER1(s,EbN0sp == 8));
        fprintf(fid, ',%.2f', SNRout(s,:));  fprintf(fid, ',%.3e', BERsp(s,:));
        [~, ii] = ismember(EbN0sp, EbN0dB);
        fprintf(fid, ',%.3e', BER(s,ii));
        fprintf(fid, ',%.2f', SNRmin(s,:));  fprintf(fid, ',%.2f', SNRmax(s,:));  fprintf(fid, '\n');
    end
    fclose(fid);
    type('results/speech_results.csv');

    % Figure 4: the speech message at the transmitter and at the receiver
    % of both schemes, at the same Eb/N0 = 8 dB
    eShow = find(EbN0sp == 8);
    t = (0:numel(x)-1)/fsx;
    figure('Position', [100 100 1000 620]);
    sig = {xq, xr{2,eShow}, xr{3,eShow}};
    ttl = {'Transmitter: speech message after 8-bit PCM', ...
        sprintf('Receiver, %s (E_b/N_0 = 8 dB, trial 1, BER = %.1e)', schemes{2,1}, BER1(2,eShow)), ...
        sprintf('Receiver, %s (E_b/N_0 = 8 dB, trial 1, BER = %.1e)', schemes{3,1}, BER1(3,eShow))};
    lgd = {'Transmitted', sprintf('Received (%s)', schemes{2,1}), ...
           sprintf('Received (%s)', schemes{3,1})};
    cc = {[0.25 0.25 0.25], col(2,:), col(3,:)};
    for i = 1:3
        axes('Position', [0.08, 0.72 - (i-1)*0.3, 0.9, 0.2]);
        plot(t, sig{i}, 'Color', cc{i}, 'LineWidth', 0.6); grid on; box on;
        ylim([-1.1 1.75]); xlim([0 t(end)]); ylabel('Amplitude');
        set(gca, 'YTick', -1:0.5:1);           % headroom above +1 for the legend
        title(ttl{i}, 'FontWeight', 'normal');
        legend(lgd(i), 'Location', 'northeast', 'FontSize', 13);   % cell label
        if i < 3, set(gca, 'XTickLabel', []); end   % one shared time axis
    end
    xlabel('Time (s)');
    print('-dpng', '-r300', 'figures/fig4_speech_message.png');

    % Figure 9: output SNR of the recovered speech vs Eb/N0
    figure('Position', [100 100 540 430]);
    h = new_handles(4);
    for s = 1:3                                 % mean, bars = min..max of trials
        h(s) = errorbar(EbN0sp, SNRout(s,:), SNRout(s,:) - SNRmin(s,:), ...
               SNRmax(s,:) - SNRout(s,:), ['-' mrk{s}]); hold on;
        set(h(s), 'Color', col(s,:), 'MarkerFaceColor', col(s,:));
    end
    h(4) = plot([0 16], SNRq*[1 1], 'k--');
    yLo = min(-12, 5*floor(min(SNRmin(:))/5));  % axis fits any speech file
    grid on; xlim([-0.5 16.5]); ylim([yLo 40]);
    xlabel('E_b/N_0 (dB)'); ylabel('Output SNR of speech (dB)');
    legend(h, [schemes(1:3,1).', {'8-bit PCM limit'}], 'Location', 'northwest');
    title(sprintf('Recovered speech, mean of %d trials', nTrial));
    print('-dpng', '-r300', 'figures/fig9_speech_snr.png');   % additional work

    audiowrite('audio/speech_original_8bitPCM.wav', xq, fsx);
    audiowrite(sprintf('audio/speech_%s_8dB.wav', schemes{2,1}), xr{2,eShow}, fsx);
    audiowrite(sprintf('audio/speech_%s_8dB.wav', schemes{3,1}), xr{3,eShow}, fsx);
    audiowrite(sprintf('audio/speech_%s_14dB.wav', schemes{2,1}), xr{2,EbN0sp == 14}, fsx);
    audiowrite(sprintf('audio/speech_%s_14dB.wav', schemes{3,1}), xr{3,EbN0sp == 14}, fsx);
    % To listen in MATLAB:  sound(xq, fsx);  sound(xr{3,eShow}, fsx);
end

%% 8) Pulse shaping: measured spectrum and waveform PAPR ---------------
% The bandwidth (1+alpha)Rs in (10) is theoretical. Here the symbols are shaped with a
% root-raised-cosine (RRC) pulse, alpha = 0.25, at the same bit rate Rb,
% and the 99 % occupied bandwidth and the PAPR are measured from the waveform.
alphaPS = 0.25;  spanPS = 10;               % roll-off, filter span (symbols)
fsRb    = 12;                               % samples per bit period
nSymPS  = 20000;  nfft = 4096;              % symbols, FFT length
win  = 0.5 - 0.5*cos(2*pi*(0:nfft-1).'/(nfft-1));   % Hann window
fAx  = (-nfft/2:nfft/2-1).' / nfft * fsRb;  % frequency in units of Rb
PSD  = zeros(nfft, 3);
psTab = zeros(3, 5);    % B_theory, B99_meas, PAPR_symbol, P_0.1%, PAPR_waveform
for s = 1:3
    p = pts{s};  M = numel(p);  k = log2(M);
    sps = fsRb * k;                          % samples per symbol
    hR  = rrc_filter(alphaPS, spanPS, sps);
    symPS = p(randi([0 M-1], nSymPS, 1) + 1);
    up  = zeros(nSymPS*sps, 1);  up(1:sps:end) = symPS;
    xw  = conv(up, hR);
    xw  = xw(spanPS*sps + 1 : end - spanPS*sps);     % drop filter edges
    xw  = xw / sqrt(mean(abs(xw).^2));                % unit average power
    % averaged periodogram (Welch method, 50 % overlap)
    nSeg = floor((numel(xw) - nfft) / (nfft/2)) + 1;
    for g = 1:nSeg
        seg = xw((g-1)*nfft/2 + (1:nfft));
        PSD(:,s) = PSD(:,s) + abs(fftshift(fft(seg .* win))).^2;
    end
    PSD(:,s) = PSD(:,s) / max(PSD(:,s));
    % 99 % occupied bandwidth (two-sided, in units of Rb)
    c = cumsum(PSD(:,s)) / sum(PSD(:,s));
    B99 = fAx(find(c >= 0.995, 1)) - fAx(find(c >= 0.005, 1));
    % instantaneous power exceeded 0.1 % of the time (CCDF level) and the
    % waveform PAPR = peak power / average power
    pw  = sort(abs(xw).^2, 'descend');
    psTab(s,:) = [(1 + alphaPS)/k, B99, papr(s), ...
                  10*log10(pw(ceil(1e-3*numel(pw)))), 10*log10(pw(1))];
end

% Figure 10: spectra of the RRC-shaped signals at the same bit rate
figure('Position', [100 100 540 430]);
h = new_handles(3);
for s = 1:3
    h(s) = plot(fAx, 10*log10(PSD(:,s) + 1e-12), 'Color', col(s,:), ...
                'LineWidth', 1.4); hold on;
end
grid on; box on; xlim([-1 1]); ylim([-60 5]);
xlabel('Frequency f / R_b'); ylabel('Normalised PSD (dB)');
legend(h, schemes(1:3,1).', 'Location', 'northeast');
title(sprintf('RRC-shaped signals, \\alpha = %.2f, same R_b', alphaPS));
print('-dpng', '-r300', 'figures/fig10_spectrum.png');

fid = fopen('results/pulse_shaping.csv', 'w');
fprintf(fid, 'scheme,B_theory_Rb,B99_occupied_Rb,eta_theory,eta_99pct,PAPR_symbol_dB,power_exceeded_0.1pct_dB,PAPR_waveform_dB\n');
for s = 1:3
    fprintf(fid, '%s,%.3f,%.3f,%.2f,%.2f,%.2f,%.2f,%.2f\n', schemes{s,1}, psTab(s,1), ...
            psTab(s,2), 1/psTab(s,1), 1/psTab(s,2), psTab(s,3), psTab(s,4), psTab(s,5));
end
fclose(fid);
type('results/pulse_shaping.csv');

vars = {'schemes', 'EbN0dB', 'SER', 'BER', 'NB', 'NE', 'req', 'Es', 'dmin', 'papr'};
if runSpeech
    vars = [vars, {'EbN0sp', 'SNRout', 'SNRmin', 'SNRmax', 'BERsp', 'BER1', 'EsSp', 'SNRq', 'thr', 'msbErrShare', 'nTrial'}];
end
vars = [vars, {'psTab', 'alphaPS'}];
save('results/results.mat', vars{:});
fprintf('Done in %.1f s. See folders figures/, results/ and audio/.\n', toc(tStart));
