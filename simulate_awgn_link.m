function [ser, ber, nBits, nBitErr] = simulate_awgn_link(pts, EbN0dB, minErr, maxBits, blockSym)
% SIMULATE_AWGN_LINK  Monte-Carlo SER/BER of a constellation over AWGN.
%   pts      : constellation (Es = 1), pts(L+1) has bit label L
%   EbN0dB   : vector of Eb/N0 values in dB (NaN = point skipped)
%   minErr   : stop a point once at least this many bit errors are counted
%   maxBits  : upper limit of simulated bits per point
%   blockSym : number of symbols sent per block (vectorised)
% Outputs per Eb/N0 point: SER, BER, number of bits sent and bit errors.

M  = numel(pts);
k  = log2(M);                     % bits per symbol
w  = 2.^(k-1:-1:0).';             % weights: k bits -> integer label
pts = pts(:).';                   % row vector for implicit expansion

ser = nan(size(EbN0dB));  ber = ser;
nBits = zeros(size(EbN0dB));  nBitErr = nBits;

for n = 1:numel(EbN0dB)
    if isnan(EbN0dB(n)), continue; end
    EbN0  = 10^(EbN0dB(n)/10);
    N0    = (1/k) / EbN0;         % Es = 1  ->  Eb = Es/k = 1/k
    sigma = sqrt(N0/2);           % noise std per real dimension

    bitErr = 0; symErr = 0; nb = 0; ns = 0;
    while bitErr < minErr && nb < maxBits
        % ---- transmitter: random bits -> integer labels -> symbols
        bits = randi([0 1], blockSym, k);
        lab  = bits * w;
        s    = pts(lab + 1).';

        % ---- channel: complex AWGN with variance N0/2 per dimension
        r = s + sigma*(randn(blockSym,1) + 1j*randn(blockSym,1));

        % ---- receiver: ML = minimum Euclidean distance decision
        [~, idx] = min(abs(r - pts).^2, [], 2);
        labHat   = idx - 1;
        bitsHat  = mod(floor(labHat ./ w.'), 2);   % Gray decoding to bits

        % ---- error counting
        bitErr = bitErr + sum(bits(:) ~= bitsHat(:));
        symErr = symErr + sum(lab ~= labHat);
        nb = nb + blockSym*k;
        ns = ns + blockSym;
    end
    ser(n) = symErr / ns;
    ber(n) = bitErr / nb;
    nBits(n) = nb;
    nBitErr(n) = bitErr;
end
end
