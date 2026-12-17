function [bitsHat, EsMeas] = awgn_link_bits(bits, pts, EbN0dB)
% AWGN_LINK_BITS  Send a given bit stream through the M-ary AWGN link.
%   bits    : column vector of 0/1 (length must be a multiple of log2(M))
%   pts     : constellation (Es = 1), pts(L+1) has bit label L
%   EbN0dB  : Eb/N0 in dB. The noise is scaled to the energy of the symbols
%             actually sent, so Eb/N0 is exact even for non-uniform data
%   bitsHat : detected bits (same size as bits)
%   EsMeas  : average energy of the symbols actually sent. For non-uniform
%             data (e.g. PCM speech) this can differ from the nominal 1.
% Same transmitter, channel and receiver as simulate_awgn_link.m.

M = numel(pts);  k = log2(M);
if mod(numel(bits), k) ~= 0
    error('awgn_link_bits: number of bits must be a multiple of log2(M).');
end
w   = 2.^(k-1:-1:0).';
pts = pts(:).';

B   = reshape(bits, k, []).';              % one row of k bits per symbol
lab = B * w;                               % bits -> label
s   = pts(lab + 1).';                      % label -> symbol
EsMeas = mean(abs(s).^2);

N0    = (EsMeas/k) / 10^(EbN0dB/10);       % Eb = measured Es / k
sigma = sqrt(N0/2);
r = s + sigma*(randn(size(s)) + 1j*randn(size(s)));

labHat = zeros(size(lab));                 % ML detection in blocks
blk = 1e5;
for i = 1:blk:numel(r)
    j = min(i + blk - 1, numel(r));
    [~, idx] = min(abs(r(i:j) - pts).^2, [], 2);
    labHat(i:j) = idx - 1;
end
Bh = mod(floor(labHat ./ w.'), 2);         % label -> bits
bitsHat = reshape(Bh.', [], 1);
end
