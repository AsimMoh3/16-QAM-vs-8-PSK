function x = ebn0_at_ber(EbN0dB, ber, target)
% EBN0_AT_BER  Eb/N0 (dB) where a BER curve crosses a target value.
%   Linear interpolation of log10(BER) between the two points around
%   the target. Returns NaN if the curve does not reach the target.

ok = ~isnan(ber) & ber > 0;
e  = EbN0dB(ok);  b = log10(ber(ok));  t = log10(target);
x  = NaN;
for i = 1:numel(b)-1
    if b(i) >= t && b(i+1) < t
        x = e(i) + (t - b(i)) * (e(i+1) - e(i)) / (b(i+1) - b(i));
        return;
    end
end
end
