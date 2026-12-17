function [Es, dmin, grayOK, paprdB] = check_constellation(pts)
% CHECK_CONSTELLATION  Automatic checks of a labelled constellation.
%   Es     : average symbol energy (should be 1)
%   dmin   : minimum Euclidean distance between any two points
%   grayOK : true if every pair of nearest neighbours differs in one bit
%   paprdB : symbol-level peak-to-average power ratio max|s|^2/mean|s|^2

pts = pts(:);
M   = numel(pts);
k   = log2(M);
Es  = mean(abs(pts).^2);
paprdB = 10*log10(max(abs(pts).^2) / Es);

D = abs(pts - pts.');             % M x M distance matrix
D(1:M+1:end) = inf;               % ignore distance of a point to itself
dmin = min(D(:));

grayOK = true;
for a = 1:M
    nb = find(abs(D(a,:) - dmin) < 1e-9);      % nearest neighbours of a
    for b = nb
        nDiff = sum(dec2bin(bitxor(a-1, b-1), k) == '1');
        if nDiff ~= 1
            grayOK = false;
        end
    end
end
end
