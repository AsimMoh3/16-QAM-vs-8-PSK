function pts = qam_constellation(M)
% QAM_CONSTELLATION  Gray-mapped square M-QAM constellation with Es = 1.
%   pts = qam_constellation(M) returns an M-by-1 complex vector.
%   The first log2(M)/2 bits of a label select the in-phase level and the
%   last log2(M)/2 bits select the quadrature level, each through a
%   Gray-coded sqrt(M)-level PAM. pts(L+1) is the point with bit label L.
%
%   The integer grid (levels +-1, +-3, ...) has average energy 2(M-1)/3,
%   so every point is divided by sqrt(2(M-1)/3) to give Es = 1.

% ---- input validation: square QAM needs M = 4, 16, 64, ...
if ~isscalar(M) || M < 4 || mod(log2(M), 2) ~= 0
    error('qam_constellation: M must be an even power of 2 (4, 16, 64, ...).');
end

L    = sqrt(M);                   % levels per axis (4 for 16-QAM)
kAx  = log2(L);                   % bits per axis
lev  = -(L-1):2:(L-1);            % PAM levels, e.g. -3 -1 1 3

pam = zeros(L, 1);                % Gray PAM: pam(g+1) = level with label g
for i = 0:L-1
    g = bitxor(i, bitshift(i, -1));
    pam(g + 1) = lev(i + 1);
end

pts = zeros(M, 1);
for lab = 0:M-1
    bI = bitshift(lab, -kAx);         % upper bits -> I axis
    bQ = bitand(lab, L - 1);          % lower bits -> Q axis
    pts(lab + 1) = pam(bI + 1) + 1j*pam(bQ + 1);
end

pts = pts / sqrt(2*(M - 1)/3);        % normalise to Es = 1
end
