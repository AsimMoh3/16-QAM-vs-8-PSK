function pts = psk_constellation(M)
% PSK_CONSTELLATION  Gray-mapped M-PSK constellation with Es = 1.
%   pts = psk_constellation(M) returns an M-by-1 complex vector.
%   pts(L+1) is the point whose bit label (as an integer) is L, so that
%   neighbouring points on the circle differ in exactly one bit.
%
%   Point i (i = 0..M-1 around the circle) is s_i = exp(j(2*pi*i/M + phi0))
%   and carries the Gray label g(i) = i XOR (i >> 1).

% ---- input validation
if ~isscalar(M) || M < 2 || mod(log2(M), 1) ~= 0
    error('psk_constellation: M must be a power of 2 (M >= 2).');
end

if M == 4
    phi0 = pi/4;            % QPSK points at 45, 135, 225, 315 degrees
else
    phi0 = 0;               % 8-PSK / 16-PSK start at 0 degrees
end

pts = zeros(M, 1);
for i = 0:M-1                                  % position around the circle
    g = bitxor(i, bitshift(i, -1));            % Gray label of that position
    pts(g + 1) = exp(1j*(2*pi*i/M + phi0));    % unit radius -> Es = 1
end
end
