function h = rrc_filter(alpha, span, sps)
% RRC_FILTER  Root-raised-cosine pulse (base MATLAB only).
%   alpha : roll-off factor (0 < alpha <= 1)
%   span  : filter length in symbols (even)
%   sps   : samples per symbol
%   h     : column vector, normalised to unit energy
t = (-span*sps/2 : span*sps/2).' / sps;       % time in symbol periods
h = zeros(size(t));
for i = 1:numel(t)
    ti = t(i);
    if abs(ti) < 1e-12                          % t = 0
        h(i) = 1 - alpha + 4*alpha/pi;
    elseif abs(abs(ti) - 1/(4*alpha)) < 1e-9    % t = +-Ts/(4 alpha)
        h(i) = alpha/sqrt(2) * ((1 + 2/pi)*sin(pi/(4*alpha)) + ...
               (1 - 2/pi)*cos(pi/(4*alpha)));
    else
        h(i) = (sin(pi*ti*(1 - alpha)) + 4*alpha*ti.*cos(pi*ti*(1 + alpha))) ./ ...
               (pi*ti.*(1 - (4*alpha*ti).^2));
    end
end
h = h / sqrt(sum(h.^2));
end
