function h = plot_decision_regions(pts, type, R)
% PLOT_DECISION_REGIONS  Draw the ML (minimum-distance) decision boundaries.
%   For M-PSK the boundaries are rays from the origin half-way (in angle)
%   between neighbouring points. For square M-QAM they are vertical and
%   horizontal lines half-way between neighbouring amplitude levels.
%   R is the plotting half-width. h is one boundary line (for the legend).

M = numel(pts);
lineStyle = {'--', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8};
hold on;
switch lower(type)
    case 'psk'
        ang = sort(mod(angle(pts), 2*pi));
        for i = 1:M
            b = ang(i) + pi/M;                 % half-way to the next point
            h = plot([0 R*sqrt(2)*cos(b)], [0 R*sqrt(2)*sin(b)], lineStyle{:});
        end
    case 'qam'
        lev = unique(round(real(pts)*1e9)/1e9);  % distinct I levels
        mids = (lev(1:end-1) + lev(2:end)) / 2;
        for m = mids(:).'
            plot([m m], [-R R], lineStyle{:});   % I-axis boundaries
            h = plot([-R R], [m m], lineStyle{:});   % Q-axis boundaries
        end
end
end
