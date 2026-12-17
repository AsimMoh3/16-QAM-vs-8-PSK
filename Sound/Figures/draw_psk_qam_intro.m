function draw_psk_qam_intro(fileName)
% DRAW_PSK_QAM_INTRO  Figure 1: the idea of M-PSK and square M-QAM.
%   (a) 8-PSK: all points on one circle of radius sqrt(Es); neighbours are
%       2*pi/M apart, so d_min = 2*sqrt(Es)*sin(pi/M).
%   (b) 16-QAM: points on a square grid (levels +-1, +-3 before scaling);
%       neighbours are 2 apart before scaling, so d_min = sqrt(6Es/(M-1)).
% Both constellations have average symbol energy Es = 1.

colPSK = [0.85 0.33 0.10];  colQAM = [0.20 0.60 0.20];
figure('Position', [100 100 1000 540], 'Color', 'w');

% ---------------- (a) 8-PSK
axes('Position', [0.08 0.27 0.38 0.63]); hold on;
M = 8;  t = linspace(0, 2*pi, 300);
plot(cos(t), sin(t), ':', 'Color', [0.55 0.55 0.55]);          % circle
plot([-1.35 1.35], [0 0], 'k-', 'LineWidth', 0.5);              % axes
plot([0 0], [-1.35 1.35], 'k-', 'LineWidth', 0.5);
p = exp(1j*2*pi*(0:M-1)/M);
h1 = plot(real(p), imag(p), 'o', 'MarkerSize', 9, 'MarkerFaceColor', colPSK, 'MarkerEdgeColor', colPSK);
h2 = plot([0 real(p(2))], [0 imag(p(2))], 'k-', 'LineWidth', 1.2);   % radius
a = linspace(0, 2*pi/M, 30);                                    % angle arc
plot(0.35*cos(a), 0.35*sin(a), 'k-', 'LineWidth', 1);
text(0.42, 0.16, '2\pi/M', 'FontSize', 14);
text(0.17, 0.57, '\surdE_s', 'FontSize', 14);
h3 = plot(real(p(1:2)), imag(p(1:2)), '-', 'Color', [0 0.45 0.74], 'LineWidth', 2.2);  % d_min chord
text(1.02, 0.42, 'd_{min}', 'FontSize', 14, 'Color', [0 0.45 0.74]);
axis equal; box on; xlim([-1.4 1.4]); ylim([-1.4 1.4]);
xlabel('In-phase (normalised)'); ylabel('Quadrature (normalised)');
title('(a) 8-PSK: one circle, phase only', 'FontSize', 14);
lg = legend([h1 h2 h3], {'Symbol point', 'Radius \surdE_s', 'd_{min}'}, ...
       'Orientation', 'horizontal', 'FontSize', 12);
set(lg, 'Position', [0.06 0.03 0.42 0.07]);       % below the axis label

% ---------------- (b) 16-QAM
axes('Position', [0.57 0.27 0.38 0.63]); hold on;
M = 16;  lev = [-3 -1 1 3] / sqrt(2*(M-1)/3);
[I, Q] = meshgrid(lev, lev);
plot([-1.35 1.35], [0 0], 'k-', 'LineWidth', 0.5);
plot([0 0], [-1.35 1.35], 'k-', 'LineWidth', 0.5);
g1 = plot(I(:), Q(:), 'o', 'MarkerSize', 9, 'MarkerFaceColor', colQAM, 'MarkerEdgeColor', colQAM);
g2 = plot([lev(3) lev(4)], [lev(4) lev(4)] + 0.12, '-', 'Color', [0 0.45 0.74], 'LineWidth', 2.2);
text(mean(lev(3:4)), lev(4) + 0.27, 'd_{min}', 'FontSize', 14, 'Color', [0 0.45 0.74], ...
     'HorizontalAlignment', 'center');
g3 = plot([0 lev(4)], [0 lev(4)], 'k-', 'LineWidth', 1.2);       % peak amplitude
text(0.52, 0.16, 'peak', 'FontSize', 14);
axis equal; box on; xlim([-1.4 1.4]); ylim([-1.4 1.4]);
xlabel('In-phase (normalised)'); ylabel('Quadrature (normalised)');
title('(b) 16-QAM: square grid, amplitude and phase', 'FontSize', 14);
lg = legend([g1 g2 g3], {'Symbol point', 'd_{min}', 'Peak amplitude'}, ...
       'Orientation', 'horizontal', 'FontSize', 12);
set(lg, 'Position', [0.55 0.03 0.42 0.07]);

print('-dpng', '-r300', fileName);
end
