function draw_block_diagram(fileName)
% DRAW_BLOCK_DIAGRAM  Figure 2: block diagrams of the simulated link (a)
% and of the speech test (b). Drawn with basic plotting commands only.

fn = 'Times New Roman';                  % font used in the diagram
figure('Position', [100 100 1150 560], 'Color', 'w');
axes('Position', [0 0 1 1]); hold on; axis off;
axis([0 11.5 0.3 5.8]);

W = 2.1; H = 0.8;                        % box width and height
x = [1.3 3.95 6.6 9.25];                 % box centres, rows 1 and 2
yA = 5.3; yB = 4.0; yC = 2.7; yS = 0.85; % row heights

% ---- (a) simulated M-ary link
box(x(1), yA, {'Random bits', '(randi, k = log_2M)'});
box(x(2), yA, {'Gray mapping', 'k bits \rightarrow label'});
box(x(3), yA, {'PSK / QAM mapper', 'E_s = 1'});
box(x(4), yA, {'AWGN channel', '\sigma^2 = N_0/2 per dim.'});
box(x(3), yB, {'ML detector', 'min |r - s_i|^2'});
box(x(2), yB, {'Gray decoding', 'label \rightarrow bits'});
box(x(1), yB, {'Error counting', 'bits and symbols'});
box(x(1), yC, {'SER / BER', '(\geq 100 errors)'});
box(x(2), yC, {'Comparison', 'with theory'});
for i = 1:3, arrow(x(i)+W/2, yA, x(i+1)-W/2, yA); end
plot([x(4) x(4)], [yA-H/2 yB], 'k', 'LineWidth', 1.2);
arrow(x(4), yB, x(3)+W/2, yB);
text(x(4)+0.12, (yA+yB)/2 - 0.05, 'r = s + n', 'FontAngle', 'italic', 'FontSize', 14, 'FontName', fn);
arrow(x(3)-W/2, yB, x(2)+W/2, yB);
arrow(x(2)-W/2, yB, x(1)+W/2, yB);
arrow(x(1), yB-H/2, x(1), yC+H/2);
arrow(x(1)+W/2, yC, x(2)-W/2, yC);
text(x(4), yC, '(a) Simulated M-ary link', 'HorizontalAlignment', 'center', ...
     'FontWeight', 'bold', 'FontSize', 15, 'FontName', fn);

% ---- (b) speech test
xs = [1.05 3.3 5.75 8.2 10.45];  ws = [1.8 2.2 2.3 2.2 1.8];
lbl = {{'speech.wav', '8 kHz'}, {'8-bit PCM encoder', '(64 kbit/s)'}, ...
       {'M-ary AWGN link', '(as in part a)'}, {'PCM decoder', 'bits \rightarrow samples'}, ...
       {'Recovered', 'speech, SNR_{out}'}};
for i = 1:5, box(xs(i), yS, lbl{i}, ws(i)); end
for i = 1:4, arrow(xs(i)+ws(i)/2, yS, xs(i+1)-ws(i+1)/2, yS); end
text(0.2, yS + 0.7, '(b) Speech test', 'FontWeight', 'bold', 'FontSize', 15, 'FontName', fn);

print('-dpng', '-r300', fileName);

    function box(xc, yc, str, w)
        if nargin < 4, w = W; end
        rectangle('Position', [xc-w/2, yc-H/2, w, H], 'LineWidth', 1.2, ...
                  'EdgeColor', 'k', 'FaceColor', 'w');
        text(xc, yc, str, 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'middle', 'FontSize', 14, 'FontName', fn);
    end
    function arrow(x1, y1, x2, y2)
        plot([x1 x2], [y1 y2], 'k', 'LineWidth', 1.2);
        L = 0.15; a = atan2(y2-y1, x2-x1);          % arrow head
        patch(x2 - L*[0 cos(a-0.4) cos(a+0.4)], y2 - L*[0 sin(a-0.4) sin(a+0.4)], 'k');
    end
end
