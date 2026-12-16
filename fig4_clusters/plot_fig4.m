% plot_fig4.m
% Figure 4: between-host diversity of pairs of hosts in the same cluster and
% in different clusters, against transmission relative to drift, at low (A),
% intermediate (B) and high (C) immigration relative to drift.
% Reads results/cluster_by_pairs_results.mat (written by simulate_fig4.m)
% and saves figures/fig4A.pdf, fig4B.pdf and fig4C.pdf.
%
% q = 2 (inverse Simpson index, with analytical predictions) reproduces
% Figure 4; q = 0 or q = 1 gives Figure S3 (simulations only).

clear; close all;
here = fileparts(mfilename('fullpath'));
load(fullfile(here, 'results', 'cluster_by_pairs_results.mat'));
outdir = fullfile(here, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

q  = 2;                                     % Hill order: 0, 1 or 2
fs = 20;                                    % font size
iq = find(qlist == q);
suffix = '';
if q ~= 2, suffix = sprintf('_q%d', q); end

% Panels A, B, C: low, intermediate and high immigration (green, blue, red)
tc_values = [0.1 1 10];
clr = {[0 153 0] / 255, [0 76 153] / 255, [153 0 0] / 255};
names = {'A', 'B', 'C'};
tl_values = [0.1 1 10];
tl_fine   = 10.^linspace(-1, 1, 30);
xl = [0.08 12];

for ic = 1 : 3

    col = clr{ic};

    % Analytical predictions (q = 2 only)
    if q == 2
        bw_th = NaN(size(tl_fine));
        bb_th = NaN(size(tl_fine));
        for t = 1 : numel(tl_fine)
            [a, gw, gb] = compute_gamma_cluster(tc_values(ic), tl_fine(t), nclust, csize, k_in, k_out, S, Nstar);
            bw_th(t) = gw(3) / a(3);
            bb_th(t) = gb(3) / a(3);
        end
    end

    % Simulations
    yw = NaN(1, 3); ew = yw; yb = yw; eb = yw;
    for il = 1 : 3
        ip = find(points(:, 1) == tc_values(ic) & points(:, 2) == tl_values(il));
        yw(il) = res(ip).within_mean(iq);   ew(il) = res(ip).within_sem(iq);
        yb(il) = res(ip).between_mean(iq);  eb(il) = res(ip).between_sem(iq);
    end

    figure(ic);
    hold on

        % Reference lines: theta_lambda = 1, identical hosts, hosts sharing no species
        plot([1 1], [1 2], '--', 'LineWidth', 1.5, 'Color', 'k');
        plot(xl, [2 2], '--', 'LineWidth', 1.5, 'Color', 'k');
        plot(xl, [1 1], '--', 'LineWidth', 1.5, 'Color', 'k');
        text(1, 2, 'Two hosts sharing no species', 'VerticalAlignment', 'bottom', ...
             'HorizontalAlignment', 'center', 'FontSize', 0.6 * fs, 'FontName', 'Arial');
        text(xl(2), 1, 'Two identical hosts ', 'VerticalAlignment', 'bottom', ...
             'HorizontalAlignment', 'right', 'FontSize', 0.6 * fs, 'FontName', 'Arial');

        pw = errorbar(tl_values, yw, ew, 'Marker', 'o', 'LineStyle', 'None', 'Color', col, 'MarkerFaceColor', col);
        pb = errorbar(tl_values, yb, eb, 'Marker', 'o', 'LineStyle', 'None', 'Color', col, 'MarkerFaceColor', 'w');
        if q == 2
            plot(tl_fine, bw_th, '-',  'LineWidth', 1.5, 'Color', col);
            plot(tl_fine, bb_th, '--', 'LineWidth', 1.5, 'Color', col);
        end

    hold off
    xlabel('Transmission relative to drift, \theta_\lambda', 'FontSize', fs, 'FontName', 'Arial');
    ylabel('\beta between pairs of hosts', 'FontSize', fs, 'FontName', 'Arial');
    title(sprintf('\\theta_c = %g', tc_values(ic)), 'FontSize', fs, 'FontName', 'Arial');
    legend([pw pb], {'same cluster', 'different clusters'}, 'Location', 'SouthWest');
    set(gca, 'FontSize', fs, 'FontName', 'Arial', 'XScale', 'log');
    xlim(xl);
    xticks([0.1 1 10]);
    ylim([1 2.12]);

    exportgraphics(gcf, fullfile(outdir, ['fig4' names{ic} suffix '.pdf']), 'ContentType', 'vector');

end
