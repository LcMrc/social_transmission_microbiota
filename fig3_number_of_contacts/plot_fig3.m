% plot_fig3.m
% Figure 3: within-host diversity (A) and between-host diversity between a
% host and the rest of its network (B) against the number of contacts of a
% host, on Barabasi-Albert networks, for four combinations of immigration
% and transmission. Reads results/degree_by_k_results.mat (written by
% simulate_fig3.m) and saves figures/fig3A.pdf and fig3B.pdf.
%
% q = 2 (inverse Simpson index, with analytical predictions) reproduces
% Figure 3; q = 0 or q = 1 gives Figure S2 (simulations only).

clear; close all;
here = fileparts(mfilename('fullpath'));
load(fullfile(here, 'results', 'degree_by_k_results.mat'));
outdir = fullfile(here, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

q  = 2;                                     % Hill order: 0, 1 or 2
fs = 20;                                    % font size
iq = find(qlist == q);
suffix = '';
if q ~= 2, suffix = sprintf('_q%d', q); end

% Colours: hue for immigration (red: theta_c = 10, blue: 1, green: 0.1),
% shade for transmission (dark: theta_lambda = 10, medium: 1, light: 0.1)
clr = {[153   0   0] / 255; [179  77  77] / 255; [205 153 153] / 255; ...
       [  0  76 153] / 255; [ 77 140 204] / 255; [153 204 255] / 255; ...
       [  0 153   0] / 255; [ 77 204  77] / 255; [153 255 153] / 255};

% Four combinations [theta_c theta_lambda] and their colours
combos = [1 0.1; 1 10; 0.1 1; 10 10];
cidx   = [6 4 8 1];
labels = arrayfun(@(i) sprintf('\\theta_c=%g, \\theta_\\lambda=%g', combos(i, 1), combos(i, 2)), ...
                  1 : 4, 'UniformOutput', false);

% Analytical predictions (q = 2 only)
kdeg = cell2mat(cellfun(@(A) sum(A, 1)', nets, 'UniformOutput', false));   % degrees of all hosts
kv   = min(kdeg) : max(arrayfun(@(i) max(res(i).k), 1 : numel(res)));      % degrees to predict
th   = cell(4, 2);
if q == 2
    for i = 1 : 4
        alpha_th = compute_alpha_degree(combos(i, 1), combos(i, 2), kdeg, H, S, Nstar, kv);
        [~, gm, am] = compute_gamma_degree(combos(i, 1), combos(i, 2), kdeg, H, S, Nstar, kv);
        th{i, 1} = alpha_th(3, :);                  % alpha
        th{i, 2} = gm(3, :) ./ am(3, :);            % beta between host and rest of network
    end
end

panels = {'A', 'B'};
ylabels = {'\alpha diversity', {'\beta between host and', 'metacommunity'}};

for f = 1 : 2

    figure(f);
    hold on

        % Reference lines
        if f == 1
            plot([0 max(kv) + 1], [S S], '--', 'LineWidth', 1.5, 'Color', 'k');
            text(mean(kv), S, 'S species', 'VerticalAlignment', 'bottom', ...
                 'HorizontalAlignment', 'center', 'FontSize', 0.6 * fs, 'FontName', 'Arial');
        else
            plot([0 max(kv) + 1], [2 2], '--', 'LineWidth', 1.5, 'Color', 'k');
            plot([0 max(kv) + 1], [1 1], '--', 'LineWidth', 1.5, 'Color', 'k');
            text(max(kv) + 1, 2, 'Sharing no species ', 'VerticalAlignment', 'bottom', ...
                 'HorizontalAlignment', 'right', 'FontSize', 0.6 * fs, 'FontName', 'Arial');
            text(max(kv) + 1, 1, 'Identical ', 'VerticalAlignment', 'bottom', ...
                 'HorizontalAlignment', 'right', 'FontSize', 0.6 * fs, 'FontName', 'Arial');
        end

        p = gobjects(4, 1);
        for i = 1 : 4
            ip = find(points(:, 1) == combos(i, 1) & points(:, 2) == combos(i, 2));
            x = res(ip).k;
            if f == 1
                y = res(ip).alpha_mean(:, iq);  e = res(ip).alpha_sem(:, iq);
            else
                y = res(ip).bmeta_mean(:, iq);  e = res(ip).bmeta_sem(:, iq);
            end
            col = clr{cidx(i)};
            p(i) = errorbar(x, y, e, 'Marker', 'o', 'LineStyle', 'None', 'Color', col, 'MarkerFaceColor', col);
            if q == 2
                plot(kv, th{i, f}, '-', 'LineWidth', 1.5, 'Color', col);
            end
        end

    hold off
    xlabel('Number of contacts, k', 'FontSize', fs, 'FontName', 'Arial');
    ylabel(ylabels{f}, 'FontSize', fs, 'FontName', 'Arial');
    set(gca, 'FontSize', fs, 'FontName', 'Arial');
    xlim([0 max(kv) + 1]);
    if f == 1
        ylim([0 S + 2]);
    else
        ylim([1 2.08]);
        legend(p, labels, 'Location', 'East');
    end

    exportgraphics(gcf, fullfile(outdir, ['fig3' panels{f} suffix '.pdf']), 'ContentType', 'vector');

end
