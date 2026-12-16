% plot_fig2ABC.m
% Figure 2A-C: alpha, beta and gamma diversity (inverse Simpson index)
% against immigration relative to drift, without transmission.
% Reads results/no_transmission_results.mat (written by simulate_fig2ABC.m)
% and saves figures/fig2A.pdf, fig2B.pdf and fig2C.pdf.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'));
load(fullfile(here, 'results', 'no_transmission_results.mat'));
outdir = fullfile(here, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Colours: red (alpha), blue (beta), green (gamma)
clr = {[153 0 0] / 255, [0 76 153] / 255, [0 153 0] / 255};
fs  = 20;                                   % font size
iq  = find(qlist == 2);                     % inverse Simpson index

% Analytical predictions (main text Eq 3)
tc_fine = 10.^linspace(log10(min(theta_c)), log10(max(theta_c)), 200);
[alpha_th, beta_th, gamma_th] = theory_complete(tc_fine, 0, H, S);
low = 1 / (1 / H + (H - 1) / (H * S));      % low-immigration limit of beta and gamma (Eq 4)

% Per panel: [value at low immigration, value at high immigration], top of the axis
panels = struct( ...
    'name',  {'A', 'B', 'C'}, ...
    'comp',  {1, 2, 3}, ...                 % 1 = alpha, 2 = beta, 3 = gamma
    'ylab',  {'\alpha diversity', '\beta diversity', '\gamma diversity'}, ...
    'lims',  {[1 S], [H 1], [1 S]}, ...
    'labs',  {{'One species', 'S species'}, {'H hosts', 'One host'}, {'One species', 'S species'}}, ...
    'ytop',  {S, H, S}, ...
    'legloc',{'NorthWest', 'NorthEast', 'NorthWest'});
theory = {alpha_th, beta_th, gamma_th};
xl = [1e-2 1e2];

for p = 1 : 3

    P = panels(p);
    col = clr{p};
    figure(p);
    hold on

        % Reference lines: theta_c = 1, limiting values, low-immigration limit
        plot([1 1], [0 P.ytop], '--', 'LineWidth', 1.5, 'Color', 'k');
        plot([xl(1) 1], P.lims(1) * [1 1], ':', 'LineWidth', 1.5, 'Color', 'k');
        plot([1 xl(2)], P.lims(2) * [1 1], ':', 'LineWidth', 1.5, 'Color', 'k');
        va = {'bottom', 'top'};             % labels stay inside the axes
        text(1.5e-2, P.lims(1), P.labs{1}, 'VerticalAlignment', va{1 + (P.lims(1) == P.ytop)}, ...
             'FontSize', 0.6 * fs, 'FontName', 'Arial');
        text(3e1, P.lims(2), P.labs{2}, 'VerticalAlignment', va{1 + (P.lims(2) == P.ytop)}, ...
             'HorizontalAlignment', 'center', 'FontSize', 0.6 * fs, 'FontName', 'Arial');
        if P.comp > 1
            plot([xl(1) 1], low * [1 1], ':', 'LineWidth', 1.5, 'Color', col);
            text(1.5e-2, low, '[1/H+(H-1)/(HS)]^{-1}', 'VerticalAlignment', 'bottom', ...
                 'FontSize', 0.6 * fs, 'FontName', 'Arial');
        end

        % Simulations and theory
        ps = errorbar(theta_c, squeeze(Dmean(iq, P.comp, :)), squeeze(Dsem(iq, P.comp, :)), ...
                      'Marker', 'o', 'LineStyle', 'None', 'Color', col, 'MarkerFaceColor', col);
        pt = plot(tc_fine, theory{p}, '-', 'LineWidth', 1.5, 'Color', col);

    hold off
    xlabel('Immigration relative to drift, \theta_c', 'FontSize', fs, 'FontName', 'Arial');
    ylabel(P.ylab, 'FontSize', fs, 'FontName', 'Arial');
    legend([ps pt], {'Simulation', 'Theory'}, 'Location', P.legloc);
    set(gca, 'FontSize', fs, 'FontName', 'Arial', 'XScale', 'log');
    xlim(xl);
    xticks(10.^(-2 : 2));
    ylim([0 P.ytop]);

    exportgraphics(gcf, fullfile(outdir, ['fig2' P.name '.pdf']), 'ContentType', 'vector');

end
