% plot_fig2DEF.m
% Figure 2D-F: heatmaps of alpha, beta and gamma diversity against
% transmission (theta_lambda) and immigration (theta_c) relative to drift.
% Reads results/phase_diagram_results.mat (written by simulate_fig2DEF.m)
% and saves figures/fig2D.pdf, fig2E.pdf and fig2F.pdf.
%
% q = 2 (inverse Simpson index) reproduces Figure 2D-F; q = 0 (richness)
% and q = 1 (exponential of Shannon entropy) give Figure S1.

clear; close all;
here = fileparts(mfilename('fullpath'));
load(fullfile(here, 'results', 'phase_diagram_results.mat'));
outdir = fullfile(here, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

q  = 2;                                     % Hill order: 0, 1 or 2
fs = 20;                                    % font size
iq = find(qlist == q);
suffix = '';
if q ~= 2, suffix = sprintf('_q%d', q); end

names = {'D', 'E', 'F'};
titles = {'\alpha diversity', '\beta diversity', '\gamma diversity'};
climits = {[1 S], [1 H], [1 S]};

for j = 1 : 3

    figure(j);
    imagesc(log10(theta_l), log10(theta_c), squeeze(Dmean(iq, j, :, :)));
    set(gca, 'YDir', 'normal', 'FontName', 'Arial', 'FontSize', fs);
    colormap(parula);
    clim(climits{j});
    colorbar;
    axis square;
    xlabel('log_{10} \theta_\lambda', 'FontName', 'Arial', 'FontSize', fs);
    ylabel('log_{10} \theta_c', 'FontName', 'Arial', 'FontSize', fs);
    title(titles{j}, 'FontName', 'Arial', 'FontSize', fs);

    % White lines: theta_lambda = 1 and theta_c = 1
    hold on
    plot([0 0], [min(log10(theta_c)) max(log10(theta_c))], 'w-', 'LineWidth', 5);
    plot([min(log10(theta_l)) max(log10(theta_l))], [0 0], 'w-', 'LineWidth', 5);
    hold off

    exportgraphics(gcf, fullfile(outdir, ['fig2' names{j} suffix '.pdf']), 'ContentType', 'vector');

end
