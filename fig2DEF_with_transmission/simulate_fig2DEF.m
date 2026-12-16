% simulate_fig2DEF.m
% Figure 2D-F: stationary diversity on the complete network, on a grid of
% immigration (theta_c = c/d) and transmission (theta_l = l(H-1)/d)
% relative to drift. Writes results/phase_diagram_results.mat, read by
% plot_fig2DEF.m.
%
% Uses parfor: runs in parallel with the Parallel Computing Toolbox,
% serially otherwise.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'));

%% Fixed parameters
d = 1;                            % time unit = mean microbial lifetime
b = 2;                            % division rate at low density
H = 10;                           % hosts
S = 25;                           % species in the environmental pool
Nstar = 200;                      % equilibrium load per host
K = Nstar / (1 - d / b);          % carrying capacity (= 400)
Nrep  = 8;                        % independent replicates per grid point
Nsamp = 20;                       % snapshots per replicate
qlist = [0 1 2];                  % Hill orders (richness, Shannon, Simpson)

%% Grid in dimensionless parameters
theta_c = 10.^(-2 : 0.5 : 2);     % immigration relative to drift
theta_l = 10.^(-2 : 0.5 : 2);     % transmission relative to drift
nc = numel(theta_c);
nl = numel(theta_l);
tau = Nstar / d;                  % drift time

% Burn-in: slowest relaxation, that of the whole population when transmission
% is strong; spacing between snapshots: relaxation of a single host
Tburn_of = @(tc) 5 * tau * H ./ (1 + H * tc);
dt_of    = @(tc) 0.5 * tau ./ (1 + tc);

%% Simulation
out = cell(nc * nl, 1);
parfor k = 1 : nc * nl

    [ic, il] = ind2sub([nc nl], k);
    c = theta_c(ic) * d;
    l = theta_l(il) * d / (H - 1);          % rate per contact and direction

    tlist = Tburn_of(theta_c(ic)) + (0 : Nsamp - 1) * dt_of(theta_c(ic));

    rng(k);                                 % independent, reproducible stream per grid point
    Nl = Assembly_complete(Nrep, b, d, c, l, K, H, S, tlist);

    D    = NaN(numel(qlist), 3, Nsamp, Nrep);   % Hill numbers [alpha beta gamma]
    Load = NaN(Nsamp, Nrep);
    for r = 1 : Nrep
        for s = 1 : Nsamp
            Ns = Nl(:, :, s, r);
            Load(s, r) = mean(sum(Ns, 1));
            for iq = 1 : numel(qlist)
                [a, bt, g] = hill_diversity(Ns, qlist(iq));
                D(iq, :, s, r) = [a bt g];
            end
        end
    end
    out{k} = struct('D', D, 'Load', Load);

end

%% Mean over snapshots and replicates; standard error across replicates
nq = numel(qlist);
Dmean = NaN(nq, 3, nc, nl);
Dsem  = NaN(nq, 3, nc, nl);
Lmean = NaN(nc, nl);
for k = 1 : nc * nl
    [ic, il] = ind2sub([nc nl], k);
    repmeans = reshape(mean(out{k}.D, 3), nq, 3, Nrep);
    Dmean(:, :, ic, il) = mean(repmeans, 3);
    Dsem(:, :, ic, il)  = std(repmeans, 0, 3) / sqrt(Nrep);
    Lmean(ic, il) = mean(out{k}.Load(:));
end

save(fullfile(here, 'results', 'phase_diagram_results.mat'), 'b', 'd', 'H', 'S', 'Nstar', 'K', ...
     'Nrep', 'Nsamp', 'qlist', 'theta_c', 'theta_l', 'Dmean', 'Dsem', 'Lmean');
