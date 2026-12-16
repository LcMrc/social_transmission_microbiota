% simulate_fig2ABC.m
% Figure 2A-C: stationary diversity on the complete network WITHOUT
% transmission, against immigration relative to drift, theta_c = c/d.
% Writes results/no_transmission_results.mat, read by plot_fig2ABC.m.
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
Nrep  = 8;                        % independent replicates per value
Nsamp = 20;                       % snapshots per replicate
qlist = [0 1 2];                  % Hill orders (richness, Shannon, Simpson)

%% Sweep: theta_c only; no transmission
theta_c = 10.^(-2.5 : 0.25 : 2.5);
nc = numel(theta_c);
l = 0;                            % no transmission
tau = Nstar / d;                  % drift time

% Without transmission each host relaxes on its own, at rate ~ (1 + theta_c) / tau
Tburn_of = @(tc) 5 * tau ./ (1 + tc);     % burn-in
dt_of    = @(tc) 0.5 * tau ./ (1 + tc);   % spacing between snapshots

%% Simulation
out = cell(nc, 1);
parfor ic = 1 : nc

    c = theta_c(ic) * d;
    tlist = Tburn_of(theta_c(ic)) + (0 : Nsamp - 1) * dt_of(theta_c(ic));

    rng(ic);                      % independent, reproducible stream per value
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
    out{ic} = struct('D', D, 'Load', Load);

end

%% Mean over snapshots and replicates; standard error across replicates
nq = numel(qlist);
Dmean = NaN(nq, 3, nc);  Dsem = NaN(nq, 3, nc);
Lmean = NaN(1, nc);
for ic = 1 : nc
    o = out{ic};
    repD = reshape(mean(o.D, 3), nq, 3, Nrep);
    Dmean(:, :, ic) = mean(repD, 3);
    Dsem(:, :, ic)  = std(repD, 0, 3) / sqrt(Nrep);
    Lmean(ic) = mean(o.Load(:)) / Nstar;
end

save(fullfile(here, 'results', 'no_transmission_results.mat'), 'b', 'd', 'H', 'S', ...
     'Nstar', 'K', 'Nrep', 'Nsamp', 'qlist', 'theta_c', 'Dmean', 'Dsem', 'Lmean');
