% simulate_fig4.m (formerly cluster_by_pairs.m)
% Figure 4. Writes results/cluster_by_pairs_results.mat, read by plot_fig4.m.
%
% Similarity of hosts within and between clusters on clustered networks,
% at nine (theta_c, theta_l) combinations. For every pair of hosts and every
% Hill order q: beta_q of the pair (two-host partition, 1 = identical, 2 = no
% shared species), averaged over snapshots, then over pairs in the same cluster
% and over pairs in different clusters.
% Uses the functions in ../common. Uses parfor: runs in parallel with the
% Parallel Computing Toolbox, serially otherwise.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'));

%% Parameters
d = 1;
b = 2;
nclust = 5;                       % clusters
csize  = 10;                      % hosts per cluster
k_in   = 9;                       % contacts within the cluster
k_out  = 1;                       % contacts outside the cluster
H = nclust * csize;
S = 25;
Nstar = 100;
K = Nstar / (1 - d / b);
tau = Nstar / d;
qlist = [0 1 2];

Nnet    = 20;                     % network realizations, one simulation each
Nsamp   = 20;                     % snapshots per simulation
burn    = 8;                      % burn-in, in slowest relaxation times
spacing = 0.5;                    % snapshot spacing, in slowest relaxation times

% Parameter combinations [theta_c theta_l]
points = [10 0.1; 10 1; 10 10;
           1 0.1;  1 1;  1 10;
         0.1 0.1; 0.1 1; 0.1 10];
np = size(points, 1);

%% Networks: the same realizations at every combination
rng(1);
nets = cell(Nnet, 1);
clus = cell(Nnet, 1);
for r = 1 : Nnet
    [nets{r}, clus{r}] = planted_partition_graph(nclust, csize, k_in, k_out);
end

%% Burn-in from the theory, and work estimate
njobs = np * Nnet;
Trelax = zeros(njobs, 1);
work   = zeros(njobs, 1);
for j = 1 : njobs
    [ip, r] = ind2sub([np Nnet], j);
    A = nets{r};
    tc = points(ip, 1); tl = points(ip, 2);
    [~, ~, ~, ~, ~, mu] = theory_network(tc, tl * H / sum(A(:)), A, S);
    Trelax(j) = tau / mu;
    work(j) = (burn + spacing * Nsamp) * Trelax(j) * H * (2 * d * Nstar + (tc + tl) * d);
end
fprintf('Approximately %.2g events in total. Time a pilot run before launching.\n', sum(work));

%% Simulation
% Progress messages need the Parallel Computing Toolbox; without it, parfor
% runs serially and no progress is printed.
if license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'))
    dq = parallel.pool.DataQueue;
    afterEach(dq, @(j) progress_update(j, work));
    progress_update(0, work);
else
    dq = [];
end

nq = numel(qlist);
out = cell(njobs, 1);
parfor j = 1 : njobs

    [ip, r] = ind2sub([np Nnet], j);
    rng(j);

    A  = nets{r};
    cl = clus{r};
    tc = points(ip, 1);
    tl = points(ip, 2);
    c  = tc * d;
    l  = tl * d * H / sum(A(:));

    tlist = burn * Trelax(j) + (0 : Nsamp - 1) * spacing * Trelax(j);
    Nl = Assembly_network(1, b, d, c, l, K, A, S, tlist);

    B = zeros(H, H, nq);                         % pairwise beta, summed over snapshots
    for s = 1 : Nsamp
        B = B + pair_beta(Nl(:, :, s, 1));
    end
    B = B / Nsamp;

    same  = (cl == cl') & ~eye(H);
    diffc = cl ~= cl';
    within  = zeros(1, nq);
    between = zeros(1, nq);
    for iq = 1 : nq
        Bq = B(:, :, iq);
        within(iq)  = mean(Bq(same));
        between(iq) = mean(Bq(diffc));
    end

    out{j} = struct('B', B, 'within', within, 'between', between);
    if ~isempty(dq), send(dq, j); end

end

%% Mean and standard error across networks
res = struct([]);
for ip = 1 : np
    W = zeros(Nnet, nq);  Bt = zeros(Nnet, nq);
    for r = 1 : Nnet
        o = out{sub2ind([np Nnet], ip, r)};
        W(r, :)  = o.within;
        Bt(r, :) = o.between;
    end
    res(ip).within_mean  = mean(W, 1);   res(ip).within_sem  = std(W, 0, 1) / sqrt(Nnet);
    res(ip).between_mean = mean(Bt, 1);  res(ip).between_sem = std(Bt, 0, 1) / sqrt(Nnet);
    res(ip).diff_mean    = mean(Bt - W, 1);
    res(ip).diff_sem     = std(Bt - W, 0, 1) / sqrt(Nnet);
end

save(fullfile(here, 'results', 'cluster_by_pairs_results.mat'), 'd', 'b', 'nclust', 'csize', 'k_in', 'k_out', 'H', 'S', ...
     'Nstar', 'K', 'qlist', 'Nnet', 'Nsamp', 'points', 'nets', 'clus', 'out', 'res');

%% Local functions
function B = pair_beta(Ns)
% Two-host beta of every pair of hosts, for q = 0, 1, 2 (H x H x 3).
% Equal weights: alpha is the mean over the two hosts as in Jost (2007),
% gamma is computed from the average of their relative abundances.
    H = size(Ns, 2);
    P = Ns ./ sum(Ns, 1);
    pres = double(P > 0);
    R  = sum(pres, 1);                                   % richness of each host
    Sh = -sum(P .* log(P + (P == 0)), 1);                % Shannon entropy of each host
    D  = sum(P .^ 2, 1);                                 % Simpson concentration of each host

    B = zeros(H, H, 3);
    % q = 0: union of the two species sets
    union = R' + R - pres' * pres;
    B(:, :, 1) = union ./ ((R' + R) / 2);
    % q = 1
    G1 = zeros(H);
    for i = 1 : H
        U = (P(:, i) + P) / 2;
        G1(i, :) = -sum(U .* log(U + (U == 0)), 1);
    end
    B(:, :, 2) = exp(G1) ./ exp((Sh' + Sh) / 2);
    % q = 2
    pooled = (D' + D + 2 * (P' * P)) / 4;
    B(:, :, 3) = (1 ./ pooled) ./ (1 ./ ((D' + D) / 2));
end

function progress_update(j, work)
    persistent ndone wdone t0
    if j == 0
        ndone = 0; wdone = 0; t0 = tic;
        return
    end
    ndone = ndone + 1;
    wdone = wdone + work(j);
    elapsed = toc(t0);
    frac = wdone / sum(work);
    fprintf('%d/%d jobs done (%.0f%% of work). Elapsed %.1f min, ~%.1f min left.\n', ...
            ndone, numel(work), 100 * frac, elapsed / 60, elapsed * (1 - frac) / frac / 60);
end