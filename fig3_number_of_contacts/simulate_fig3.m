% simulate_fig3.m (formerly degree_by_k.m)
% Figure 3. Writes results/degree_by_k_results.mat, read by plot_fig3.m.
%
% Effect of degree on diversity on Barabasi-Albert networks, at nine
% (theta_c, theta_l) combinations. For every host and every Hill order q:
%   alpha_q of the host
%   beta_q between the host and the rest of its network (two-host partition, 1 to 2)
% and for every pair of hosts with the same degree in the same network:
%   beta_q between the two hosts (two-host partition, 1 to 2)
% Hosts and pairs are pooled across networks by exact degree value.
% Uses the functions in ../common. Uses parfor: runs in parallel with the
% Parallel Computing Toolbox, serially otherwise.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'));

%% Parameters
d = 1;
b = 2;
H = 50;                           % hosts per network
m = 2;                            % Barabasi-Albert: links per new host
S = 25;                           % species in the environmental pool
Nstar = 100;                      % equilibrium load per host
K = Nstar / (1 - d / b);          % = 200
tau = Nstar / d;                  % takeover time
qlist = [0 1 2];

Nnet    = 20;                     % network realizations, one simulation each
Nsamp   = 20;                     % snapshots per simulation
burn    = 8;                      % burn-in, in slowest relaxation times
spacing = 0.5;                    % snapshot spacing, in slowest relaxation times
minN    = 5;                      % minimum number of hosts (or pairs) per plotted degree

% Parameter combinations [theta_c theta_l]
points = [10 0.1; 10 1; 10 10;
           1 0.1;  1 1;  1 10;
         0.1 0.1; 0.1 1; 0.1 10];
np = size(points, 1);

%% Networks: the same realizations at every combination
rng(1);
nets = cell(Nnet, 1);
for r = 1 : Nnet
    nets{r} = barabasi_albert_graph(H, m);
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
    k  = sum(A, 1)';
    tc = points(ip, 1);
    tl = points(ip, 2);
    c  = tc * d;
    l  = tl * d * H / sum(A(:));

    tlist = burn * Trelax(j) + (0 : Nsamp - 1) * spacing * Trelax(j);
    Nl = Assembly_network(1, b, d, c, l, K, A, S, tlist);

    % Pairs of hosts with the same degree
    [pi_, pj_] = find(triu(k == k', 1));
    npair = numel(pi_);

    alpha = zeros(H, nq);         % per host, summed over snapshots
    bmeta = zeros(H, nq);
    bpair = zeros(npair, nq);
    for s = 1 : Nsamp
        Ns = Nl(:, :, s, 1);
        P  = Ns ./ sum(Ns, 1);                    % relative abundances
        for iq = 1 : nq
            q = qlist(iq);
            for h = 1 : H
                alpha(h, iq) = alpha(h, iq) + hill_diversity(Ns(:, h), q);
                rest = mean(P(:, [1 : h - 1, h + 1 : H]), 2);   % rest of the network
                [~, bt] = hill_diversity([P(:, h) rest], q);
                bmeta(h, iq) = bmeta(h, iq) + bt;
            end
            for p = 1 : npair
                [~, bt] = hill_diversity(Ns(:, [pi_(p) pj_(p)]), q);
                bpair(p, iq) = bpair(p, iq) + bt;
            end
        end
    end

    out{j} = struct('k', k, 'alpha', alpha / Nsamp, 'bmeta', bmeta / Nsamp, ...
                    'kpair', k(pi_), 'bpair', bpair / Nsamp);
    if ~isempty(dq), send(dq, j); end

end

%% Pool across networks by exact degree
res = struct([]);
for ip = 1 : np
    k = []; alpha = []; bmeta = []; kpair = []; bpair = [];
    for r = 1 : Nnet
        o = out{sub2ind([np Nnet], ip, r)};
        k = [k; o.k];  alpha = [alpha; o.alpha];  bmeta = [bmeta; o.bmeta];
        kpair = [kpair; o.kpair];  bpair = [bpair; o.bpair];
    end
    [res(ip).k, res(ip).alpha_mean, res(ip).alpha_sem, res(ip).nhost] = by_degree(k, alpha, minN);
    [~, res(ip).bmeta_mean, res(ip).bmeta_sem] = by_degree(k, bmeta, minN);
    [res(ip).kpair, res(ip).bpair_mean, res(ip).bpair_sem, res(ip).npair] = by_degree(kpair, bpair, minN);
end

save(fullfile(here, 'results', 'degree_by_k_results.mat'), 'd', 'b', 'H', 'm', 'S', 'Nstar', 'K', 'qlist', ...
     'Nnet', 'Nsamp', 'points', 'nets', 'out', 'res');

%% Local functions
function [kv, mn, se, n] = by_degree(k, Y, minN)
% Mean and standard error of the rows of Y for each degree value with at least minN rows
    ku = unique(k);
    keep = arrayfun(@(u) sum(k == u), ku) >= minN;
    kv = ku(keep);
    mn = NaN(numel(kv), size(Y, 2));  se = mn;  n = zeros(numel(kv), 1);
    for i = 1 : numel(kv)
        rows = k == kv(i);
        n(i) = sum(rows);
        mn(i, :) = mean(Y(rows, :), 1);
        se(i, :) = std(Y(rows, :), 0, 1) / sqrt(n(i));
    end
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
