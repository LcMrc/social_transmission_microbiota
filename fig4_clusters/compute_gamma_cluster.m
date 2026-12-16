function [alpha, gamma_within, gamma_between] = compute_gamma_cluster(theta_c, theta_l, nclust, csize, k_in, k_out, S, N)
% Predicted two-host diversities on clustered networks.
% theta_c, theta_l: scalars (one combination per call), theta_c > 0
% nclust clusters of csize hosts, k_in contacts within and k_out outside the cluster
% S: species in the pool, N: equilibrium load N*
% Outputs are 3 x 1 (rows q = 0, 1, 2):
%   alpha          within-host diversity
%   gamma_within   gamma of two hosts of the same cluster, pooled
%   gamma_between  gamma of two hosts of different clusters, pooled
% beta between hosts of the same cluster = gamma_within ./ alpha (1 to 2),
% beta between hosts of different clusters = gamma_between ./ alpha.
%
% Step 1 (hierarchical island model): identity probabilities of two microbes in
% the same host (Fs), the same cluster (Fw) and different clusters (Fb), from
% the two-lineage equations with hosts of a cluster treated as equivalent.
% Step 2 (two-level shared source): a metacommunity composition r (Dirichlet),
% a cluster composition r_g around r (Dirichlet), and hosts that are
% Dirichlet-multinomial communities fed by r_g, calibrated on Fs, Fw and Fb.
% q = 2 is exact within the island model; q = 0 and q = 1 are approximate.

    [Fs, Fw, Fb] = island(theta_c, theta_l, nclust, csize, k_in, k_out, S);

    I = (1 - Fs) / (Fs - Fw);                        % host immigration number
    J0 = 60; J1 = 60;
    if Fb - 1 / S < 1e-12                            % metacommunity = uniform pool
        r = 1 / S;
    else
        c0 = (1 - Fb) / (Fb - 1 / S);
        r = quantiles(J0, c0 / S, c0 * (1 - 1 / S));
    end
    if Fw - Fb < 1e-12                               % clusters = metacommunity
        c1 = Inf;
    else
        c1 = (1 - Fw) / (Fw - Fb);
    end

    x = (0 : N) / N;
    y = (0 : 2 * N) / (2 * N);
    Pa = zeros(1, N + 1);
    Pw = zeros(1, 2 * N + 1);
    Pb = zeros(1, 2 * N + 1);
    for i = 1 : numel(r)
        if isinf(c1)
            rg = r(i);
        else
            rg = quantiles(J1, c1 * r(i), c1 * (1 - r(i)));
        end
        B = host_counts(rg, I, N);                   % one row per cluster composition
        Pa = Pa + mean(B, 1);
        PwI = zeros(1, 2 * N + 1);
        for g = 1 : size(B, 1)                       % same cluster: shared r_g
            PwI = PwI + conv(B(g, :), B(g, :));
        end
        Pw = Pw + PwI / size(B, 1);
        Bm = mean(B, 1);                             % different clusters: independent r_g
        Pb = Pb + conv(Bm, Bm);
    end
    Pa = Pa / numel(r);  Pw = Pw / numel(r);  Pb = Pb / numel(r);

    alpha         = hill(Pa, x, S);
    gamma_within  = hill(Pw, y, S);
    gamma_between = hill(Pb, y, S);

end

%% Local functions
function [Fs, Fw, Fb] = island(tc, tl, nclust, n, kin, kout, S)
% Hierarchical island model: probabilities of coalescing before immigration
% for two lineages in the same host, the same cluster, different clusters
    k = kin + kout;
    lam = tl / k;                                    % per-contact rate / d
    M = [1 + tc + lam * k, -lam * kin, -lam * kout;
         -lam * kin / (n - 1), tc + lam * k - lam * kin * (n - 2) / (n - 1), -lam * kout;
         -lam * kout / (n * (nclust - 1)), -lam * kout * (n - 1) / (n * (nclust - 1)), ...
         tc + lam * k - lam * kin - lam * kout * (nclust - 2) / (nclust - 1)];
    G = M \ [1; 0; 0];
    F = G + (1 - G) / S;
    Fs = F(1); Fw = F(2); Fb = F(3);
end

function v = quantiles(J, a, b)
    v = betaincinv(((1 : J)' - 0.5) / J, a, b);
    v = min(max(v, 1e-12), 1 - 1e-12);
end

function P = host_counts(r, I, N)
    n = 0 : N;
    a = I * r;
    b = I * (1 - r);
    P = exp(gammaln(N + 1) - gammaln(n + 1) - gammaln(N - n + 1) ...
            + betaln(n + a, N - n + b) - betaln(a, b));
end

function D = hill(Pm, x, S)
    D = [S * (1 - Pm(1)); ...
         exp(-S * sum(Pm(2 : end) .* x(2 : end) .* log(x(2 : end)))); ...
         1 / (S * sum(Pm .* x.^2))];
end