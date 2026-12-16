function alpha = compute_alpha_degree(theta_c, theta_l, kdeg, H, S, N, kvals)
% Predicted within-host diversity of hosts of degree k, on a network without
% degree correlations (degree-based mean-field approximation).
% theta_c, theta_l: scalars (one combination per call), theta_c > 0
% kdeg:  degrees of all hosts (e.g. pooled over network realizations)
% H: hosts per network, S: species in the pool, N: equilibrium load N*
% kvals: degrees at which to predict
% alpha(1, :) richness (q = 0), alpha(2, :) exp(Shannon) (q = 1),
% alpha(3, :) inverse Simpson (q = 2), one column per element of kvals.
%
% Model: hosts share a metacommunity composition m (Dirichlet). Given m, a host
% of degree k is a Dirichlet-multinomial community with immigration number
% theta_c + lambda*k, fed by the uniform pool (weight theta_c) and by m
% (weight lambda*k), where lambda = theta_l / mean degree.

    [~, ~, lam, m] = setup(theta_c, theta_l, kdeg, H, S);
    x = (0 : N) / N;
    alpha = NaN(3, numel(kvals));
    for i = 1 : numel(kvals)
        P = host_counts(kvals(i), theta_c, lam, m, S, N);
        alpha(:, i) = hill(mean(P, 1), x, S);
    end

end

%% Local functions
function [ku, Pk, lam, m] = setup(theta_c, theta_l, kdeg, H, S)
% Degree distribution, per-contact rate, and quantiles of the frequency m of one
% species in the shared metacommunity (Dirichlet, calibrated on the
% degree-based mean-field identity G_d between different hosts)
    J = 100;
    [ku, ~, ic] = unique(kdeg(:));
    Pk  = accumarray(ic, 1) / numel(kdeg);
    kb  = mean(kdeg(:));
    lam = theta_l / kb;                             % per-contact rate / d
    if theta_l > 0
        w  = ku .* Pk / kb;
        c  = lam * kb / (H - 1);
        A1 = sum(w ./ (1 + theta_c + lam * ku));
        B1 = sum(w .* lam .* ku ./ (1 + theta_c + lam * ku));
        Gd = c * A1 / (theta_c + c * (1 - B1));
    else
        Gd = 0;
    end
    Fd = Gd + (1 - Gd) / S;
    if Fd - 1 / S < 1e-12
        m = ones(J, 1) / S;
    else
        cm = (1 - Fd) / (Fd - 1 / S);
        m  = betaincinv(((1 : J)' - 0.5) / J, cm / S, cm * (1 - 1 / S));
        m  = min(max(m, 1e-12), 1 - 1e-12);
    end
end

function P = host_counts(k, theta_c, lam, m, S, N)
% Count of one species in a host of degree k: beta-binomial given m (J x (N+1))
    I = theta_c + lam * k;
    a = theta_c / S + lam * k * m;
    b = I - a;
    n = 0 : N;
    P = exp(gammaln(N + 1) - gammaln(n + 1) - gammaln(N - n + 1) ...
            + betaln(n + a, N - n + b) - betaln(a, b));
end

function D = hill(Pm, x, S)
% Expected Hill numbers (q = 0, 1, 2) from the distribution Pm of one species' count
    D = [S * (1 - Pm(1)); ...
         exp(-S * sum(Pm(2 : end) .* x(2 : end) .* log(x(2 : end)))); ...
         1 / (S * sum(Pm .* x.^2))];
end