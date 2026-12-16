function [gamma_pair, gamma_meta, alpha_meta] = compute_gamma_degree(theta_c, theta_l, kdeg, H, S, N, kvals)
% Predicted two-host diversities for hosts of degree k, on a network without
% degree correlations (same model as compute_alpha_degree).
% Inputs as in compute_alpha_degree. Outputs are 3 x numel(kvals) (rows q = 0, 1, 2):
%   gamma_pair  gamma of two hosts of degree k, pooled
%               -> beta between hosts of equal degree = gamma_pair ./ alpha
%                  (alpha from compute_alpha_degree)
%   gamma_meta  gamma of a host of degree k pooled with the rest of its network
%   alpha_meta  alpha of that host and the rest of its network
%               -> beta between host and metacommunity = gamma_meta ./ alpha_meta
% Given the metacommunity m, hosts are treated as independent: correlations
% between nearby hosts beyond their shared metacommunity are ignored.

    [ku, Pk, lam, m] = setup(theta_c, theta_l, kdeg, H, S);
    J = numel(m);
    x = (0 : N) / N;

    % Count of one species in a random other host, and in the rest (H - 1 hosts)
    Q = zeros(J, N + 1);
    for j = 1 : numel(ku)
        Q = Q + Pk(j) * host_counts(ku(j), theta_c, lam, m, S, N);
    end
    L = (H - 1) * N + 1;
    R = max(real(ifft(fft(Q, L, 2) .^ (H - 1), [], 2)), 0);
    v = (0 : L - 1) / ((H - 1) * N);

    % Pieces of the rest that do not depend on the focal host
    Hr     = -sum(R(:, 2 : end) .* v(2 : end) .* log(v(2 : end)), 2);
    rich_r = S * (1 - mean(R(:, 1)));
    U  = (x(:) + v) / 2;                            % pooled frequency, host and rest
    fU = U .* log(U);
    fU(U == 0) = 0;

    gamma_pair = NaN(3, numel(kvals));
    gamma_meta = NaN(3, numel(kvals));
    alpha_meta = NaN(3, numel(kvals));
    for i = 1 : numel(kvals)

        B  = host_counts(kvals(i), theta_c, lam, m, S, N);
        al = hill(mean(B, 1), x, S);

        % Two hosts of degree k
        L2 = 2 * N + 1;
        PP = max(real(ifft(fft(B, L2, 2) .^ 2, [], 2)), 0);
        gamma_pair(:, i) = hill(mean(PP, 1), (0 : L2 - 1) / (2 * N), S);
        gamma_pair(1, i) = S * (1 - mean(B(:, 1) .^ 2));

        % Host of degree k and the rest of its network
        Hh = -sum(B(:, 2 : end) .* x(2 : end) .* log(x(2 : end)), 2);
        alpha_meta(:, i) = [(al(1) + rich_r) / 2; ...
                            exp(S * (mean(Hh) + mean(Hr)) / 2); ...
                            1 / ((1 / al(3) + S * mean(sum(R .* v.^2, 2))) / 2)];
        E2 = mean(sum(B .* x.^2, 2) + 2 * sum(B .* x, 2) .* sum(R .* v, 2) + sum(R .* v.^2, 2)) / 4;
        gamma_meta(:, i) = [S * (1 - mean(B(:, 1) .* R(:, 1))); ...
                            exp(-S * mean(sum((B * fU) .* R, 2))); ...
                            1 / (S * E2)];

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