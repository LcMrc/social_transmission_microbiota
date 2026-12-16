function [alpha, beta, gamma] = hill_diversity(N, q)
% Jost (2007) multiplicative partition of Hill numbers of order q,
% with equal weights for hosts. N is an S x H matrix of counts.
% Empty hosts are ignored. beta = gamma / alpha lies in [1, number of hosts].

    Nh   = sum(N, 1);
    keep = Nh > 0;
    P    = N(:, keep) ./ Nh(:, keep);     % relative abundances within each host
    pbar = mean(P, 2);                 % pooled composition, equal host weights

    if q == 0
        alpha = mean(sum(P > 0, 1));
        gamma = sum(pbar > 0);
    elseif q == 1
        Hs    = -sum(P .* log(P + (P == 0)), 1);
        alpha = exp(mean(Hs));
        gamma = exp(-sum(pbar .* log(pbar + (pbar == 0))));
    else
        alpha = mean(sum(P .^ q, 1)) ^ (1 / (1 - q));
        gamma = sum(pbar .^ q) ^ (1 / (1 - q));
    end

    beta = gamma / alpha;

end