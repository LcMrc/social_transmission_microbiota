function [A, cluster] = planted_partition_graph(nclust, n, k_in, k_out)
% Clustered network without degree heterogeneity.
% nclust clusters of n hosts. Every host has exactly k_in neighbours inside
% its own cluster and exactly k_out neighbours in other clusters, so every
% host has degree k_in + k_out. Fraction of between-cluster links:
% k_out / (k_in + k_out). The whole network is connected.
%
% A        H x H symmetric double matrix with zero diagonal (H = nclust * n)
% cluster  H x 1 cluster label of each host (hosts ordered by cluster)

    assert(k_in >= 2 && k_in < n, 'Need 2 <= k_in < n (connected clusters)');
    assert(mod(n * k_in, 2) == 0, 'n * k_in must be even');
    H = nclust * n;
    assert(mod(H * k_out, 2) == 0, 'H * k_out must be even');
    cluster = repelem((1 : nclust)', n);

    while true
        A = zeros(H);
        for g = 1 : nclust
            idx = (g - 1) * n + (1 : n);
            A(idx, idx) = random_regular_graph(n, k_in);
        end
        A = A + between_edges(cluster, k_out);
        if all(conncomp(graph(A)) == 1)
            break
        end
    end

end

function B = between_edges(cluster, k_out)
% Random links between clusters, k_out per host: random pairing of link
% ends, then endpoint swaps that never increase the number of invalid links
% (inside a cluster, or duplicated) until none remain.

    H = numel(cluster);
    B = zeros(H);
    if k_out == 0
        return
    end

    stubs = repelem(1 : H, k_out);
    E = reshape(stubs(randperm(numel(stubs))), 2, [])';
    m = size(E, 1);
    nbad = sum(bad_links(E, cluster));

    iter = 0;
    while nbad > 0
        iter = iter + 1;
        assert(iter < 1e6, 'Could not place between-cluster links');
        bad = find(bad_links(E, cluster));
        e1 = bad(randi(numel(bad)));
        e2 = randi(m);
        if e1 == e2
            continue
        end
        E2 = E;
        if rand < 0.5
            E2([e1 e2], 2) = E([e2 e1], 2);
        else
            E2(e1, 2) = E(e2, 1);
            E2(e2, 1) = E(e1, 2);
        end
        nb2 = sum(bad_links(E2, cluster));
        if nb2 <= nbad
            E = E2;
            nbad = nb2;
        end
    end

    B(sub2ind([H H], E(:, 1), E(:, 2))) = 1;
    B = max(B, B');

end

function bad = bad_links(E, cluster)
    bad = cluster(E(:, 1)) == cluster(E(:, 2));      % inside one cluster (incl. self)
    [~, ~, ic] = unique(sort(E, 2), 'rows');
    counts = accumarray(ic, 1);
    bad = bad | counts(ic) > 1;                      % duplicated link
end
