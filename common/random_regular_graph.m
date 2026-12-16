function A = random_regular_graph(H, k, nswap)
% Random connected k-regular graph on H hosts.
% Starts from a deterministic k-regular graph and randomizes it with
% degree-preserving double-edge swaps (a-b, c-d  ->  a-d, c-b), rejecting
% swaps that would create self-loops or duplicate edges. Repeats until the
% result is connected. Returns a symmetric double matrix with zero diagonal.
%
% nswap (optional) number of attempted swaps; default 20 * H * k.

    assert(k >= 1 && k < H, 'Need 1 <= k < H');
    assert(mod(H * k, 2) == 0, 'H * k must be even');
    if nargin < 3
        nswap = 20 * H * k;
    end

    % Deterministic starting graph with every degree equal to k
    A0 = zeros(H);
    if k >= 2
        A0 = ring_lattice(H, k - mod(k, 2));
    end
    if mod(k, 2) == 1                 % add antipodal links (H is even here)
        for i = 1 : H / 2
            A0(i, i + H / 2) = 1;
            A0(i + H / 2, i) = 1;
        end
    end

    while true

        A = A0;
        [I, J] = find(triu(A));
        E = [I J];
        m = size(E, 1);

        for s = 1 : nswap
            e = randperm(m, 2);
            a = E(e(1), 1); bb = E(e(1), 2);
            c = E(e(2), 1); dd = E(e(2), 2);
            if rand < 0.5                  % both ways of rewiring equally likely
                [c, dd] = deal(dd, c);
            end
            % Proposed new edges: a-dd and c-bb
            if a == dd || c == bb || A(a, dd) || A(c, bb)
                continue
            end
            A(a, bb) = 0; A(bb, a) = 0;
            A(c, dd) = 0; A(dd, c) = 0;
            A(a, dd) = 1; A(dd, a) = 1;
            A(c, bb) = 1; A(bb, c) = 1;
            E(e(1), :) = [a dd];
            E(e(2), :) = [c bb];
        end

        if all(conncomp(graph(A)) == 1)
            break
        end

    end

end
