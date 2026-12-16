function A = barabasi_albert_graph(H, m)
% Preferential-attachment (Barabasi-Albert) network on H hosts.
% Starts from a complete graph on m+1 hosts; every new host links to m
% distinct existing hosts, chosen with probability proportional to their
% degree. Mean degree approaches 2m; the graph is always connected.
% Returns a symmetric double matrix with zero diagonal.

    assert(m >= 1 && H > m + 1, 'Need m >= 1 and H > m + 1');

    A = zeros(H);
    A(1 : m + 1, 1 : m + 1) = 1 - eye(m + 1);
    stubs = repelem(1 : m + 1, m);          % each host listed once per link end

    for v = m + 2 : H
        targets = zeros(1, m);
        n = 0;
        while n < m
            u = stubs(randi(numel(stubs)));  % degree-proportional choice
            if ~any(targets(1 : n) == u)
                n = n + 1;
                targets(n) = u;
            end
        end
        A(v, targets) = 1;
        A(targets, v) = 1;
        stubs = [stubs, targets, repmat(v, 1, m)]; %#ok<AGROW>
    end

end
