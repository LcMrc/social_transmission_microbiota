function Nlist = Assembly_network(Nrep, b, d, c, l, K, A, S, tlist)
% Neutral microbiome assembly on a host contact network (Gillespie algorithm).
%
% A     H x H adjacency matrix (zero diagonal, nonnegative). A(h, h') is the
%       weight of transmission FROM host h TO host h'. Each link carries
%       rate l * A(h, h'), so better-connected hosts send and receive more.
%       Symmetric A = undirected contacts; A = ones(H) - eye(H) recovers
%       the fully connected model with total rate l * H * (H - 1).
%       Weighted A (e.g. contact durations) also works.
%
% Nlist S x H x length(tlist) x Nrep abundances at the times in tlist.

    % Check the network
    H = size(A, 1);
    assert(size(A, 2) == H, 'A must be square');
    assert(all(A(:) >= 0), 'A must be nonnegative');
    assert(all(diag(A) == 0), 'A must have a zero diagonal');
    A = double(A);

    Nlist = NaN(S, H, length(tlist), Nrep);

    % Initial community structure
    Neq = floor(K * (1 - d / b));
    N0 = floor(Neq / S) * ones(S, H);

    % Constant event rates
    Ttotmig = c * H;
    kout = sum(A, 2);                        % out-strength of each host
    Ttottrans = l * sum(kout);
    Pdep = cumsum(kout) / sum(kout);         % departure host, prop. to out-strength
    Parr = cumsum(A, 2) ./ kout;             % arrival host, row h: prop. to A(h, :)
                                             % (rows with kout = 0 are never used)

    for i = 1 : Nrep

        % Initialization
        t = 0;
        q = 1;
        N = N0;
        Nlist(:, :, q, i) = N;

        while t <= max(tlist)

            % Total rates
            Ttotdiv = total_division_rate(K, N, b);
            Ttotdeath = total_death_rate(N, d);
            Ttot = Ttotdiv + Ttotdeath + Ttotmig + Ttottrans;

            % Update time
            t = sampling_time(t, Ttot);

            % Save population sizes
            while q <= length(tlist) && t >= tlist(q)
                Nlist(:, :, q, i) = N;
                q = q + 1;
            end

            % Pick the event
            r0 = rand * Ttot;

            if r0 <= Ttotdiv

                % Division
                Hind = pick_event(host_division_rate(K, N, b));
                Sind = pick_event(cumsum(N(:, Hind)) / sum(N(:, Hind)));
                N(Sind, Hind) = N(Sind, Hind) + 1;

            elseif r0 <= Ttotdiv + Ttotdeath

                % Death
                Hind = pick_event(host_death_rate(N, d));
                Sind = pick_event(cumsum(N(:, Hind)) / sum(N(:, Hind)));
                N(Sind, Hind) = N(Sind, Hind) - 1;

            elseif r0 <= Ttotdiv + Ttotdeath + Ttotmig

                % Dispersal from the environmental pool
                Hind = randi(H);
                Sind = randi(S);
                N(Sind, Hind) = N(Sind, Hind) + 1;

            else

                % Transmission along a network link
                Hdep = pick_event(Pdep);
                if sum(N(:, Hdep)) > 0      % an empty donor has nothing to send
                    Sind = pick_event(cumsum(N(:, Hdep)) / sum(N(:, Hdep)));
                    Harr = pick_event(Parr(Hdep, :));
                    N(Sind, Hdep) = N(Sind, Hdep) - 1;
                    N(Sind, Harr) = N(Sind, Harr) + 1;
                end

            end

        end

    end

end
