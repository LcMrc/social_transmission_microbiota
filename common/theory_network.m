function [alpha_h, alpha2, beta2, gamma2, F, mu] = theory_network(theta_c, lambda, A, S)
% Approximate stationary q = 2 diversity for the neutral model on a network.
% theta_c = c/d, lambda = l/d (rate per link), A = adjacency matrix as in
% Assembly_network.m, S species in a uniform environmental pool.
%
% G(h, h') = probability that one individual from host h and one from host h'
% share an ancestor before either lineage traces back to the environmental pool.
% Backwards in time (rates in units of d/N*, which cancel):
%   a lineage in host h came from host j by transmission at rate lambda*A(j,h)
%   a lineage came from the environmental pool at rate theta_c
%   two lineages in the same host coalesce at rate 2
% First-step analysis gives, for every pair (h, h'),
%   [2*theta_c + lambda*(kin_h + kin_h') + 2*delta] G(h,h')
%       = 2*delta + lambda * [(A' * G) + (G * A)](h, h')
% with kin = in-strength and delta = 1 if h = h'. Solved as one sparse
% linear system with H^2 unknowns. Reduces exactly to theory_simpson.m for
% the fully connected graph.
%
% Assumes every host holds about N* individuals, which holds for symmetric A
% (inflow = outflow for every host). For directed A, loads differ between
% hosts and this approximation breaks down.
%
% Outputs:
%   alpha_h   H x 1 predicted alpha_2 of each host, 1 / F(h, h)
%   alpha2    alpha_2 with equal host weights, 1 / mean(diag(F))
%   beta2     gamma2 / alpha2
%   gamma2    1 / mean(F(:))
%   F         H x H identity probabilities (F(h,h') for h ~= h' measures how
%             similar hosts h and h' are)
%   mu        slowest relaxation rate of the identity probabilities, in units
%             of d/N*. The slowest relaxation time is (N*/d)/mu: use it to set
%             burn-in and sampling intervals.

    H = size(A, 1);
    A = sparse(double(A));
    I = speye(H);
    kin = full(sum(A, 1))';                        % in-strength

    delta = reshape(eye(H), [], 1);                % vec of identity
    Dvec  = 2 * theta_c + lambda * reshape(kin + kin', [], 1) + 2 * delta;
    M = spdiags(Dvec, 0, H^2, H^2) - lambda * (kron(I, A') + kron(A', I));

    G = reshape(M \ (2 * delta), H, H);
    F = G + (1 - G) / S;

    if nargout > 5
        if H <= 40
            mu = min(real(eig(full(M))));
        else
            try
                mu = real(eigs(M, 1, 'smallestreal'));
            catch
                mu = min(real(eig(full(M))));    % fallback if eigs fails
            end
        end
    end

    alpha_h = 1 ./ diag(F);
    alpha2  = 1 / mean(diag(F));
    gamma2  = 1 / mean(F(:));
    beta2   = gamma2 / alpha2;

end
