function [alpha, beta, gamma] = theory_complete(theta_c, theta_l, H, S)
% Analytical predictions for the inverse Simpson index (Hill number of
% order 2) on the complete network (main text Eqs 3 and 5; Supplementary
% Information, Sections I.1 and I.2).
%
% theta_c  immigration relative to drift, c/d (scalar or array)
% theta_l  transmission relative to drift (0 for no transmission)
% H        number of hosts
% S        number of species in the environmental pool
%
% alpha, beta, gamma: within-host, between-host and population diversity,
% with the size of theta_c and theta_l combined.

    % Probabilities that two lineages coalesce before reaching the pool:
    % same host (Gs) and different hosts (Gd). Per-contact rate Lambda.
    Lambda = theta_l / (H - 1);
    theta_eff = theta_c .* (1 + theta_l ./ (theta_c + Lambda));   % Eq 5
    Gs = 1 ./ (1 + theta_eff);
    Gd = Lambda .* Gs ./ (theta_c + Lambda);

    % Identity probabilities of two distinct microbes
    Fs = Gs + (1 - Gs) / S;
    Fd = Gd + (1 - Gd) / S;

    alpha = 1 ./ Fs;                                  % Eq 3 with theta_eff
    gamma = 1 ./ (Fs / H + Fd * (H - 1) / H);
    beta  = gamma ./ alpha;

end
