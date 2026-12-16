function A = ring_lattice(H, k)
% Ring lattice: H hosts on a circle, each linked to its k nearest neighbours
% (k/2 on each side). k must be even and smaller than H.
% Returns a symmetric double matrix with zero diagonal.

    assert(mod(k, 2) == 0 && k < H, 'k must be even and smaller than H');

    A = zeros(H);
    for j = 1 : k / 2
        nbr = mod((0 : H - 1) + j, H) + 1;
        A(sub2ind([H H], 1 : H, nbr)) = 1;
    end
    A = max(A, A');

end
