function Tdiv = species_division_rate(H, K, N, b)

    Tdiv = b .* (1 - sum(N(:, H)) ./ K) .* N(:, H);

    Tdiv = cumsum(Tdiv) ./ sum(Tdiv);

end