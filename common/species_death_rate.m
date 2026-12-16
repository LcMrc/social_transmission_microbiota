function Tdiv = species_death_rate(H, N, d)

    Tdiv = d .* N(:, H);

    Tdiv = cumsum(Tdiv) ./ sum(Tdiv);

end