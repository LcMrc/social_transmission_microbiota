function Tdeath = host_death_rate(N, d)

    Tdeath = d .* sum(N, 1);

    Tdeath = cumsum(Tdeath) ./ sum(Tdeath);

end