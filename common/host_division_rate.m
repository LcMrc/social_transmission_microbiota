function Tdiv = host_division_rate(K, N, b)

    q = sum(N, 1);

    Tdiv = b * max(0, 1 - q / K) .* q;

    Tdiv = cumsum(Tdiv) ./ sum(Tdiv);

end