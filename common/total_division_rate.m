function Tdiv = total_division_rate(K, N, b)

    q = sum(N, 1);

    Tdiv = b * sum(max(0, 1 - q / K) .* q);

end