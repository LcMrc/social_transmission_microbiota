function ir = pick_event(T)

    r = rand;
    ir = find(r < T, 1, 'first');

end