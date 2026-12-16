function Nlist = Assembly_complete(Nrep, b, d, c, l, K, H, S, tlist)
% Neutral microbiota assembly on the complete network (Gillespie algorithm).
% Every host is in contact with every other host. Used for Figure 2.
%
% Nrep   number of independent replicates
% b, d   per-microbe division rate at low density and death rate
% c      immigration rate per host from the environmental pool
% l      transmission rate per contact and direction (total rate l*H*(H-1))
% K      carrying capacity per host
% H      number of hosts
% S      number of species in the environmental pool
% tlist  times at which the state is recorded
%
% Nlist  S x H x length(tlist) x Nrep abundances at the times in tlist.
%
% Assembly_network(..., ones(H) - eye(H), ...) simulates the same model.
                                                   
        Nlist = NaN(S, H, length(tlist), Nrep);

        % Initial community structure
        Neq = floor(K * (1 - d / b));
        N0(1 : S, 1 : H) = floor(Neq / S);

        for i = 1 : Nrep
        
            % Initialization
    
            t = 0;
            q = 1;
            N(1 : S, 1 : H) = N0;
            Nlist(:, :, q, i) = N;
    
            % Constant event rates
            Ttotmig = c * H;
            Ttottrans = l * H * (H - 1);
    
            while t <= max(tlist)
    
                % Compute the total transition rates
    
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
    
                % Pick division, death, dispersal or transmission
    
                r0 = rand;
    
                if r0 <= Ttotdiv / Ttot
    
                    % Division
    
                    Tdiv = host_division_rate(K, N, b);
                    Hind = pick_event(Tdiv);
                    TdivH = species_division_rate(Hind, K, N, b);
                    Sind = pick_event(TdivH);
                    N(Sind, Hind) = N(Sind, Hind) + 1;
    
                elseif r0 > Ttotdiv / Ttot && r0 <= (Ttotdiv + Ttotdeath) / Ttot
    
                    % Death
    
                    Tdeath = host_death_rate(N, d);
                    Hind = pick_event(Tdeath);
                    TdeathH = species_death_rate(Hind, N, d);
                    Sind = pick_event(TdeathH);
                    N(Sind, Hind) = N(Sind, Hind) - 1;
    
                elseif r0 > (Ttotdiv + Ttotdeath) / Ttot && r0 <= (Ttotdiv + Ttotdeath + Ttotmig) / Ttot
    
                    % Dispersal
    
                    Hind = randi(H);
                    Sind = randi(S);
                    N(Sind, Hind) = N(Sind, Hind) + 1;
    
                else
    
                    % Transmission
    
                    Hind_departure = randi(H);
                    TtransH = cumsum(N(:, Hind_departure)) ./ sum(N(:, Hind_departure));
                    Sind = pick_event(TtransH);
                    N(Sind, Hind_departure) = N(Sind, Hind_departure) - 1;
                    Hind_arrival = randi(H);
                    while Hind_arrival == Hind_departure
                        
                        Hind_arrival = randi(H);
                    
                    end
                    N(Sind, Hind_arrival) = N(Sind, Hind_arrival) + 1;
    
                end
    
            end

        end
   
end