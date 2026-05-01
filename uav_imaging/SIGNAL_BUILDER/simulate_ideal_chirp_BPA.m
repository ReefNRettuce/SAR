function [received_signal] = simulate_ideal_chirp_BPA(range_vector, refl_coef, t, f_min, f_max, t_p, n_x)
    
    t_length = length(t);
    received_signal = zeros(n_x, t_length);

    r_length = length(range_vector);

    delay = zeros(r_length);

    for y = 1:r_length
        delay = ( 2 * range_vector(y) ) / 3e8;
    end

    ch_sig = chirp(t, f_min, t_p, f_max, "linear", 0, "real");

    for u = 1:r_length
        received_signal(u, :) = refl_coef * ch_sig * delay;
    end


end