function s = simulate_ideal_return(range_vector, k_vector)
    % The transpose on range_vector ensures s is an N_x by N_freq matrix
    s = exp(-2*1i * range_vector.' * k_vector);
end