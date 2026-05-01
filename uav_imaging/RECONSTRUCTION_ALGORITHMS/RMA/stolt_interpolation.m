function F_kx_kz = stolt_interpolation(k_z, k_z_u, F_x_y, n_x, n_freq, z_target)
    % 'like', 1i forces the pre-allocated zeros array to be complex. 
    % This prevents type-mismatch errors during C/C++ generation.
    s_int = zeros(n_x, n_freq, 'like', 1i); 
    
    for w = 1:n_x
        s_int(w, :) = interp1(k_z(w, :), F_x_y(w, :), k_z_u, 'linear', 0);
    end
    
    F_kx_kz = s_int .* exp(-1j * k_z_u * z_target);
end