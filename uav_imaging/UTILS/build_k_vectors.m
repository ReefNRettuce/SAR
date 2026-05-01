function [k_vector, k_x, k_z, k_z_u] = build_k_vectors(f_min, f_max, n_freq, n_x, delta_x, c)
    frequency_vector = linspace(f_min, f_max, n_freq);
    k_vector = frequency_vector * ((2 * pi) / c);

    dk_x = (2 * pi) / (n_x * delta_x);
    start_k_x = -n_x / 2;
    end_k_x = (n_x / 2) - 1;
    k_x = (start_k_x : end_k_x) * dk_x;

    [k_grid, k_x_grid] = meshgrid(k_vector, k_x);
    k_z = real(sqrt((2 * k_grid).^2 - (k_x_grid).^2));

    % Extract uniform k_z at the center index
    idx_center = (n_x / 2) + 1;
    k_z_u = k_z(idx_center, :);
end