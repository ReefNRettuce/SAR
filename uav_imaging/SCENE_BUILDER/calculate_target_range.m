function range_vector = calculate_target_range(x_target, z_target, aperture_vector)
    range_vector = sqrt((x_target - aperture_vector).^2 + z_target.^2);
end