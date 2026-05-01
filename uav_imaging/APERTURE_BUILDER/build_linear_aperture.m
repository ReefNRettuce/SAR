function aperture_vector = build_linear_aperture(n_x, delta_x)
    x_ap_beg = 0;
    x_ap_end = n_x - 1;
    aperture_vector = (x_ap_beg:x_ap_end) * delta_x;
end