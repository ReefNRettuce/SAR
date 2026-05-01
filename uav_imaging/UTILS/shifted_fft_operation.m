function F_x_y = shifted_fft_operation(s, n_x)
    temp_vec = fft(s, n_x, 1);
    F_x_y = fftshift(temp_vec, 1);
end