function [s_up_sampled] = fast_time_up_sampling(t, s_rc, upsample_factor)

    % 1. Fast-Time Upsampling (Frequency Domain Zero-Padding)
    N_a = size(s_rc, 1);
    N_t = length(t);
    N_up = N_t * upsample_factor;
    S_f = fft(s_rc, [], 2); % FFT along the fast-time dimension
    S_f_shifted = fftshift(S_f, 2);
    
    % Pad with zeros in the middle (high frequencies)
    pad_size = N_up - N_t;
    S_pad = [S_f_shifted(:, 1:floor(N_t/2)), zeros(N_a, pad_size), S_f_shifted(:, floor(N_t/2)+1:end)];
    
    % IFFT back to time domain
    s_up_sampled = ifft(ifftshift(S_pad, 2), [], 2) * upsample_factor; 
end