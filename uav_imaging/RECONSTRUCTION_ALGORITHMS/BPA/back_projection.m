function [f_x_z] = back_projection(s_rc, ap_vect, x_image, z_image, c, f_min, f_max, t_p, F_s)
    % s_rc: [N_a x N_fft] range profile (FFT of the beat signal)
    % F_s: Fast-time sampling frequency used to generate the t vector
    
    N_a = length(ap_vect);
    N_fft = size(s_rc, 2);
    
    B = f_max - f_min;
    chirp_slope = B / t_p;
    lambda_c = c / ((f_max + f_min) / 2);
    
    % Frequency resolution of the FFT
    df = F_s / N_fft; 
    
    [X, Z] = meshgrid(x_image, z_image); % X and Z are [N_z x N_x] matrices
    f_x_z_temp = zeros(size(X), 'like', 1i);
    
    for a = 1:N_a
        % Compute distance from current aperture position to all pixels simultaneously
        R = sqrt((X - ap_vect(a)).^2 + Z.^2);
        
        % Map range to beat frequency, then to FFT bin index
        f_b = (2 * R / c) * chirp_slope;
        idx = round(f_b / df) + 1;
        
        % Create a valid index mask to prevent out-of-bounds indexing
        valid_mask = (idx >= 1) & (idx <= N_fft);
        
        % Clamp indices to 1 to prevent MATLAB errors for invalid pixels
        idx_clamped = max(1, min(N_fft, idx));
        
        % Extract the signal for all pixels simultaneously from aperture 'a'
        signal_at_range = s_rc(a, idx_clamped);
        
        % Restore carrier phase for coherent cross-range focusing
        phase_correction = exp(1j * 4 * pi * R / lambda_c);
        
        % Accumulate valid pixels into the image matrix
        f_x_z_temp = f_x_z_temp + reshape(signal_at_range, size(X)) .* phase_correction .* valid_mask;
    end
    
    % Transpose to match the output shape [x_end, z_end]
    f_x_z = f_x_z_temp.'; 
end