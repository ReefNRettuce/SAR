function [x_ap_vect, r_vect, freq_vect, k_vect] = build_ap_r_k(n_x, x_targ_pos, z_targ_pos, n_freq, f_min, f_max)
%BUILD_SCENE 
% In this function we build the aperture, range, frequency, and k domain
% vector for each frequency position 


% this is the begiining and end of the array.
x_ap_end = n_x - 1;
x_ap_beg = 0;
c = 3e8;

center_frequency = ( f_max + f_min ) / 2;

center_wavelength = c/center_frequency;

% delta x minimum step size for nyquist sampling
delta_x = center_wavelength/2;

% an array defining the aperture size
x_ap_vect = (x_ap_beg:x_ap_end) * delta_x;

% an array of the distance between the aperture positions and target. 
r_vect = sqrt( (x_ap_vect - x_targ_pos).^2 + z_targ_pos^2);

freq_vect = linspace(f_min, f_max, n_freq);

k_vect = freq_vect * ( (2 * pi)/c );

end