% this is meant to be a script that calls on the functions used to do the
% basic SAR reconstruction method named Range Migration Algorithm or 



%% section 1 parameters, constants, and definitions

% Define physical parameters: f_min = 77 GHz, f_max = 81 GHz, N_freq = 128, c = 3e8, N_x = 256, Δx = λ_center/2.

f_min = 77e9;

f_max = 81e9;

n_freq = 128;

c = 3e8;

dim = 1;

%enter the number of aperture positions along the x axis
n_x = 256;

%enter the target position along the x and z axis. 
x_tar_pos = 0.25;
z_tar_pos = 0.5;

bw = f_max-f_min;

center_frequency = ( f_max + f_min ) / 2;

center_wavelength = c/center_frequency; % wavelength = (m/s / 1/s) 

delta_x = center_wavelength/2;



%% Step 2: Build the scene
% To build the scene we need the constants defined origianally to make the
% aperture, the range vector, 

% sub step A: make the range vector, aperture, k vector, and received signal response 
[x_ap_vect, r_vect, freq_vect, k_vect] = build_ap_r_k(n_x, x_tar_pos, z_tar_pos, n_freq, f_min, f_max);

% attenuation, phase delay, channel effects this function is left for the
% future. 

% generate the received signal response (the function s)

s = exp(-2*1i * r_vect.' * k_vect);

%sub step B: perform stolt interpolation to correct for the nonlinearity in
%for the dispersion relation. 
% and make kz and kx uniform to each other. 

[k_z_u, k_z] = build_kzu(n_x, center_wavelength, k_vect);

% now we find the fft of the function s. however we first shift it to a
% center zero value

[F_x_z] = shifted_fft_operation(s, n_x, 1);

% now we did the fft of the received signal response and its been shifted
% we need to do stolt interpolation. 

[F_kx_kz] = stolt_interpolation(k_z,k_z_u,F_x_z, n_x, n_freq, z_tar_pos);

temp = ifftshift(F_kx_kz,1);
temp = ifftshift(temp, 2);
f_x_z = ifft2( temp );

figure;
imagesc(abs(f_x_z));
colorbar;
title('Reconstructed Image');













