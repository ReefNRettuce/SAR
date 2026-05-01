% rma_single_point_target.m
% Single point reflector RMA simulation

% get the current directory, root folder, add all functions so this works.
current_dir = fileparts(mfilename('fullpath'));

project_root = fullfile(current_dir, '..', '..');

addpath(genpath(project_root));


% 1. Physical Parameters
f_min = 77e9;
f_max = 81e9;
n_freq = 128;
c = 3e8;
n_x = 128;
x_target = 0.25;
z_target = 0.5;

center_frequency = (f_max + f_min) / 2;
center_wavelength = c / center_frequency;
delta_x = center_wavelength / 2;

% 2. Build K-Vectors
[k_vector, k_x, k_z, k_z_u] = build_k_vectors(f_min, f_max, n_freq, n_x, delta_x, c);

% 3. Build Aperture and Scene
aperture_vector = build_linear_aperture(n_x, delta_x);
range_vector = calculate_target_range(x_target, z_target, aperture_vector);

% 4. Simulate Received Signal
s = simulate_ideal_return(range_vector, k_vector);

% 5. Reconstruction Algorithm (RMA)
F_x_z = shifted_fft_operation(s, n_x, 1);
F_kx_kz = stolt_interpolation(k_z, k_z_u, F_x_z, n_x, n_freq, z_target);
f_x_z = perform_2d_ifft(F_kx_kz);

% 6. Visualization
plot_sar_image(f_x_z);