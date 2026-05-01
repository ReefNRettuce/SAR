% BPA_2d_single_point_reflector_FMCW 
% leife francisco April 2026 
% FMCW Time-Domain Backprojection Simulation


% Reference Soumekh SAR signal processing. 
% Note that Pulsed radar (soumekh's examples) do not use a beat signal. 
current_dir = fileparts(mfilename('fullpath'));
project_root = fullfile(current_dir, '..', '..');
addpath(genpath(project_root));

% 1. Physical Parameters
f_min = 77e9;
f_max = 81e9;
B = f_max - f_min;
c = 3e8;

center_frequency = (f_max + f_min) / 2;
center_wavelength = c / center_frequency;

n_x = 128;
delta_x = center_wavelength / 2;

% Target and Image Grid
x_target = 0.5;
z_target = 0.5;
z_min = 0.001;
z_max = 0.999;
n_z = 128;

% FMCW Timing and Sampling
t_p = 1e-2;       % 1 ms chirp duration
F_s = 20e6;       % 20 MHz ADC sampling rate

% 2. Geometry and Time Vectors
t = 0:(1/F_s):(t_p - 1/F_s);
N_t = length(t);

ap_vect = build_linear_aperture(n_x, delta_x);

x_image = linspace(0, max(ap_vect), n_x);
z_image = linspace(z_min, z_max, n_z);

range_vector = calculate_target_range(x_target, z_target, ap_vect);

% 3. Simulate Deramped FMCW Beat Signal
% Directly building the mixed signal from scratch
s_m = zeros(n_x, N_t); 
chirp_slope = B / t_p;

for a = 1:n_x
    R = range_vector(a);
    
    % FMCW Beat Frequency and Phase
    f_b = (2 * R / c) * chirp_slope;
    phase = 4 * pi * R / center_wavelength;
    
    % Ideal beat tone for a single point reflector
    s_m(a, :) = exp(1j * (2 * pi * f_b * t + phase));
end

% 4. Range Compression (FFT)
% Upsample in the range domain by zero-padding the FFT
upsample_factor = 10;
N_fft = N_t * upsample_factor;
s_rc = fft(s_m, N_fft, 2);

% 5. FMCW Backprojection Algorithm
[f_x_z] = back_projection(s_rc, ap_vect, x_image, z_image, c, f_min, f_max, t_p, F_s);

% 6. Visualization
plot_sar_image(f_x_z);