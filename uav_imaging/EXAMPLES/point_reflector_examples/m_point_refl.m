

% Define physical parameters: f_min = 77 GHz, f_max = 81 GHz, N_freq = 128, c = 3e8, N_x = 256, Δx = λ_center/2.

f_min = 77e9;

f_max = 81e9;

n_freq = 128;

c = 3e8;

n_x = 256;

bw = f_max-f_min;

center_frequency = ( f_max + f_min ) / 2;

center_wavelength = c/center_frequency; % wavelength = (m/s / 1/s) 

delta_x = center_wavelength/2;


%Define the aperture positions as a vector x_ap = (0:N_x−1)·Δx.
x_ap_end = n_x - 1;
x_ap_beg = 0;
aperture_vector = (x_ap_beg:x_ap_end) * delta_x;
z_aperture = 0.5;

%Define the frequency vector as f = linspace(f_min, f_max, N_freq) and k = 2π·f/c.
frequency_vector = linspace(f_min, f_max, n_freq);
k_vector = frequency_vector * ( (2*pi)/c );

%Define the point target at (x_target, z_target).
x_target_1 = 0.25;
z_target_1 = 1.0;

x_target_2 = 0.56;
z_target_2 = 2.0;

x_target_3 = 0.75;
z_target_3 = 1.5;

x_target_4 = 0.77;
z_target_4 = 1.0;

%since this is a 'unit reflector' (perfect reflection) path loss,
%atomospherice effects, etc are not included in further iterations this is
%where I'll put it. 


% Compute the received signal: for each aperture position and each frequency, R = √((x_target − x_ap)² + z_target²)
range_vector_1 = sqrt( (x_target_1-aperture_vector).^2 + z_target_1.^2);
range_vector_2 = sqrt( (x_target_2-aperture_vector).^2 + z_target_2.^2);
range_vector_3 = sqrt( (x_target_3-aperture_vector).^2 + z_target_3.^2);
range_vector_4 = sqrt( (x_target_4-aperture_vector).^2 + z_target_4.^2);

%received signal vector
s_1 = exp(-2*1i * range_vector_1.' * k_vector);
s_2 = exp(-2*1i * range_vector_2.' * k_vector);
s_3 = exp(-2*1i * range_vector_3.' * k_vector);
s_4 = exp(-2*1i * range_vector_4.' * k_vector);

s = s_1 + s_2 + s_3 + s_4;
%okay so now the scene is setup. now we need to do the actualy meat of the
%algorithm 
%reconstruction algorithm refl_f is the reflectivity function. This is what
%we're actually trying to solve for. 

% refl_f_k_d is the reflectivity function in the k domain
% I think the nesting structure makes this hard to read so i used a temp
% var instead.

temp_vec = fft(s , n_x, 1);
F_x_y = fftshift( temp_vec , 1);

%now we build k_x 
dk_x = ( 2 * pi ) / (n_x * delta_x);
start_k_x = -n_x/2;
end_k_x = ( n_x/2 ) - 1;

k_x = ( start_k_x : end_k_x ) * dk_x;

% now we find k_z
% but we have to make a meshgrid 
[k_grid, k_x_grid] = meshgrid(k_vector,k_x);

k_z = real ( sqrt( ( 2 * k_grid).^2 - (k_x_grid).^2 ) );

temp = (n_x/2) + 1; 
k_z_u = k_z(temp, :);

% now we interpolate because the k_z units are non-uniform 
s_int = zeros(n_x, n_freq );
% I added line 80 so that way I pre-allocate the size of the vector. 

for w = 1:n_x
    s_int(w, :) = interp1( k_z(w, :), F_x_y(w, :), k_z_u, "linear", 0 );
end

F_kx_kz = s_int.* exp(-1j * k_z_u * z_aperture);

temp = ifftshift(F_kx_kz,1);
temp = ifftshift(temp, 2);
f_x_z = ifft2( temp );

% build image axes from k-space extent
dx_im = 2*pi / (n_x * dk_x);
dz_im = 2*pi / (n_freq * (k_z_u(end) - k_z_u(1)) / n_freq);

x_axis = (0:n_x-1) * dx_im;
z_axis = (0:n_freq-1) * dz_im;

figure;
imagesc(z_axis, x_axis, abs(f_x_z));
colorbar;
xlabel('z (m)');
ylabel('x (m)');
title('Reconstructed Image');

% plot a single x slice through the image (at a fixed x index)
figure;
plot(z_axis, abs(f_x_z(128, :)));
xlabel('z (m)');
ylabel('magnitude');
title('Range profile at center aperture');

% or a single z slice (at a fixed z index)
figure;
plot(x_axis, abs(f_x_z(:, 64)));
xlabel('x (m)');
ylabel('magnitude');
title('Cross range profile');



