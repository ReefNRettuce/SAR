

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

%Define the frequency vector as f = linspace(f_min, f_max, N_freq) and k = 2π·f/c.
frequency_vector = linspace(f_min, f_max, n_freq);
k_vector = frequency_vector * ( (2*pi)/c );

%Define the point target at (x_target, z_target).
x_target = 0.25;
z_target = 0.5;

%since this is a 'unit reflector' (perfect reflection) path loss,
%atomospherice effects, etc are not included in further iterations this is
%where I'll put it. 


% Compute the received signal: for each aperture position and each frequency, R = √((x_target − x_ap)² + z_target²)
range_vector = sqrt( (x_target-aperture_vector).^2 + z_target.^2);

%received signal vector
s = exp(-2*1i * range_vector.' * k_vector);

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

temp = (n_x/2) + 1; % why divided by two and plus one? 
k_z_u = k_z(temp, :);

% now we interpolate because the k_z units are non-uniform 
s_int = zeros(n_x, n_freq );
% I added line 80 so that way I pre-allocate the size of the vector. 

for w = 1:n_x
    s_int(w, :) = interp1( k_z(w, :), F_x_y(w, :), k_z_u, "linear", 0 );
end

F_kx_kz = s_int .* exp(-1j * k_z_u * z_target);

temp = ifftshift(F_kx_kz,1);
temp = ifftshift(temp, 2);
f_x_y = ifft2( temp );

figure;
imagesc(abs(f_x_y));
colorbar;
title('Reconstructed Image');






