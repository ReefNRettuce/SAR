% single point reflector 2
% moving target, linear aperture. 

% Define physical parameters: f_min = 77 GHz, f_max = 81 GHz, N_freq = 128, c = 3e8, N_x = 256, Δx = λ_center/2.

f_min = 77e9;

f_max = 81e9;

n_freq = 128;

c = 3e8;

n_x = 256;

n_y = 256;

bw = f_max-f_min;

center_frequency = ( f_max + f_min ) / 2;

center_wavelength = c/center_frequency; % wavelength = (m/s / 1/s) 

delta_x = center_wavelength/2;
delta_y = center_wavelength/2;


%Define the aperture positions as a vector x_ap = (0:N_x−1)·Δx.
x_ap_end = n_x - 1;
x_ap_beg = 0;
x_ap_vec = (x_ap_beg:x_ap_end) * delta_x;

y_ap_end = n_x - 1; 
y_ap_beg = 0;
y_ap_vec = (y_ap_beg:y_ap_end) * delta_y;

%Define the frequency vector as f = linspace(f_min, f_max, N_freq) and k = 2π·f/c.
frequency_vector = linspace(f_min, f_max, n_freq);
k_vector = frequency_vector * ( (2*pi)/c );

%Define the time vector
t_vec = linspace(0,1,20);

%Define the 
% point target at (x_target, z_target).
x_trgt_ini_pos = 1.0;
%I changed this variable in the second file video
v_x = 0.5; %inital velocity is 0.1 m/s but we'll get 12 m/s
y_target = 1.0; 
z_target = 1.0;


x_trgt_pos = x_trgt_ini_pos + v_x * t_vec; 
z_o = 0.5;

%since this is a 'unit reflector' (perfect reflection) path loss,
%atomospherice effects, etc are not included in further iterations this is
%where I'll put it. 


% Compute the received signal: for each aperture position and each frequency, R = √((x_target − x_ap)² + z_target²)
% we use meshgrid because the two vectors are along different axis. 
[x_ap_mesh, y_ap_mesh] = meshgrid(x_ap_vec, y_ap_vec);

loop_end = length(t_vec);
v = VideoWriter("moving_point_reflector_v0.5", "Motion JPEG AVI");
open(v)

% this was originally near line 120 but is fixed for each time step so 
% I moved it outside the loop to speedup the process
%now we build k_x 
dk_x = ( 2 * pi ) / (n_x * delta_x);
start_k_x = -n_x/2;
end_k_x = ( n_x/2 ) - 1;

k_x = ( start_k_x : end_k_x ) * dk_x;

% now we build k_y
dk_y = ( 2*pi ) / (n_y * delta_y);
start_k_y = -n_y/2; 
end_k_y = ( n_y / 2 ) - 1;

k_y = (start_k_y : end_k_y) * dk_y;

% now we find k_z
% but we have to make a meshgrid 
[k_x_grid, k_y_grid, k_grid] = ndgrid(k_x, k_y, k_vector);

k_z = real ( sqrt( ( 2 * k_grid).^2 - (k_x_grid).^2 - (k_y_grid).^2 ) );

temp =  (n_x/2) + 1; 
temp2 = (n_y/2) + 1;
k_z_u = squeeze( k_z(temp, temp2, :) );


for z = 1:loop_end
    fprintf('Processing time step %d of %d\n', z, loop_end);

    range_matrix = sqrt( (x_trgt_pos(z) - x_ap_mesh).^2 + (y_target - y_ap_mesh).^2 + (z_target).^2 );
    
    %received signal vector
    s = zeros(n_x, n_y, n_freq);
    for x = 1:n_freq
        s(:, :, x)=  exp(-1j * 2 * range_matrix * k_vector(x) );
    end
    %okay so now the scene is setup. now we need to do the actualy meat of the
    %algorithm 
    %reconstruction algorithm refl_f is the reflectivity function. This is what
    %we're actually trying to solve for. 
    
    % refl_f_k_d is the reflectivity function in the k domain
    % I think the nesting structure makes this hard to read so i used a temp
    % var instead.
    
    temp_vec_ff1 = fft(s , n_x, 1);
    temp_vec_ff2 = fft(temp_vec_ff1, n_y, 2);
    F_x_y = fftshift( fftshift( temp_vec_ff2 , 1 ) , 2);
    
    
    % now we interpolate because the k_z units are non-uniform 
    s_int = zeros(n_x, n_y, n_freq );
    % I added line 80 so that way I pre-allocate the size of the vector. 
    
    for wx = 1:n_x
        for wy = 1:n_y
            s_int(wx, wy, :) = interp1( ...
                squeeze(k_z(wx,wy, :)), ...
                squeeze(F_x_y(wx, wy, :)), ...
                k_z_u, ...
                "linear", ...
                0 );
        end
    end
    
    %reshape k_z_u
    kz_u = reshape(k_z_u,1,1,n_freq);
    
    F_kx_ky_kz = s_int .* exp(-1j * kz_u * z_target);
    
    temp = ifftshift(ifftshift(F_kx_ky_kz, 1), 2);
    
    f_x_y_z = ifftn(temp);
    
    image_3d = abs(f_x_y_z);
    image_3d = image_3d / max(image_3d(:));
        
    figure(1);
    clf;
       
    imagesc(squeeze(max(image_3d, [], 2)));
    colormap hot; colorbar;
    title('XZ projection');
    xlabel('z'); ylabel('x');

    frame = getframe(gcf);
    writeVideo(v, frame);

end

close(v)

