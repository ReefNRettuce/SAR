function [k_z_u, k_z] = build_kzu(n_x, center_wavelength, k_vector)
%build_kzu Summary of this function goes here

% build meshgrid 
delta_x = center_wavelength/2;

dk_x = ( 2 * pi ) / (n_x * delta_x);
start_k_x = -n_x/2;
end_k_x = ( n_x/2 ) - 1;

k_x = ( start_k_x : end_k_x ) * dk_x;

% put k_x and k vector on a meshgrid so that they can be used to solve for
% k_z
[k_grid, k_x_grid] = meshgrid(k_vector,k_x);

k_z = real ( sqrt( ( 2 * k_grid).^2 - (k_x_grid).^2 ) );

temp = (n_x/2) + 1;  
k_z_u = k_z(temp, :);

%k_z_u is a vector that is uniform relative to kx 
% the sqrt in that function makes the vector kz non-uniform
end