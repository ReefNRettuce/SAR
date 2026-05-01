function [F_kx_kz] = stolt_interpolation(k_z,k_z_u,F_x_z, n_x, n_freq, z_tar_pos)
%STOLT_INTERPOLATION Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    k_z;
    k_z_u;
    F_x_z;
    n_x;
    n_freq;
    z_tar_pos;
end

arguments (Output)
    F_kx_kz;
end

s_int = zeros(n_x, n_freq );
for w=1:n_x
    s_int(w, :) = interp1( k_z(w, :), F_x_z(w, :), k_z_u, "linear", 0 );
end

F_kx_kz = s_int .* exp(-1j * k_z_u * z_tar_pos);

end