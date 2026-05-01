function f_x_y = perform_2d_ifft(F_kx_kz)
    temp = ifftshift(F_kx_kz, 1);
    temp = ifftshift(temp, 2);
    f_x_y = ifft2(temp);
end