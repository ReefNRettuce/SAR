function [F_x_z] = shifted_fft_operation(s, n_x, dim)
%SHIFT_FFT_OP Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    s
    n_x
    dim
end

arguments (Output)
    F_x_z
end

switch dim
    case 1
        temporary_vector = fft(s, n_x,dim);
        F_x_z = fftshift(temporary_vector, dim);

    case 2
        temporary_vector = fftn(s, n_x,dim);
        F_x_z = fftshift(temporary_vector, dim);
    otherwise
        disp("Not a valid dimension")
        
end 

end