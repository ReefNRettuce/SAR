function plot_sar_image(f_x_y)
    figure;
    imagesc(abs(f_x_y));
    colorbar;
    title('Reconstructed Image');
end