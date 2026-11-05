% PROGRAM 2: Generate Realistic Aleatory Wavefront
function create_virtual_eye()
    % Ask user for the pupil file
    [file, path] = uigetfile('*.mat', 'Select the pupil mask file');
    if isequal(file,0); return; end
    load(fullfile(path, file), 'pupil_mask', 'X', 'Y');
    
    % Find the maximum radius of the irregular pupil to normalize coordinates
    % This maps the full irregular shape into a relative rho <= 1 space
    R_max = max(sqrt(X(pupil_mask).^2 + Y(pupil_mask).^2));
    rho = sqrt(X.^2 + Y.^2) / R_max;
    theta = atan2(Y, X);
    
    % --- Generate Optical Structures (Zernike Polynomials) ---
    % Lower Order Aberrations (The dominant overarching shapes)
    Z_defocus = sqrt(3) * (2*rho.^2 - 1);                % Defocus (Bowl/Dome)
    Z_astig_x = sqrt(6) * rho.^2 .* cos(2*theta);        % Astigmatism X (Saddle)
    Z_astig_y = sqrt(6) * rho.^2 .* sin(2*theta);        % Astigmatism Y (Diagonal Saddle)
    
    % Higher Order Aberrations (The structural biological variations)
    Z_coma_x  = sqrt(8) * (3*rho.^3 - 2*rho) .* cos(theta); % Coma X
    Z_spherical = sqrt(5) * (6*rho.^4 - 6*rho.^2 + 1);      % Spherical Aberration
    
    % --- Assign Biologically Realistic Random Weights ---
    % We give large random weights to lower-orders, and small weights to higher-orders
    c_defocus = (randn() * 3) + 2;   % Dominant Defocus (simulates myopic/hyperopic baseline)
    c_astig_x = randn() * 2.0;       % Noticeable primary astigmatism
    c_astig_y = randn() * 1.0;       % Noticeable secondary astigmatism
    c_coma    = randn() * 0.4;       % Minor coma structure
    c_spher   = randn() * 0.3;       % Minor spherical structure
    
    % Combine them to create the final structured wavefront
    wavefront = c_defocus * Z_defocus + ...
                c_astig_x * Z_astig_x + ...
                c_astig_y * Z_astig_y + ...
                c_coma * Z_coma_x + ...
                c_spher * Z_spherical;
    
    % Apply the pupil mask (cut out the wavefront outside the irregular oval)
    wavefront(~pupil_mask) = NaN;
    
    % Plot and save
    figure; 
    surf(X, Y, wavefront, 'EdgeColor', 'none'); 
    view(2); axis image; colormap jet; colorbar;
    title('Biologically Realistic Virtual Eye Wavefront');
    
    save('virtual_eye.mat', 'wavefront', 'pupil_mask', 'X', 'Y');
    % Add this right after save('virtual_eye.mat', ...)
    exportgraphics(gcf, 'virtual_eye_figure.jpg', 'Resolution', 300);
    disp('Saved realistic virtual_eye.mat successfully.');
end