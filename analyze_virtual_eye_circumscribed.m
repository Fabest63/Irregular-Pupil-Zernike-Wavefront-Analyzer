% PROGRAM 4: Analyze Virtual Eye (Minimum Circumscribed Circle)
function analyze_virtual_eye_circumscribed()
    % 1. Load Data
    [file, path] = uigetfile('*.mat', 'Select the virtual eye file');
    if isequal(file,0); return; end
    load(fullfile(path, file), 'wavefront', 'pupil_mask', 'X', 'Y');
    
    % =========================================================================
    % 2. Find MINIMUM CIRCUMSCRIBED CIRCLE (Base MATLAB)
    % =========================================================================
    valid_pixels = find(pupil_mask);
    
    % Find the mathematical center of the irregular pupil
    cx = mean(X(valid_pixels));
    cy = mean(Y(valid_pixels));
    
    % Find the maximum distance from the center to the edge 
    r_circum = max(sqrt((X(valid_pixels) - cx).^2 + (Y(valid_pixels) - cy).^2));
    
    % Create a mask of the circumscribed circle 
    circum_circle_area = (X - cx).^2 + (Y - cy).^2 <= r_circum^2;
    
    % Extract just the border line using base MATLAB math (Gradient) instead of bwperim
    [gx, gy] = gradient(double(circum_circle_area));
    circum_outline = (gx ~= 0) | (gy ~= 0);
    
    % Plot the irregular pupil with the Circumscribed boundary
    figure('Position', [200, 200, 600, 600], 'Color', 'w');
    % Pupil is value 1, outline is value 2 for contrast
    imagesc(X(1,:), Y(:,1), pupil_mask + 2*circum_outline); 
    axis image; colormap parula;
    title('Irregular Pupil enclosed in Minimum Circumscribed Circle');
    exportgraphics(gcf, 'circumscribed_circle_figure.jpg', 'Resolution', 300);
    
    % =========================================================================
    % 3. Normalization (Diffeomorphism to the Unit Circumference)
    % =========================================================================
    % Now, rho = 1 occurs exactly at the boundary of the circumscribed circle
    rho = sqrt((X - cx).^2 + (Y - cy).^2) / r_circum;
    theta = atan2(Y - cy, X - cx);
    
    % =========================================================================
    % 4. Build Standard Zernikes (First 15 Modes - up to 4th Order)
    % =========================================================================
    num_modes = 15;
    Z_classic = zeros(length(valid_pixels), num_modes);
    
    R_val = rho(valid_pixels); 
    T_val = theta(valid_pixels);
    
    % Explicit OSA Standard Zernike Definitions
    Z_classic(:,1) = ones(size(R_val));                                      
    Z_classic(:,2) = 2 .* R_val .* sin(T_val);                                 
    Z_classic(:,3) = 2 .* R_val .* cos(T_val);                                 
    Z_classic(:,4) = sqrt(6) .* R_val.^2 .* sin(2.*T_val);                     
    Z_classic(:,5) = sqrt(3) .* (2.*R_val.^2 - 1);                           
    Z_classic(:,6) = sqrt(6) .* R_val.^2 .* cos(2.*T_val);                     
    Z_classic(:,7) = sqrt(8) .* R_val.^3 .* sin(3.*T_val);                     
    Z_classic(:,8) = sqrt(8) .* (3.*R_val.^3 - 2.*R_val) .* sin(T_val);          
    Z_classic(:,9) = sqrt(8) .* (3.*R_val.^3 - 2.*R_val) .* cos(T_val);          
    Z_classic(:,10)= sqrt(8) .* R_val.^3 .* cos(3.*T_val);                     
    Z_classic(:,11)= sqrt(10) .* R_val.^4 .* sin(4.*T_val);                    
    Z_classic(:,12)= sqrt(10) .* (4.*R_val.^4 - 3.*R_val.^2) .* sin(2.*T_val);   
    Z_classic(:,13)= sqrt(5)  .* (6.*R_val.^4 - 6.*R_val.^2 + 1);              
    Z_classic(:,14)= sqrt(10) .* (4.*R_val.^4 - 3.*R_val.^2) .* cos(2.*T_val);   
    Z_classic(:,15)= sqrt(10) .* R_val.^4 .* cos(4.*T_val);                    
    
    W_full = wavefront(valid_pixels);

    % =========================================================================
    % ANALYSIS A: Direct Least Squares Fit (Standard MATLAB solving)
    % =========================================================================
    coeffs_direct = Z_classic \ W_full;
    
    % =========================================================================
    % ANALYSIS B: Your Explicit Gram-Schmidt Method
    % =========================================================================
    G = zeros(size(Z_classic));            
    R_mat = zeros(num_modes, num_modes);   
    
    for i = 1:num_modes
        v = Z_classic(:,i);
        for j = 1:i-1
            proj = G(:,j)' * Z_classic(:,i); 
            v = v - proj * G(:,j);
            R_mat(j, i) = proj; 
        end
        norm_factor = sqrt(v' * v);
        G(:,i) = v / norm_factor;
        R_mat(i, i) = norm_factor;
    end
    
    % 1. Fit in the orthogonal base via Inner Product
    coeffs_GS_orthogonal = G' * W_full; 
    
    % 2. Transform back to Standard Zernike base
    coeffs_GS_standard = R_mat \ coeffs_GS_orthogonal;
    
    % =========================================================================
    % OUTPUT: Zernike Coefficient Table
    % =========================================================================
    z_names = {
        'Piston', 'Tilt Y', 'Tilt X', 'Oblique Astigmatism', ...
        'Defocus', 'Vertical Astigmatism', 'Vertical Trefoil', ...
        'Vertical Coma', 'Horizontal Coma', 'Oblique Trefoil', ...
        'Oblique Tetrafoil', 'Sec. Oblique Astigmatism', ...
        'Spherical Aberration', 'Sec. Vertical Astigmatism', 'Vertical Tetrafoil'
    };
    
    fprintf('\n===============================================================================\n');
    fprintf('           CIRCUMSCRIBED ZERNIKE COEFFICIENT ANALYSIS\n');
    fprintf('===============================================================================\n');
    fprintf('%-5s | %-26s | %-16s | %-16s\n', 'Idx', 'Aberration Name', 'Explicit GS', 'Direct L.S.');
    fprintf('-------------------------------------------------------------------------------\n');
    for i = 1:num_modes
        fprintf(' Z%-3d | %-26s | %16.4f | %16.4f\n', i, z_names{i}, coeffs_GS_standard(i), coeffs_direct(i));
    end
    fprintf('===============================================================================\n\n');
    
    % =========================================================================
    % OUTPUT: Clinical Glasses Prescription (Diopters)
    % =========================================================================
    R_mm = 3.0; 
    
    Sph_power = (-4 * sqrt(3) * coeffs_GS_standard(5)) / (R_mm^2);
    Cyl_power = (-4 * sqrt(6) * sqrt(coeffs_GS_standard(6)^2 + coeffs_GS_standard(4)^2)) / (R_mm^2);
    Axis = 0.5 * atan2(coeffs_GS_standard(4), coeffs_GS_standard(6)) * (180/pi);
    if Axis < 0; Axis = Axis + 180; end
    
    fprintf('===============================================================================\n');
    fprintf('                  FINAL GLASSES PRESCRIPTION (DIOPTERS)\n');
    fprintf('===============================================================================\n');
    fprintf('%-20s | %-15s | %-15s | %-15s\n', 'Method', 'Sphere (SPH)', 'Cylinder (CYL)', 'Axis');
    fprintf('-------------------------------------------------------------------------------\n');
    fprintf('%-20s | %15.2f | %15.2f | %15.0f deg\n', 'Gram-Schmidt Full', Sph_power, Cyl_power, Axis);
    fprintf('===============================================================================\n\n');
    
    % =========================================================================
    % VERIFICATION: Wavefront Reconstruction Proof
    % =========================================================================
    W_reconstructed = Z_classic * coeffs_GS_standard;
    
    residual_error = W_full - W_reconstructed;
    rms_error = sqrt(mean(residual_error.^2));
    
    disp('--- Verification Results ---');
    disp(['RMS Error between Original and Reconstructed: ', num2str(rms_error)]);
    
    Reconstructed_Map = nan(size(pupil_mask));
    Reconstructed_Map(valid_pixels) = W_reconstructed;
    
    Error_Map = nan(size(pupil_mask));
    Error_Map(valid_pixels) = residual_error;
    
    figure('Position', [100, 100, 1200, 400]);
    min_val = min(wavefront(:));
    max_val = max(wavefront(:));
    
    subplot(1,3,1);
    surf(X, Y, wavefront, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Original Wavefront'); clim([min_val max_val]);
    
    subplot(1,3,2);
    surf(X, Y, Reconstructed_Map, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Reconstructed (Std Zernikes)'); clim([min_val max_val]);
    
    subplot(1,3,3);
    surf(X, Y, Error_Map, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Residual Error'); clim([min_val max_val]); colorbar;
    
    exportgraphics(gcf, 'reconstruction_proof.jpg', 'Resolution', 300);
end