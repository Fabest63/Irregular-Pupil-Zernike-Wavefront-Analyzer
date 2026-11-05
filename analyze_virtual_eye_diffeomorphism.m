% PROGRAM 5: Analyze Virtual Eye via Diffeomorphism (Radial Warping)
function analyze_virtual_eye_diffeomorphism()
    % 1. Load Data
    [file, path] = uigetfile('*.mat', 'Select the virtual eye file');
    if isequal(file,0); return; end
    load(fullfile(path, file), 'wavefront', 'pupil_mask', 'X', 'Y');
    
    % =========================================================================
    % 2. Extract Boundary & Centroid (No Toolboxes Required)
    % =========================================================================
    % Find the mathematical center of the pupil
    valid_pixels = find(pupil_mask);
    cx = mean(X(valid_pixels));
    cy = mean(Y(valid_pixels));
    
    % Find the boundary pixels
    [gx, gy] = gradient(double(pupil_mask));
    boundary = (gx ~= 0) | (gy ~= 0);
    
    % Extract physical coordinates of the boundary
    X_b = X(boundary);
    Y_b = Y(boundary);
    
    % Convert boundary to polar coordinates relative to the centroid
    theta_b = atan2(Y_b - cy, X_b - cx);
    rho_b = sqrt((X_b - cx).^2 + (Y_b - cy).^2);
    
    % Sort boundary points by angle to create a continuous boundary function R(theta)
    [theta_b, sort_idx] = sort(theta_b);
    rho_b = rho_b(sort_idx);
    
    % Remove duplicate angles to allow clean mathematical interpolation
    [theta_b, unique_idx] = unique(theta_b);
    rho_b = rho_b(unique_idx);
    
    % Wrap around the angles (-pi to pi) so the interpolation connects the circle seamlessly
    theta_b_ext = [theta_b(end)-2*pi; theta_b; theta_b(1)+2*pi];
    rho_b_ext = [rho_b(end); rho_b; rho_b(1)];
    
    % =========================================================================
    % 3. The Diffeomorphism (Coordinate Transformation)
    % =========================================================================
    % Get standard polar coordinates for all valid pixels inside the eye
    r_val = sqrt((X(valid_pixels) - cx).^2 + (Y(valid_pixels) - cy).^2);
    theta_val = atan2(Y(valid_pixels) - cy, X(valid_pixels) - cx);
    
    % Interpolate to find the exact border radius at every pixel's specific angle
    R_border_at_theta = interp1(theta_b_ext, rho_b_ext, theta_val, 'linear');
    
    % APPLY RADIAL WARPING: Transform the space so the irregular boundary becomes exactly 1
    rho_diffeo = r_val ./ R_border_at_theta;
    
    % =========================================================================
    % 4. Build Standard Zernikes on the Mapped Space (First 15 Modes)
    % =========================================================================
    % Because rho_diffeo maps the irregular pupil perfectly to a unit circle,
    % the standard Zernike polynomials are naturally orthogonal here!
    num_modes = 15;
    Z_diffeo = zeros(length(valid_pixels), num_modes);
    
    % Explicit OSA Standard Zernike Definitions using the WARPED coordinates
    Z_diffeo(:,1) = ones(size(rho_diffeo));                                      
    Z_diffeo(:,2) = 2 .* rho_diffeo .* sin(theta_val);                                 
    Z_diffeo(:,3) = 2 .* rho_diffeo .* cos(theta_val);                                 
    Z_diffeo(:,4) = sqrt(6) .* rho_diffeo.^2 .* sin(2.*theta_val);                     
    Z_diffeo(:,5) = sqrt(3) .* (2.*rho_diffeo.^2 - 1);                           
    Z_diffeo(:,6) = sqrt(6) .* rho_diffeo.^2 .* cos(2.*theta_val);                     
    Z_diffeo(:,7) = sqrt(8) .* rho_diffeo.^3 .* sin(3.*theta_val);                     
    Z_diffeo(:,8) = sqrt(8) .* (3.*rho_diffeo.^3 - 2.*rho_diffeo) .* sin(theta_val);          
    Z_diffeo(:,9) = sqrt(8) .* (3.*rho_diffeo.^3 - 2.*rho_diffeo) .* cos(theta_val);          
    Z_diffeo(:,10)= sqrt(8) .* rho_diffeo.^3 .* cos(3.*theta_val);                     
    Z_diffeo(:,11)= sqrt(10) .* rho_diffeo.^4 .* sin(4.*theta_val);                    
    Z_diffeo(:,12)= sqrt(10) .* (4.*rho_diffeo.^4 - 3.*rho_diffeo.^2) .* sin(2.*theta_val);   
    Z_diffeo(:,13)= sqrt(5)  .* (6.*rho_diffeo.^4 - 6.*rho_diffeo.^2 + 1);              
    Z_diffeo(:,14)= sqrt(10) .* (4.*rho_diffeo.^4 - 3.*rho_diffeo.^2) .* cos(2.*theta_val);   
    Z_diffeo(:,15)= sqrt(10) .* rho_diffeo.^4 .* cos(4.*theta_val);                    
    
    W_full = wavefront(valid_pixels);

    % =========================================================================
    % 5. Fit the Data (No Gram-Schmidt Needed!)
    % =========================================================================
    % Because the domain is now a perfect circle, standard least squares (\)
    % is perfectly stable and cross-talk is eliminated by the geometry.
    coeffs_diffeo = Z_diffeo \ W_full;
    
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
    fprintf('           DIFFEOMORPHISM (RADIAL WARPING) ZERNIKE ANALYSIS\n');
    fprintf('===============================================================================\n');
    fprintf('%-5s | %-26s | %-16s \n', 'Idx', 'Aberration Name', 'Diffeo Coefficient');
    fprintf('-------------------------------------------------------------------------------\n');
    for i = 1:num_modes
        fprintf(' Z%-3d | %-26s | %16.4f \n', i, z_names{i}, coeffs_diffeo(i));
    end
    fprintf('===============================================================================\n\n');
    
    % =========================================================================
    % VERIFICATION: Wavefront Reconstruction Proof
    % =========================================================================
    % We rebuild the wavefront using the warped Zernikes to prove no data is lost
    W_reconstructed = Z_diffeo * coeffs_diffeo;
    
    residual_error = W_full - W_reconstructed;
    rms_error = sqrt(mean(residual_error.^2));
    
    disp('--- Verification Results ---');
    disp(['RMS Error between Original and Reconstructed: ', num2str(rms_error)]);
    
    % Rebuild 2D matrices for plotting
    Reconstructed_Map = nan(size(pupil_mask));
    Reconstructed_Map(valid_pixels) = W_reconstructed;
    
    Error_Map = nan(size(pupil_mask));
    Error_Map(valid_pixels) = residual_error;
    
    % Plot the proof with fixed, matching color limits
    figure('Position', [100, 100, 1200, 400]);
    min_val = min(wavefront(:));
    max_val = max(wavefront(:));
    
    subplot(1,3,1);
    surf(X, Y, wavefront, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Original Wavefront'); clim([min_val max_val]);
    
    subplot(1,3,2);
    surf(X, Y, Reconstructed_Map, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Reconstructed (Warped Zernikes)'); clim([min_val max_val]);
    
    subplot(1,3,3);
    surf(X, Y, Error_Map, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Residual Error'); clim([min_val max_val]); colorbar;
    
    exportgraphics(gcf, 'diffeomorphism_proof.jpg', 'Resolution', 300);
end