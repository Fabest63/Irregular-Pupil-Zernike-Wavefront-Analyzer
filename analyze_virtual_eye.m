% PROGRAM 3: Analyze Virtual Eye (15 Modes, Explicit Gram-Schmidt & Clinical Table)
function analyze_virtual_eye()
    % 1. Load Data
    [file, path] = uigetfile('*.mat', 'Select the virtual eye file');
    if isequal(file,0); return; end
    load(fullfile(path, file), 'wavefront', 'pupil_mask', 'X', 'Y');
    
    % 2. Find Maximum Inscribed Circle
    [gx, gy] = gradient(double(pupil_mask));
    boundary = (gx ~= 0) | (gy ~= 0);
    [bound_y, bound_x] = find(boundary);
    
    [in_y, in_x] = find(pupil_mask);
    max_radius_sq = 0;
    cx_px = 1; cy_px = 1;
    
    for i = 1:3:length(in_x)
        dists_sq = (bound_x - in_x(i)).^2 + (bound_y - in_y(i)).^2;
        min_d = min(dists_sq);
        if min_d > max_radius_sq
            max_radius_sq = min_d;
            cx_px = in_x(i);
            cy_px = in_y(i);
        end
    end
    max_inscribed_px = sqrt(max_radius_sq);
    
    dx = X(1,2) - X(1,1);
    r_inscribed = max_inscribed_px * dx;
    cx = X(1, cx_px);
    cy = Y(cy_px, 1);
    
    inscribed_circle = (X - cx).^2 + (Y - cy).^2 <= r_inscribed^2;
    
    % 3. Normalizations 
    % A. Inscribed Circle Normalization
    rho_in = sqrt((X - cx).^2 + (Y - cy).^2) / r_inscribed;
    theta_in = atan2(Y - cy, X - cx);
    
    % B. Full Irregular Figure Normalization
    r_max = max(sqrt(X(pupil_mask).^2 + Y(pupil_mask).^2));
    rho_full = sqrt(X.^2 + Y.^2) / r_max;
    theta_full = atan2(Y, X);
    
    % 4. Build Standard Zernikes (First 15 Modes - up to 4th Order)
    num_modes = 15;
    valid_pixels = find(pupil_mask);
    
    Z_in = zeros(length(valid_pixels), num_modes);
    Z_full = zeros(length(valid_pixels), num_modes);
    
    R_in = rho_in(valid_pixels); T_in = theta_in(valid_pixels);
    R_f = rho_full(valid_pixels); T_f = theta_full(valid_pixels);
    
    % --- Populate Inscribed Base ---
    Z_in(:,1) = ones(size(R_in));                                      
    Z_in(:,2) = 2 .* R_in .* sin(T_in);                                 
    Z_in(:,3) = 2 .* R_in .* cos(T_in);                                 
    Z_in(:,4) = sqrt(6) .* R_in.^2 .* sin(2.*T_in);                     
    Z_in(:,5) = sqrt(3) .* (2.*R_in.^2 - 1);                           
    Z_in(:,6) = sqrt(6) .* R_in.^2 .* cos(2.*T_in);                     
    Z_in(:,7) = sqrt(8) .* R_in.^3 .* sin(3.*T_in);                     
    Z_in(:,8) = sqrt(8) .* (3.*R_in.^3 - 2.*R_in) .* sin(T_in);          
    Z_in(:,9) = sqrt(8) .* (3.*R_in.^3 - 2.*R_in) .* cos(T_in);          
    Z_in(:,10)= sqrt(8) .* R_in.^3 .* cos(3.*T_in);                     
    Z_in(:,11)= sqrt(10) .* R_in.^4 .* sin(4.*T_in);                    
    Z_in(:,12)= sqrt(10) .* (4.*R_in.^4 - 3.*R_in.^2) .* sin(2.*T_in);   
    Z_in(:,13)= sqrt(5)  .* (6.*R_in.^4 - 6.*R_in.^2 + 1);              
    Z_in(:,14)= sqrt(10) .* (4.*R_in.^4 - 3.*R_in.^2) .* cos(2.*T_in);   
    Z_in(:,15)= sqrt(10) .* R_in.^4 .* cos(4.*T_in);                    

    % --- Populate Full Figure Base ---
    Z_full(:,1) = ones(size(R_f));                                      
    Z_full(:,2) = 2 .* R_f .* sin(T_f);                                 
    Z_full(:,3) = 2 .* R_f .* cos(T_f);                                 
    Z_full(:,4) = sqrt(6) .* R_f.^2 .* sin(2.*T_f);                     
    Z_full(:,5) = sqrt(3) .* (2.*R_f.^2 - 1);                           
    Z_full(:,6) = sqrt(6) .* R_f.^2 .* cos(2.*T_f);                     
    Z_full(:,7) = sqrt(8) .* R_f.^3 .* sin(3.*T_f);                     
    Z_full(:,8) = sqrt(8) .* (3.*R_f.^3 - 2.*R_f) .* sin(T_f);          
    Z_full(:,9) = sqrt(8) .* (3.*R_f.^3 - 2.*R_f) .* cos(T_f);          
    Z_full(:,10)= sqrt(8) .* R_f.^3 .* cos(3.*T_f);                     
    Z_full(:,11)= sqrt(10) .* R_f.^4 .* sin(4.*T_f);                    
    Z_full(:,12)= sqrt(10) .* (4.*R_f.^4 - 3.*R_f.^2) .* sin(2.*T_f);   
    Z_full(:,13)= sqrt(5)  .* (6.*R_f.^4 - 6.*R_f.^2 + 1);              
    Z_full(:,14)= sqrt(10) .* (4.*R_f.^4 - 3.*R_f.^2) .* cos(2.*T_f);   
    Z_full(:,15)= sqrt(10) .* R_f.^4 .* cos(4.*T_f);                    
    
    % =========================================================================
    % ANALYSIS A: The "Clinical Cropped" Method (Inscribed Circle)
    % =========================================================================
    inscribed_idx = find(inscribed_circle(valid_pixels));
    W_inscribed = wavefront(valid_pixels(inscribed_idx));
    
    % Standard least squares fit over the perfect circle
    coeffs_circle = Z_in(inscribed_idx, :) \ W_inscribed;
    
    % =========================================================================
    % ANALYSIS B: The Full Irregular Method (Explicit Gram-Schmidt)
    % =========================================================================
    G = zeros(size(Z_full));               % New Orthonormal Basis
    R_mat = zeros(num_modes, num_modes);   % Transformation Matrix
    
    for i = 1:num_modes
        v = Z_full(:,i);
        for j = 1:i-1
            proj = G(:,j)' * Z_full(:,i); 
            v = v - proj * G(:,j);
            R_mat(j, i) = proj; 
        end
        norm_factor = sqrt(v' * v);
        G(:,i) = v / norm_factor;
        R_mat(i, i) = norm_factor;
    end
    
    W_full = wavefront(valid_pixels);
    
    % 1. Fit in the orthogonal base
    coeffs_GS = G' * W_full; 
    
    % 2. Transform back to Standard Zernike base
    coeffs_standard_full = R_mat \ coeffs_GS;
    
    % =========================================================================
    % OUTPUT: Clinical Comparative Table
    % =========================================================================
    z_names = {
        'Piston', 'Tilt Y', 'Tilt X', 'Oblique Astigmatism', ...
        'Defocus', 'Vertical Astigmatism', 'Vertical Trefoil', ...
        'Vertical Coma', 'Horizontal Coma', 'Oblique Trefoil', ...
        'Oblique Tetrafoil', 'Sec. Oblique Astigmatism', ...
        'Spherical Aberration', 'Sec. Vertical Astigmatism', 'Vertical Tetrafoil'
    };
    
    fprintf('\n===============================================================================\n');
    fprintf('                  CLINICAL ZERNIKE COEFFICIENT COMPARISON\n');
    fprintf('===============================================================================\n');
    fprintf('%-5s | %-26s | %-16s | %-16s\n', 'Idx', 'Aberration Name', 'Full Eye (Yours)', 'Inscribed (Clinic)');
    fprintf('-------------------------------------------------------------------------------\n');
    for i = 1:num_modes
        fprintf(' Z%-3d | %-26s | %16.4f | %16.4f\n', i, z_names{i}, coeffs_standard_full(i), coeffs_circle(i));
    end
    fprintf('===============================================================================\n\n');

    % =========================================================================
    % CLINICAL PRESCRIPTION GENERATOR (DIOPTERS)
    % =========================================================================
    % To convert Zernike microns to Diopters, we need the physical radius of the pupils in mm
    % For this simulation, we will assume the full eye radius is 3.0 mm
    R_full_mm = 3.0; 
    R_inscribed_mm = R_full_mm * (r_inscribed / r_max); % Scale the inscribed radius proportionally
    
    % FORMULAS FOR DIOPTERS
    % Defocus Power (Sphere Equivalent) = -4 * sqrt(3) * Z_defocus / R^2
    % Astigmatism Power (Cylinder) = -4 * sqrt(6) * sqrt(Z_astigX^2 + Z_astigY^2) / R^2
    % Axis = 0.5 * atan2(Z_astigY, Z_astigX) * (180/pi)
    
    % 1. Calculate for the FULL EYE (using your larger coefficients and larger radius)
    Sph_full = (-4 * sqrt(3) * coeffs_standard_full(5)) / (R_full_mm^2);
    Cyl_full = (-4 * sqrt(6) * sqrt(coeffs_standard_full(6)^2 + coeffs_standard_full(4)^2)) / (R_full_mm^2);
    Axis_full = 0.5 * atan2(coeffs_standard_full(4), coeffs_standard_full(6)) * (180/pi);
    if Axis_full < 0; Axis_full = Axis_full + 180; end % Keep axis between 0 and 180
    
    % 2. Calculate for the CLINIC (using smaller coefficients and smaller radius)
    Sph_circ = (-4 * sqrt(3) * coeffs_circle(5)) / (R_inscribed_mm^2);
    Cyl_circ = (-4 * sqrt(6) * sqrt(coeffs_circle(6)^2 + coeffs_circle(4)^2)) / (R_inscribed_mm^2);
    Axis_circ = 0.5 * atan2(coeffs_circle(4), coeffs_circle(6)) * (180/pi);
    if Axis_circ < 0; Axis_circ = Axis_circ + 180; end
    
    fprintf('\n===============================================================================\n');
    fprintf('                  FINAL GLASSES PRESCRIPTION (DIOPTERS)\n');
    fprintf('===============================================================================\n');
    fprintf('%-20s | %-15s | %-15s | %-15s\n', 'Method', 'Sphere (SPH)', 'Cylinder (CYL)', 'Axis');
    fprintf('-------------------------------------------------------------------------------\n');
    fprintf('%-20s | %15.2f | %15.2f | %15.0f deg\n', 'Full Eye (Yours)', Sph_full, Cyl_full, Axis_full);
    fprintf('%-20s | %15.2f | %15.2f | %15.0f deg\n', 'Inscribed (Clinic)', Sph_circ, Cyl_circ, Axis_circ);
    fprintf('===============================================================================\n\n');
    
    % =========================================================================
    % VERIFICATION: Wavefront Reconstruction Proof
    % =========================================================================
    W_reconstructed = Z_full * coeffs_standard_full;
    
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
    title('Reconstructed (Std Zernikes)'); clim([min_val max_val]);
    
    subplot(1,3,3);
    surf(X, Y, Error_Map, 'EdgeColor', 'none'); view(2); axis image; colormap jet; 
    title('Residual Error'); clim([min_val max_val]); colorbar;
    
    exportgraphics(gcf, 'reconstruction_proof.jpg', 'Resolution', 300);
end