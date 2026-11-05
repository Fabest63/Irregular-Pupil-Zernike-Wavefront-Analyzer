% PROGRAM 1: Generate High-Precision Biological Pupil
function generate_irregular_pupil()
    % 1. Define High-Resolution Grid
    % Increased to 800x800 for precise micro-fluctuations
    N = 800; 
    x = linspace(-1.5, 1.5, N);
    y = linspace(-1.5, 1.5, N);
    [X, Y] = meshgrid(x, y);
    [Theta, Rho] = cart2pol(X, Y);
    
    % 2. Mathematical Modeling of Biological Pupil Features
    R_base = 1.0; % Standard normalized radius
    
    % A. Ellipticity (Slight oval shape, typical in human eyes)
    % 6% oval variation, tilted at a 30-degree angle (pi/6)
    R_oval = 0.06 * cos(2 * Theta - (pi/6)); 
    
    % B. Asymmetry (Egg-shape variation)
    % Makes one side slightly wider, mimicking natural nasal decentration
    R_egg = 0.03 * sin(Theta); 
    
    % C. Sphincter Muscle Waves (Macroscopic folds)
    % The iris muscle naturally creates 5 to 8 subtle waves
    R_muscle = 0.015 * sin(5 * Theta) + 0.010 * cos(8 * Theta + (pi/4));
    
    % D. Pupillary Ruff (Microscopic border irregularities)
    % Generate 30 random points, properly wrapped so the circle connects flawlessly
    num_ruff_points = 30;
    angles = linspace(-pi, pi, num_ruff_points + 1);
    noise_vals = randn(1, num_ruff_points) * 0.008; % Very small amplitude
    noise_vals = [noise_vals, noise_vals(1)];       % Close the loop
    
    % Interpolate the noise smoothly over the entire 2D Theta grid
    R_ruff = reshape(interp1(angles, noise_vals, Theta(:), 'spline'), size(Theta));
    
    % 3. Combine to form the exact biological border
    R_border = R_base + R_oval + R_egg + R_muscle + R_ruff;
    
    % 4. Create Binary Mask (1 inside, 0 outside)
    pupil_mask = Rho <= R_border;
    
    % 5. Plot and Save
    figure('Position', [200, 200, 600, 600], 'Color', 'w');
    
    % Display with a sharp contrast to clearly see the biological border
    imagesc(x, y, pupil_mask); 
    colormap(gray); 
    axis image; 
    axis on;
    title('High-Precision Biological Pupil Model');
    
    % Save data for Program 2 and Program 3
    save('pupil_mask.mat', 'pupil_mask', 'X', 'Y', 'N');
    disp('Saved pupil_mask.mat successfully.');
    
    % Save high-res JPG
    exportgraphics(gcf, 'pupil_mask_figure.jpg', 'Resolution', 300);
end