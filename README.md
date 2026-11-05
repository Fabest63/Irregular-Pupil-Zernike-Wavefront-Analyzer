# Irregular-Pupil-Zernike-Wavefront-Analyzer
MATLAB numerical suite developed for my BSc Thesis in Physics (in collaboration with **University of La Laguna** & **Wooptix**). This project addresses the loss of peripheral optical information and modal cross-talk that occurs when standard Zernike polynomials—orthogonal only over the unit disk—are applied to realistic, non-circular biological pupils.

## Key Mathematical & Numerical Features
1. **High-Resolution Biological Pupil Synthesis (`generate_irregular_pupil.m`)**: Models an $800 \times 800$ spatial grid incorporating elliptical tilt (cos(2 \cdot \theta - \pi/6)), nasal decentration asymmetry, iris sphincter harmonic folds, and periodic cubic spline interpolation of stochastic pupillary ruff micro-irregularities.
2. **Stochastic Wavefront Generation (`create_virtual_eye.m`)**: Synthesizes realistic ocular wavefronts combining lower-order (Defocus, Astigmatism) and higher-order (Coma, Spherical) OSA Zernike aberrations weighted via scaled Gaussian distributions.
3. **Explicit Gram-Schmidt Orthonormalization & Clinical Diopter Conversion (`analyze_virtual_eye.m` & `analyze_virtual_eye_circumscribed.m`)**:
   - Computes the first 15 OSA Zernike modes (up to 4th radial order).
   - Performs explicit QR / Gram-Schmidt orthonormalization ($Z = G \cdot R$) over the discrete irregular domain to eliminate modal cross-talk, recovering standard Zernike coefficients via upper-triangular back-substitution ($R^{-1} G^T W$).
   - Benchmarks full-pupil reconstruction against traditional clinical cropping (Maximum Inscribed Circle detected via discrete 2D gradient operators) and converts micron coefficients into clinical sphero-cylindrical prescriptions (Sphere, Cylinder, Axis in Diopters).
4. **Radial-Warping Diffeomorphism (`analyze_virtual_eye_diffeomorphism.m`)**: Constructs a boundary-preserving diffeomorphism $\rho_{\text{diffeo}}(r,\theta) = r / R_{\text{border}}(\theta)$ via angular sorting and periodic linear interpolation, mapping the irregular pupil bijectively onto the unit disk so standard Zernike polynomials retain natural orthogonality.
