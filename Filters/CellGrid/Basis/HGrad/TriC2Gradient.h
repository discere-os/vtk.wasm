basisGradient[0] = 4.0 * rr + 4.0 * ss - 3.0; // ∂/∂r
basisGradient[1] = 4.0 * rr + 4.0 * ss - 3.0; // ∂/∂s

basisGradient[2] = 4.0 * rr - 1.0; // ∂/∂r
basisGradient[3] = 0.0; // ∂/∂s

basisGradient[4] = 0.0; // ∂/∂r
basisGradient[5] = 4.0 * ss - 1.0; // ∂/∂s

basisGradient[6] = -4.0 * (2.0 * rr + ss - 1.0); // ∂/∂r
basisGradient[7] = -4.0 * rr; // ∂/∂s

basisGradient[8] = 4.0 * ss; // ∂/∂r
basisGradient[9] = 4.0 * rr; // ∂/∂s

basisGradient[10] = -4.0 * ss; // ∂/∂r
basisGradient[11] = -4.0 * (rr + 2.0 * ss - 1.0); // ∂/∂s
