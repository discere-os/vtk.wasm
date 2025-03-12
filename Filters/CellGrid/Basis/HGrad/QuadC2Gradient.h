basisGradient[0] = (-0.25 + 0.5 * rr) * (-1. + ss) * ss; // ∂/∂r
basisGradient[1] = (-1.0 + rr) * rr * (-0.25 + 0.5 * ss); // ∂/∂s

basisGradient[2] = (0.25 + 0.5 * rr) * (-1. + ss) * ss; // ∂/∂r
basisGradient[3] = rr * (1. + rr) * (-0.25 + 0.5 * ss); // ∂/∂s

basisGradient[4] = (0.25 + 0.5 * rr) * ss * (1. + ss); // ∂/∂r
basisGradient[5] = rr * (1. + rr) * (0.25 + 0.5 * ss); // ∂/∂s

basisGradient[6] = (-0.25 + 0.5 * rr) * ss * (1. + ss); // ∂/∂r
basisGradient[7] = (-1. + rr) * rr * (0.25 + 0.5 * ss); // ∂/∂s

basisGradient[8] = rr * (1.0 - ss) * ss; // ∂/∂r
basisGradient[9] = 0.5 * (1.0 - rr) * (1.0 + rr) * (-1.0 + 2.0 * ss); // ∂/∂s

basisGradient[10] = 0.5 * (1.0 - ss) * (1.0 + ss) * (1.0 + 2.0 * rr); // ∂/∂r
basisGradient[11] = -rr * (1.0 + rr) * ss; // ∂/∂s

basisGradient[12] = -ss * (1.0 + ss) * rr; // ∂/∂r
basisGradient[13] = 0.5 * (1.0 - rr) * (1.0 + rr) * (1.0 + 2.0 * ss); // ∂/∂s

basisGradient[14] = 0.5 * (1.0 - ss) * (1.0 + ss) * (-1.0 + 2.0 * rr); // ∂/∂r
basisGradient[15] = (1.0 - rr) * rr * ss; // ∂/∂s

basisGradient[16] = -2.0 * (1.0 - ss) * (1.0 + ss) * rr; // ∂/∂r
basisGradient[17] = -2.0 * (1.0 - rr) * (1.0 + rr) * ss; // ∂/∂s
