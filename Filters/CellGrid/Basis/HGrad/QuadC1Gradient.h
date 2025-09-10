basisGradient[0] = -(1.0 - ss) / 4.0; // ∂/∂r
basisGradient[1] = -(1.0 - rr) / 4.0; // ∂/∂s

basisGradient[2] =  (1.0 - ss) / 4.0; // ∂/∂r
basisGradient[3] = -(1.0 + rr) / 4.0; // ∂/∂s

basisGradient[4] =  (1.0 + ss) / 4.0; // ∂/∂r
basisGradient[5] =  (1.0 + rr) / 4.0; // ∂/∂s

basisGradient[6] = -(1.0 + ss) / 4.0; // ∂/∂r
basisGradient[7] =  (1.0 - rr) / 4.0; // ∂/∂s
