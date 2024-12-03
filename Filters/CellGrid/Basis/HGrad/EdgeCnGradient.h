// \a spacing is the distance between Lagrange points on [-1, 1].
RealT spacing = 2. / order[0];
// \a invspc is the inverse of the distance between Lagrange points on [-1, 1].
RealT invspc = order[0] / 2.;

// For each basis function, compute its derivative.
for (int ll = 0; ll <= order[0]; ++ll)
{
  // The derivative is a sum of terms:
  RealT termSum = 0.;
  for (int kk = 0; kk <= order[0]; ++kk)
  {
    if (kk == ll) { continue; }
    // Each term is a a simple monomial
    RealT basis = (order[0] % 2 ? -1 : 1) * invspc / (kk - ll);
    for (int ii = 0; ii <= order[0]; ++ii)
    {
      if (ii == kk || ii == ll) { continue; }
      basis *= (rr - (ii * spacing - 1.)) * invspc / (ii - ll);
    }
    termSum += basis;
  }
  basisGradient[3 * ll] = termSum; // ∂/∂r
  basisGradient[3 * ll + 1] = 0;   // ∂/∂s
  basisGradient[3 * ll + 2] = 0;   // ∂/∂t
}
