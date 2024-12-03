// \a spacing is the distance between Lagrange points on [-1, 1].
RealT spacingR = 2. / order[0];
RealT spacingS = 2. / order[1];
// \a invspc is the inverse of the distance between Lagrange points on [-1, 1].
RealT invspcR = order[0] / 2.;
RealT invspcS = order[1] / 2.;

WORKSPACE(RealT, rtmp, order[0] + 1);
WORKSPACE(RealT, stmp, order[1] + 1);
WORKSPACE(RealT, drtmp, order[0] + 1);
WORKSPACE(RealT, dstmp, order[1] + 1);

// Compute basis and derivative along the R axis.
for (int ll = 0; ll <= order[0]; ++ll)
{
  RealT termSum = 0.;
  for (int kk = 0; kk <= order[0]; ++kk)
  {
    // This is the same as EdgeCnGradient:
    if (kk == ll) { continue; }
    // Each term is a a simple monomial
    RealT basis = (order[0] % 2 ? -1 : 1) * invspcR / (kk - ll);
    for (int ii = 0; ii <= order[0]; ++ii)
    {
      if (ii == kk || ii == ll) { continue; }
      basis *= (rr - (ii * spacingR - 1.)) * invspcR / (ii - ll);
    }
    termSum += basis;
    // This is the same as EdgeCnBasis:
    rtmp[ll] *= (rr * invspcR - (kk - invspcR)) / (ll - kk);
  }
  drtmp[ll] = termSum;
}

// Compute basis and derivative along the R axis.
for (int mm = 0; mm <= order[1]; ++mm)
{
  RealT termSum = 0.;
  for (int kk = 0; kk <= order[1]; ++kk)
  {
    // This is the same as EdgeCnGradient:
    if (kk == mm) { continue; }
    // Each term is a a simple monomial
    RealT basis = (order[1] % 2 ? -1 : 1) * invspcS / (kk - mm);
    for (int ii = 0; ii <= order[1]; ++ii)
    {
      if (ii == kk || ii == mm) { continue; }
      basis *= (ss - (ii * spacingS - 1.)) * invspcS / (ii - mm);
    }
    termSum += basis;
    // This is the same as EdgeCnBasis:
    stmp[mm] *= (ss * invspcS - (kk - invspcS)) / (mm - kk);
  }
  dstmp[mm] = termSum;
}

// Compute the tensor product of basis derivatives as tuples of (∂/∂r, ∂/∂s):
int idx = 0;
for (int mm = 0; mm <= order[1]; ++mm)
{
  for (int ll = 0; ll <= order[0]; ++ll)
  {
    basisGradient[idx++] = drtmp[ll] *  stmp[mm]; // ∂/∂r
    basisGradient[idx++] =  rtmp[ll] * dstmp[mm]; // ∂/∂s
    basisGradient[idx++] = 0.;                    // ∂/∂t
  }
}
