// \a invspc{R,S,T} is the inverse of the spacing between Lagrange points on [-1, 1].
RealT invspcR = order[0] / 2.;
RealT invspcS = order[1] / 2.;
RealT invspcT = order[2] / 2.;

WORKSPACE(RealT, rtmp, order[0] + 1);
WORKSPACE(RealT, stmp, order[1] + 1);
WORKSPACE(RealT, ttmp, order[2] + 1);

for (int ll = 0; ll <= order[0]; ++ll)
{
  rtmp[ll] = 1.;
  for (int oo = 0; oo <= order[0]; ++oo)
  {
    if (oo == ll) { continue; }
    // This is the same as EdgeCnBasis:
    rtmp[ll] *= (rr * invspcR - (oo - invspcR)) / (ll - oo);
  }
}

for (int mm = 0; mm <= order[1]; ++mm)
{
  stmp[mm] = 1.;
  for (int oo = 0; oo <= order[1]; ++oo)
  {
    if (oo == mm) { continue; }
    // This is the same as EdgeCnBasis:
    stmp[mm] *= (ss * invspcS - (oo - invspcS)) / (mm - oo);
  }
}

for (int nn = 0; nn <= order[2]; ++nn)
{
  ttmp[nn] = 1.;
  for (int oo = 0; oo <= order[2]; ++oo)
  {
    if (oo == nn) { continue; }
    // This is the same as EdgeCnBasis:
    ttmp[nn] *= (tt * invspcT - (oo - invspcT)) / (nn - oo);
  }
}

// Compute the tensor product of the 1-dimension basis functions:
int idx = 0;
for (int nn = 0; nn <= order[2]; ++nn)
{
  for (int mm = 0; mm <= order[1]; ++mm)
  {
    for (int ll = 0; ll <= order[0]; ++ll)
    {
      basis[idx++] = rtmp[ll] * stmp[mm] * ttmp[nn];
    }
  }
}
