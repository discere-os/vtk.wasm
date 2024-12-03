// Change variables. rr ∈ [-1, 1] but our basis spans x ∈ [0,1].
// Each Bernstein polynomial is a product of these two monomials
// raised to varying powers:
const RealT rp =        0.5 * (rr + 1.);  // =      x
const RealT rm = 1.0 - (0.5 * (rr + 1.)); // = (1 - x)
const RealT sp =        0.5 * (ss + 1.);  // =      y
const RealT sm = 1.0 - (0.5 * (ss + 1.)); // = (1 - y)

// Allocate arrays of the proper size via a portable macro.
WORKSPACE(RealT, rtmp, order[0] + 1);
WORKSPACE(RealT, stmp, order[1] + 1);

// Compute r-axis Bernstein basis values.
for (int oo = 0; oo < order[0] + 1; ++oo)
{
  rtmp[oo] = binomial(order[0], oo) * pow(rp, oo) * pow(rm, order[0] - oo);
}

// Compute s-axis Bernstein basis values.
for (int pp = 0; pp < order[1] + 1; ++pp)
{
  stmp[pp] = binomial(order[1], pp) * pow(sp, pp) * pow(sm, order[1] - pp);
}

// Compute tensor product of basis values.
int idx = 0;
for (int pp = 0; pp < order[1] + 1; ++pp)
{
  for (int oo = 0; oo < order[0] + 1; ++oo, ++idx)
  {
    basis[idx] = rtmp[oo] * stmp[pp];
  }
}
