// \a spacing is the distance between Lagrange points on [-1,1].
// RealT spacing = 2. / order[0];
// \a invspc is the inverse of the distance between Lagrange points on [-1, 1].
RealT invspc = order[0] / 2.;

for (int ll = 0; ll < order[0] + 1; ++ll)
{
  basis[ll] = 1.;
  for (int oo = 0; oo < order[0] + 1; ++oo)
  {
    if (oo == ll) { continue; }
    // This formula is in terms of spacing. Since spacing has order[0]
    // for a denominator, it is not always exactly represented with
    // floating-point numbers.
    // basis[ll] *= (rr - (oo * spacing - 1.)) / ((ll - oo) * spacing);

    // This formula is in terms of the inverse of spacing. Since
    // invspc has 2 in the denominator, invspc is always exact.
    basis[ll] *= (rr * invspc - (oo - invspc)) / (ll - oo);
  }
}
