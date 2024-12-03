// Change variables. rr ∈ [-1, 1] but our basis spans x ∈ [0,1].
// Each Bernstein polynomial is a product of these two monomials
// raised to varying powers:
const RealT rp =        0.5 * (rr + 1.);  // =      x
const RealT rm = 1.0 - (0.5 * (rr + 1.)); // = (1 - x)

if (order[0] <= 0)
{
  basisGradient[0] = 0;
  basisGradient[1] = 0;
  basisGradient[2] = 0;
}
else
{
  for (int oo = 0; oo <= order[0]; ++oo)
  {
    // ∂/∂r b_{n,k}(r) = n * (b_{n-1,k-1}(r) - b_{n-1,k}(r))
    RealT t1 = (oo == 0        ? 0. : binomial(order[0] - 1, oo - 1) * pow(rp, oo - 1) * pow(rm, order[0] - oo));
    RealT t2 = (oo >= order[0] ? 0. : binomial(order[0] - 1, oo    ) * pow(rp, oo    ) * pow(rm, order[0] - 1 - oo));
    basisGradient[3 * oo    ] = order[0] * (t1 - t2); // ∂/∂r
    // basisGradient[3 * oo + 1] = 0.; // ∂/∂s = 0
    // basisGradient[3 * oo + 2] = 0.; // ∂/∂t = 0
  }
}
