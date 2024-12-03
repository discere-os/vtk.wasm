// Change variables. rr, ss, tt ∈ [-1, 1] but our basis spans x, y, z ∈ [0,1].
// Each Bernstein polynomial is a product of these two monomials
// raised to varying powers:
const RealT rp =        0.5 * (rr + 1.);  // =      x
const RealT rm = 1.0 - (0.5 * (rr + 1.)); // = (1 - x)
const RealT sp =        0.5 * (ss + 1.);  // =      y
const RealT sm = 1.0 - (0.5 * (ss + 1.)); // = (1 - y)
const RealT tp =        0.5 * (tt + 1.);  // =      z
const RealT tm = 1.0 - (0.5 * (tt + 1.)); // = (1 - z)

WORKSPACE(RealT, rtmp, order[0] + 1);
WORKSPACE(RealT, drtmp, order[0] + 1);
if (order[0] <= 0)
{
  rtmp[0] = 0;
  drtmp[0] = 0;
}
else
{
  for (int oo = 0; oo <= order[0]; ++oo)
  {
    rtmp[oo] = binomial(order[0], oo) * pow(rp, oo) * pow(rm, order[0] - oo);
    // ∂/∂r b_{n,k}(r) = n * (b_{n-1,k-1}(r) - b_{n-1,k}(r))
    //                        ---- t1 -----    ---- t2 -----
    RealT t1 = (oo == 0        ? 0. : binomial(order[0] - 1, oo - 1) * pow(rp, oo - 1) * pow(rm, order[0] - oo));
    RealT t2 = (oo >= order[0] ? 0. : binomial(order[0] - 1, oo    ) * pow(rp, oo    ) * pow(rm, order[0] - 1 - oo));
    drtmp[oo] = order[0] * (t1 - t2); // ∂/∂r
  }
}

WORKSPACE(RealT, stmp, order[1] + 1);
WORKSPACE(RealT, dstmp, order[1] + 1);
if (order[1] <= 0)
{
  stmp[0] = 0;
  dstmp[0] = 0;
}
else
{
  for (int pp = 0; pp <= order[1]; ++pp)
  {
    stmp[pp] = binomial(order[1], pp) * pow(sp, pp) * pow(sm, order[1] - pp);
    // ∂/∂s b_{n,k}(s) = n * (b_{n-1,k-1}(s) - b_{n-1,k}(s))
    //                        ---- t1 -----    ---- t2 -----
    RealT t1 = (pp == 0        ? 0. : binomial(order[1] - 1, pp - 1) * pow(sp, pp - 1) * pow(sm, order[1] - pp));
    RealT t2 = (pp >= order[1] ? 0. : binomial(order[1] - 1, pp    ) * pow(sp, pp    ) * pow(sm, order[1] - 1 - pp));
    dstmp[pp] = order[1] * (t1 - t2); // ∂/∂s
  }
}

WORKSPACE(RealT, ttmp, order[2] + 1);
WORKSPACE(RealT, dttmp, order[2] + 1);
if (order[2] <= 0)
{
  ttmp[0] = 0;
  dttmp[0] = 0;
}
else
{
  for (int qq = 0; qq <= order[2]; ++qq)
  {
    ttmp[qq] = binomial(order[2], qq) * pow(tp, qq) * pow(tm, order[2] - qq);
    // ∂/∂t b_{n,k}(t) = n * (b_{n-1,k-1}(t) - b_{n-1,k}(t))
    //                        ---- t1 -----    ---- t2 -----
    RealT t1 = (qq == 0        ? 0. : binomial(order[2] - 1, qq - 1) * pow(tp, qq - 1) * pow(tm, order[2] - qq));
    RealT t2 = (qq >= order[2] ? 0. : binomial(order[2] - 1, qq    ) * pow(tp, qq    ) * pow(tm, order[2] - 1 - qq));
    dttmp[qq] = order[2] * (t1 - t2); // ∂/∂t
  }
}

int idx = 0;
for (int qq = 0; qq <= order[2]; ++qq)
{
  for (int pp = 0; pp <= order[1]; ++pp)
  {
    for (int oo = 0; oo <= order[0]; ++oo)
    {
      // Store a 3-tuple for each degree of freedom: (∂/∂r, ∂/∂s, ∂/∂t)
      basisGradient[idx++] = drtmp[oo] *  stmp[pp] *  ttmp[qq];
      basisGradient[idx++] =  rtmp[oo] * dstmp[pp] *  ttmp[qq];
      basisGradient[idx++] =  rtmp[oo] *  stmp[pp] * dttmp[qq];
    }
  }
}
