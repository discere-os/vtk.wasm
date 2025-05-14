#include <iostream>
#include <array>
#include <vector>

#include <cmath>
#include <fstream>
#include <string>

#include <Eigen/Eigen>
#include <Eigen/Dense>
#include <Eigen/SVD>
#include <LBFGSB.h>

using namespace LBFGSpp;

using RealT = double;

// clang-format off
static std::vector<RealT> bx{
                      1,
                    1,  1,
                  1,  2,  1,
                1,  3,  3,   1,
              1,  4,  6,   4,   1,
            1,  5, 10,  10 ,  5  , 1,
          1,  6, 15,  20,  15,   6,   1,
       1,  7, 21,  35,  35,  21,   7,   1,
     1,  8, 28,  56,  70,  56,  28,   8,  1,
   1,  9, 36,  84, 126, 126,  84,  36,  9,  1,
  1, 10, 45, 120, 210, 252, 210, 120, 45, 10, 1
};
// clang-format on

inline RealT binomial(int n, int k)
{
  int offset = n * (n + 1) / 2;
  return bx[offset + k];
}

#define WORKSPACE(type, name, size) \
  thread_local std::vector<type> name; \
  name.resize(size);

void BezierEdgeCnBasis(const std::array<RealT, 3>& params, std::vector<RealT>& basis, const std::array<int, 3>& order)
{
  auto rr = params[0];
#include "Filters/CellGrid/Basis/HGrad/EdgeCnBasis.h"
}

void BezierEdgeCnGradient(const std::array<RealT, 3>& params, std::vector<RealT>& basisGradient, const std::array<int, 3>& order)
{
  auto rr = params[0];
#include "Filters/CellGrid/Basis/HGrad/EdgeCnGradient.h"
}

void BezierQuadCnBasis(const std::array<RealT, 2>& params, RealT* basis, const std::array<int, 3>& order)
{
  auto rr = params[0];
  auto ss = params[1];
#include "Filters/CellGrid/Basis/Bezier/QuadCnBasis.h"
}

void BezierQuadCnGradient(const std::array<RealT, 2>& params, RealT* basisGradient, const std::array<int, 3>& order)
{
  auto rr = params[0];
  auto ss = params[1];
#include "Filters/CellGrid/Basis/Bezier/QuadCnGradient.h"
}

void LagrangeQuadCnBasis(const std::array<RealT, 2>& params, RealT* basis, const std::array<int, 3>& order)
{
  auto rr = params[0];
  auto ss = params[1];
#include "Filters/CellGrid/Basis/HGrad/QuadCnBasis.h"
}

void LagrangeQuadCnGradient(const std::array<RealT, 2>& params, RealT* basisGradient, const std::array<int, 3>& order)
{
  auto rr = params[0];
  auto ss = params[1];
#include "Filters/CellGrid/Basis/HGrad/QuadCnGradient.h"
}

void write_vtk_header(std::ostream& stream, int nx, int ny, int nz = 1)
{
  std::string blob1 = "# vtk DataFile Version 1.0\nWarpMe\n\nASCII\n\nDATASET STRUCTURED_POINTS\nDIMENSIONS ";
  std::string blob2 = "\nASPECT_RATIO 1.0 1.0 1.0\nORIGIN 0.0 0.0 0.0\n\nPOINT_DATA ";
  std::string blob3 = "\nSCALARS scalars double 3\nLOOKUP_TABLE default\n";
  stream << blob1 << nx << " " << ny << " " << nz << blob2 << (nx * ny * nz) << blob3;
}

bool readOrder(std::istream& stream, std::string& fspace, int& dim, int& order)
{
  stream >> fspace;
  stream >> dim;
  stream >> order;
  return stream.good();
}

template<typename MatrixType>
bool readControlPoints(std::istream& stream, int dim, int order, MatrixType& econtrol)
{
  for (int pp = 0; pp < ((order+1)*(order+1)); ++pp)
  {
    for (int qq = 0; qq < dim; ++qq)
    {
      stream >> econtrol(qq, pp);
    }
  }
  return stream.good();
}

template<typename MatrixType>
bool searchEdge(
  int edgeIndex,
  std::function<void(const Eigen::VectorXd&, Eigen::VectorXd&)> fn,
  std::function<void(const Eigen::VectorXd&, Eigen::VectorXd&)> fnInv,
  const MatrixType& econtrol,
  std::vector<std::vector<double>>& minMax)
{
  (void)fn;
  (void)fnInv;
  (void)econtrol;
  (void)minMax;
  return false;
}

template<typename MatrixType>
bool polyMinMax(
  std::function<void(const Eigen::VectorXd&, Eigen::VectorXd&)> fn,
  std::function<void(const Eigen::VectorXd&, Eigen::VectorXd&)> fnInv,
  const MatrixType& econtrol,
  std::vector<std::vector<double>>& minMax)
{
  (void)minMax;
  bool didAdd = false;
  std::vector<std::vector<double>> candidates;
  for (int ii = 1; ii < econtrol.rows() - 1; ++ii)
  {
    for (int jj = 1; jj < econtrol.cols() - 1; ++jj)
    {
      auto val = econtrol(ii, jj);
      auto lf = econtrol (ii - 1, jj);
      auto rt = econtrol (ii + 1, jj);
      auto up = econtrol (ii, jj - 1);
      auto dn = econtrol (ii, jj + 1);
      int cc = 0;
      if ((lf < val && rt < val) || (lf > val && rt > val)) { cc |= 0x1; }
      if ((up < val && rt < val) || (up > val && rt > val)) { cc |= 0x2; }
      if (cc == 0x3) // Must be critical for both axes
      {
        double rr = ii * 1.0 / econtrol.rows();
        double ss = jj * 1.0 / econtrol.cols();
        candidates.push_back({rr, ss});
        std::cout << "  control poly candidate " << rr << " " << ss << "\n";
      }
    }
  }
  // Search boundary edges.
  didAdd |= searchEdge(0, fn, fnInv, econtrol, minMax);
  didAdd |= searchEdge(1, fn, fnInv, econtrol, minMax);
  didAdd |= searchEdge(2, fn, fnInv, econtrol, minMax);
  didAdd |= searchEdge(3, fn, fnInv, econtrol, minMax);
  // Search interior if minMax is non-empty.
  // There is no guarantee all of the inserted values are unique
  // (or that duplicate critical points are identical), but there
  // should not be false negatives (a critical point with no entry)
  // unless the search algorithm moves away from a root instead of
  // toward it.
  return didAdd;
}

template<typename MatrixType>
bool transformBasis(const std::string& functionSpace, int dimension, int order, MatrixType& control)
{
  if (functionSpace != "Lagrange")
  {
    std::cerr << "Cannot transform \"" << functionSpace << "\" to Bezier basis.\n";
    return false;
  }
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> srcBasis((order + 1) * (order + 1), 1);
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> dstBasis((order + 1) * (order + 1), 1);
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> srcAA((order + 1) * (order + 1), (order + 1) * (order + 1));
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> dstBB((order + 1) * (order + 1), (order + 1) * (order + 1));
  double foo = static_cast<double>(order);
  for (int ii = 0; ii <= order; ++ii)
  {
    for (int jj = 0; jj <= order; ++jj)
    {
      int col = (order + 1) * jj + ii;
      LagrangeQuadCnBasis({ (2 * ii / foo) - 1., (2 * jj / foo) - 1.}, srcBasis.data(), { order, order, 0 });
      BezierQuadCnBasis({ (2 * ii / foo) - 1., (2 * jj / foo) - 1.}, dstBasis.data(), { order, order, 0 });
      srcAA.middleCols(col, 1) = srcBasis;
      dstBB.middleCols(col, 1) = dstBasis;
    }
  }
  std::cout << "srcAA " << (control * srcAA) << "\ndstBB " << dstBB << "\n";
  // Eigen::HouseholderQR<Eigen::Matrix3d> solver(matrix);
  // XXX FIXME URHERE.
  // Eigen::Vector3d edelt(delta[0], delta[1], delta[2]);
  // auto xx = solver.solve(edelt);
  // auto sln = dstBB.bdcSvd(Eigen::ComputeFullU | Eigen::ComputeFullV).solve(control * srcAA);
  auto svd = dstBB.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV);
  auto rank = svd.rank();
  auto sln = control * srcAA * svd.matrixV().leftCols(rank) * svd.singularValues().head(rank).asDiagonal().inverse() * svd.matrixU().leftCols(rank).adjoint();
  control = sln;
  return true;
}

int main(int argc, char* const argv[])
{
  std::istream* input = nullptr;
  bool delInput = false;
  if (argc > 1)
  {
    input = new std::ifstream(argv[1], std::ios::in);
    delInput = true;
  }
  else
  {
    input = &std::cin;
    delInput = false;
  }
  std::vector<RealT> basis(11 * 11, 0.);
  std::vector<RealT> basisGradient(11 * 11 * 2, 0.);
  const int NN = 64;
  RealT fNN = static_cast<RealT>(NN);

  std::string fspace;
  int order = -1;
  int dim = -1;
  readOrder(*input, fspace, dim, order);

  std::cout << "\nOrder " << order << "\n";
  std::ofstream ctrlPoly("quad_" + std::to_string(order) + "_ctrl.vtk");
  std::ofstream sampling("quad_" + std::to_string(order) + "_samp.vtk");
  std::cout << "  Basis\n";
  write_vtk_header(sampling, NN + 1, NN + 1);
  write_vtk_header(ctrlPoly, order + 1, order + 1);
  // We store ebasis in row-major order because basis functions are ordered this way relative
  // to degrees of freedom held in econtrol. The alternative would be to change "econtrol * ebasis"
  // to become "ebasis.transpose() * econtrol", but that could also be problematic for gradient
  // evaluation (where the order
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> ebasis((order + 1) * (order + 1), 1);
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic> egrad(2, (order + 1) * (order + 1));
  std::vector<std::vector<RealT>> pts;
  Eigen::Matrix<RealT, Eigen::Dynamic, Eigen::Dynamic> econtrol(dim, (order + 1) * (order + 1));
  Eigen::Vector<RealT, Eigen::Dynamic> value(dim);
  econtrol.setZero();
  int offset = 0;

  readControlPoints(*input, dim, order, econtrol);
  if (delInput)
  {
    delete input;
  }
  if (fspace != "Bezier")
  {
    if (!transformBasis(fspace, dim, order, econtrol))
    {
      std::cerr << "Could not transform. Exiting.\n";
      return 1;
    }
  }

  // Debug print values read from input
  for (int pp = 0; pp <= order; ++pp)
  {
    for (int qq = 0; qq <= order; ++qq)
    {
      ctrlPoly << econtrol(Eigen::all, pp * (order + 1) + qq).transpose() << "\n";
    }
    ctrlPoly << "\n";
  }

  // std::cout << "control points\n" << econtrol << "\n";
  for (int kk = 0; kk <= NN; ++kk)
  {
    for (int jj = 0; jj <= NN; ++jj)
    {
      BezierQuadCnBasis({ (2 * jj / fNN) - 1., (2 * kk / fNN) - 1.}, ebasis.data(), { order, order, 0 });
      value = econtrol * ebasis;
      sampling << value.transpose() << "\n";
      // std::cout << "    " << ((2 * jj / fNN) - 1.) << " " << ((2 * kk / fNN) - 1.) << "   " << value.transpose() << "\n";
#if 0
      std::cout << "    " << ((2 * jj / fNN) - 1.) << " " << ((2 * kk / fNN) - 1.) << " :";
      for (int mm = 0; mm < (order + 1) * (order + 1); ++mm)
      {
        std::cout << "  " << basis[mm];
      }
      std::cout << "\n";
#endif
    }
    // std::cout << "\n";
    sampling << "\n";
  }

  auto fn = [&econtrol, &ebasis, &egrad, order](
    const Eigen::VectorXd& xx,
    Eigen::VectorXd& gg) -> RealT
  {
    BezierQuadCnBasis({ xx[0], xx[1] }, ebasis.data(), {order, order, 0});
    BezierQuadCnGradient({ xx[0], xx[1] }, egrad.data(), { order, order, 0 });
    RealT objective = (econtrol * ebasis)(2);
    auto fg = econtrol * egrad.transpose();
    // std::cout << " egrad " << egrad.transpose() << " fg " << fg << "\n";
    gg = (econtrol * egrad.transpose())(2, Eigen::all);
    return objective;
  };
  auto fnInv = [&econtrol, &ebasis, &egrad, order](
    const Eigen::VectorXd& xx,
    Eigen::VectorXd& gg) -> RealT
  {
    BezierQuadCnBasis({ xx[0], xx[1] }, ebasis.data(), {order, order, 0});
    BezierQuadCnGradient({ xx[0], xx[1] }, egrad.data(), { order, order, 0 });
    RealT objective = (econtrol * ebasis)(2);
    auto fg = econtrol * egrad.transpose();
    // std::cout << " egrad " << egrad.transpose() << " fg " << fg << "\n";
    gg = -(econtrol * egrad.transpose())(2, Eigen::all);
    return -objective;
  };

  std::vector<std::vector<double>> minMax;
  polyMinMax(fn, fnInv, econtrol, minMax);

  Eigen::VectorXd param(2);
  param << -1., -1.;
  Eigen::VectorXd grad(2);
  std::cout << "fn(" << param.transpose() << ") = " << fn(param, grad) << " grad " << grad.transpose() << "\n";

  param << 0., 0.;
  std::cout << "fn(" << param.transpose() << ") = " << fn(param, grad) << " grad " << grad.transpose() << "\n";

  LBFGSBParam<double> solverParams;
  LBFGSBSolver<double> solver(solverParams);
  double minval;
  double maxval;
  Eigen::VectorXd boundLL(2);
  Eigen::VectorXd boundUU(2);
  boundLL << -1., -1.;
  boundUU << +1., +1.;
  param << -1., -0.5;
  int numIter = solver.minimize(fn, param, minval, boundLL, boundUU);
  std::cout << "Minimum fn " << minval << " at (" << param.transpose() << "), " << numIter << " iterations\n";
  param << -0.5, -1.0;
  numIter = solver.minimize(fn, param, minval, boundLL, boundUU);
  std::cout << "Minimum fn " << minval << " at (" << param.transpose() << "), " << numIter << " iterations\n";
  param << -1., -0.5;
  numIter = solver.minimize(fnInv, param, maxval, boundLL, boundUU);
  std::cout << "Maximum fn " << -maxval << " at (" << param.transpose() << "), " << numIter << " iterations\n";
  param << 0.5, 0.5;
  numIter = solver.minimize(fnInv, param, maxval, boundLL, boundUU);
  std::cout << "Maximum fn " << -maxval << " at (" << param.transpose() << "), " << numIter << " iterations\n";
#if 0
  std::cout << "  Gradient\n";
  for (int kk = 0; kk <= NN; ++kk)
  {
    for (int jj = 0; jj <= NN; ++jj)
    {
      BezierQuadCnGradient({ (2 * jj / fNN) - 1., (2 * kk / fNN) - 1., 0}, basisGradient, { order, order, 0 });
      std::cout << "    " << ((2 * jj / fNN) - 1.) << " " << ((2 * kk / fNN) - 1.) << " :";
      for (int mm = 0; mm < (order + 1) * (order + 1) * 2; ++mm)
      {
        std::cout << (mm % 2 == 1 ? " " : "    ") << basisGradient[mm];
      }
      std::cout << "\n";
    }
    std::cout << "\n";
  }
#endif

#if 0
  std::cout << "  Gradient\n";
  for (int jj = 0; jj <= NN; ++jj)
  {
    BezierQuadCnGradient({ (2 * jj / fNN) - 1., 0, 0}, basisGradient, {order, 0, 0});
    std::cout << "    " << ((2 * jj / fNN) - 1.) << " :";
    for (int mm = 0; mm <= order; ++mm)
    {
      std::cout << "  " << basisGradient[3 * mm];
    }
    std::cout << "\n";
  }
#endif
  sampling.close();
  ctrlPoly.close();

  return 0;
}

/// To compile me:
/// c++ -g -I/stage/source/misc/LBFGSpp/include -I/usr/include/eigen3 -o protoQuadContour /stage/source/paraview/trunk/VTK/protoQuadContour.cxx
