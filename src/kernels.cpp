#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

// Compiled kernels of SegreCP. Tensors are R arrays in column-major order
// (first mode fastest); a CP component is list(lambda, U) with unit factors.
//
//   tangent_proj_cpp                     projection onto a tangent space
//   rgd_step_fused_cpp                   one RGD update of one component
//   make_rank1_vec_cpp                   dense rank-one tensor
//   update_rank1_cache_inplace_cpp       replace a component in the residual
//   initialize_decomposition_state_cpp   residual and caches at the start
//   decomposition_contractions_cpp       residual contractions at the start
//   rgd_sweep_gs_batch_cpp               one RGD iteration over all components
//   modewise_design_fibres_cpp           regression design contracted with
//                                        all factors but one
//   regression_sweep_cpp                 one RGD or RGN iteration over all
//                                        components (regression)

// Projection of the tensor Tvec onto the tangent space at u_1 x ... x u_d:
//   sum_k u_1 x ... x g_k x ... x u_d - (d - 1) <T, u> u,
// where g_k is T contracted with all factors but u_k and u = u_1 x ... x u_d.
// [[Rcpp::export]]
NumericVector tangent_proj_cpp(NumericVector Tvec, List Ulist) {
  IntegerVector dims = Tvec.attr("dim");
  int d = dims.size();
  if (Ulist.size() != d) stop("Length(U) must match tensor order.");

  std::vector< std::vector<double> > U(d);
  for (int k = 0; k < d; ++k) {
    NumericVector uk = Ulist[k];
    if (uk.size() != dims[k])
      stop("U[[%d]] has wrong length (expected %d).", k+1, dims[k]);
    U[k] = std::vector<double>(uk.begin(), uk.end());
  }

  R_xlen_t N = Tvec.size();

  // Column-major strides for decoding linear indices
  std::vector<R_xlen_t> stride(d, 1);
  for (int k = 1; k < d; ++k) stride[k] = stride[k-1] * (R_xlen_t)dims[k-1];

  std::vector< std::vector<double> > g(d);
  for (int k = 0; k < d; ++k) g[k].assign(dims[k], 0.0);
  double lambda_all = 0.0;

  // Prefix/suffix buffers (reused each entry): pre[k] = prod_{l<k} u_l[i_l]
  //                                            suf[k] = prod_{l>=k} u_l[i_l]
  std::vector<double> pre(d + 1), suf(d + 1);
  std::vector<int>    idx(d);

  // ---- Pass 1: compute lambda_all and g_k with O(d) work per entry ----
  for (R_xlen_t lin = 0; lin < N; ++lin) {
    R_xlen_t tmp = lin;
    for (int k = d-1; k >= 0; --k) {
      idx[k] = (int)(tmp / stride[k]);
      tmp   -= (R_xlen_t)idx[k] * stride[k];
    }

    // Build prefix and suffix products
    pre[0] = 1.0;
    for (int k = 0; k < d; ++k) pre[k+1] = pre[k] * U[k][idx[k]];
    suf[d] = 1.0;
    for (int k = d-1; k >= 0; --k) suf[k] = suf[k+1] * U[k][idx[k]];

    double Tij = Tvec[lin];
    lambda_all += Tij * pre[d];           // pre[d] = prod_all

    // g_k[i_k] += Tij * pre[k] * suf[k+1]  (= Tij * prod_{l != k} u_l[i_l])
    for (int k = 0; k < d; ++k)
      g[k][idx[k]] += Tij * pre[k] * suf[k+1];
  }

  // ---- Pass 2: assemble projected tensor with O(d) work per entry ----
  NumericVector out(N);
  out.attr("dim") = clone(dims);

  for (R_xlen_t lin = 0; lin < N; ++lin) {
    R_xlen_t tmp = lin;
    for (int k = d-1; k >= 0; --k) {
      idx[k] = (int)(tmp / stride[k]);
      tmp   -= (R_xlen_t)idx[k] * stride[k];
    }

    pre[0] = 1.0;
    for (int k = 0; k < d; ++k) pre[k+1] = pre[k] * U[k][idx[k]];
    suf[d] = 1.0;
    for (int k = d-1; k >= 0; --k) suf[k] = suf[k+1] * U[k][idx[k]];

    double val = 0.0;
    for (int k = 0; k < d; ++k)
      val += g[k][idx[k]] * pre[k] * suf[k+1];

    // Subtract (d-1)*lambda_all*prod_all (tangent-space correction)
    val -= (double)(d - 1) * lambda_all * pre[d];
    out[lin] = val;
  }

  return out;
}


// Rank-(1, ..., 1) T-HOSVD of the tangent proposal
//   Z = a u + sum_k u_1 x ... x w_k x ... x u_d,
// with u = u_1 x ... x u_d, w_k orthogonal to u_k and b_k = ||w_k||. The
// mode-k unfolding of Z has its column space in span(u_k, w_k), so its leading
// left singular vector comes from a 2 x 2 eigenproblem, solved here in closed
// form.
static void tangent_hosvd(
    const std::vector< std::vector<double> >& U0,
    double a,
    const std::vector< std::vector<double> >& w,
    const std::vector<double>& b,
    std::vector< std::vector<double> >& Unew,
    double& lambda_new) {
  const int d = U0.size();
  std::vector<double> ccoef(d, 1.0), scoef(d, 0.0);
  double total_b2 = 0.0;
  for (int k = 0; k < d; ++k) total_b2 += b[k] * b[k];
  Unew.resize(d);

  for (int k = 0; k < d; ++k) {
    const double A = a * a + total_b2 - b[k] * b[k];
    const double B = a * b[k];
    const double C = b[k] * b[k];
    const double theta = 0.5 * std::atan2(2.0 * B, A - C);
    ccoef[k] = std::cos(theta);
    scoef[k] = std::sin(theta);

    const int pk = U0[k].size();
    Unew[k].resize(pk);
    double u_nrm = 0.0;
    if (b[k] > 0.0) {
      for (int j = 0; j < pk; ++j) {
        Unew[k][j] = ccoef[k] * U0[k][j] + scoef[k] * w[k][j] / b[k];
        u_nrm = std::hypot(u_nrm, Unew[k][j]);
      }
    } else {
      Unew[k] = U0[k];
      ccoef[k] = 1.0;
      scoef[k] = 0.0;
      u_nrm = 1.0;
    }
    if (u_nrm > 0.0) {
      for (int j = 0; j < pk; ++j) Unew[k][j] /= u_nrm;
      ccoef[k] /= u_nrm;
      scoef[k] /= u_nrm;
    }
  }

  std::vector<double> pre(d + 1, 1.0), suf(d + 1, 1.0);
  for (int k = 0; k < d; ++k) pre[k + 1] = pre[k] * ccoef[k];
  for (int k = d - 1; k >= 0; --k) suf[k] = suf[k + 1] * ccoef[k];
  lambda_new = a * pre[d];
  for (int k = 0; k < d; ++k)
    lambda_new += b[k] * scoef[k] * pre[k] * suf[k + 1];
}

// The T-HOSVD of the RGD proposal Z = lambda_i u - alpha * P(R), with P the
// tangent projection at u, g_k the contractions of the residual R with all
// factors but u_k, and lambda_full = <R, u>: a = lambda_i - alpha *
// lambda_full and w_k = -alpha (g_k - lambda_full u_k).
static void exact_tangent_hosvd(
    const std::vector< std::vector<double> >& U0,
    const std::vector< std::vector<double> >& g,
    double lambda_i, double alpha, double lambda_full,
    std::vector< std::vector<double> >& Unew,
    double& lambda_new) {
  const int d = U0.size();
  std::vector< std::vector<double> > w(d);
  std::vector<double> b(d, 0.0);

  // In exact arithmetic g_k - lambda_full u_k is perpendicular to u_k.
  // Re-orthogonalise to remove contraction roundoff and transfer the tiny
  // parallel part back into the shared scale coefficient, preserving Z.
  double a = lambda_i - alpha * lambda_full;
  for (int k = 0; k < d; ++k) {
    const int pk = U0[k].size();
    w[k].resize(pk);
    double parallel = 0.0;
    for (int j = 0; j < pk; ++j) {
      w[k][j] = -alpha * (g[k][j] - lambda_full * U0[k][j]);
      parallel += U0[k][j] * w[k][j];
    }
    a += parallel;
    double w_nrm = 0.0;
    for (int j = 0; j < pk; ++j) {
      w[k][j] -= parallel * U0[k][j];
      w_nrm = std::hypot(w_nrm, w[k][j]);
    }
    b[k] = w_nrm;
  }
  tangent_hosvd(U0, a, w, b, Unew, lambda_new);
}

// One RGD update of the component lambda_i u_1 x ... x u_d, with residual
// Rvec = (sum of components) - observed tensor and step alpha: one pass over
// Rvec for the contractions, then exact_tangent_hosvd().
// [[Rcpp::export]]
List rgd_step_fused_cpp(NumericVector Rvec, List Ulist,
                        double lambda_i, double alpha) {
  IntegerVector dims = Rvec.attr("dim");
  int d = dims.size();
  R_xlen_t N = Rvec.size();

  // Factors and column-major strides.
  std::vector< std::vector<double> > U0(d), Ucur(d);
  for (int k = 0; k < d; ++k) {
    NumericVector uk = Ulist[k];
    U0[k]   = std::vector<double>(uk.begin(), uk.end());
    Ucur[k] = U0[k];
  }
  std::vector<R_xlen_t> stride(d, 1);
  for (int k = 1; k < d; ++k)
    stride[k] = stride[k-1] * (R_xlen_t)dims[k-1];

  // Contractions, in one pass over the residual:
  //   g_k[i_k]    = sum over all indices but i_k of R[i] prod_{l != k} u_l[i_l]
  //   lambda_full = <R, u_1 x ... x u_d>.
  // Orders 3 and 4 have explicit loops. The general case keeps the
  // multi-index in an odometer idx[] that is advanced with carries.
  std::vector< std::vector<double> > g(d);
  for (int k = 0; k < d; ++k) g[k].assign(dims[k], 0.0);
  double lambda_full = 0.0;

  if (d == 3) {
    // The contraction of each mode-0 fibre with u_0 is reused for g[1], g[2]
    // and lambda_full.
    R_xlen_t lin = 0;
    for (int i2 = 0; i2 < dims[2]; ++i2) {
      const double u2 = U0[2][i2];
      for (int i1 = 0; i1 < dims[1]; ++i1) {
        const double u1  = U0[1][i1];
        const double u21 = u2 * u1;
        double contracted0 = 0.0;
        for (int i0 = 0; i0 < dims[0]; ++i0, ++lin) {
          const double Rij = Rvec[lin];
          g[0][i0] += Rij * u21;
          contracted0 += Rij * U0[0][i0];
        }
        g[1][i1] += contracted0 * u2;
        g[2][i2] += contracted0 * u1;
        lambda_full += contracted0 * u21;
      }
    }
  } else if (d == 4) {
    // As for order 3: the mode-0 fibre contraction is reused for modes 1 to 3
    // and lambda_full.
    R_xlen_t lin = 0;
    for (int i3 = 0; i3 < dims[3]; ++i3) {
      const double u3 = U0[3][i3];
      for (int i2 = 0; i2 < dims[2]; ++i2) {
        const double u2  = U0[2][i2];
        const double u32 = u3 * u2;
        for (int i1 = 0; i1 < dims[1]; ++i1) {
          const double u1   = U0[1][i1];
          const double u321 = u32 * u1;
          double contracted0 = 0.0;
          for (int i0 = 0; i0 < dims[0]; ++i0, ++lin) {
            const double Rij = Rvec[lin];
            g[0][i0] += Rij * u321;
            contracted0 += Rij * U0[0][i0];
          }
          g[1][i1] += contracted0 * u32;
          g[2][i2] += contracted0 * u1 * u3;
          g[3][i3] += contracted0 * u1 * u2;
          lambda_full += contracted0 * u321;
        }
      }
    }
  } else {
    std::vector<double> pre(d+1), suf(d+1);
    std::vector<int>    idx(d, 0);

    for (R_xlen_t lin = 0; lin < N; ++lin) {
      pre[0] = 1.0;
      for (int k = 0; k < d; ++k)
        pre[k+1] = pre[k] * U0[k][idx[k]];
      suf[d] = 1.0;
      for (int k = d-1; k >= 0; --k)
        suf[k] = suf[k+1] * U0[k][idx[k]];

      const double Rij = Rvec[lin];
      lambda_full += Rij * pre[d];
      for (int k = 0; k < d; ++k)
        g[k][idx[k]] += Rij * pre[k] * suf[k+1];

      if (lin < N - 1) {
        int carry = 0;
        idx[carry]++;
        while (carry < d - 1 && idx[carry] == dims[carry]) {
          idx[carry] = 0;
          carry++;
          idx[carry]++;
        }
      }
    }
  }

  // Retraction.
  double lambda_new = 0.0;
  exact_tangent_hosvd(
    U0, g, lambda_i, alpha, lambda_full, Ucur, lambda_new
  );

  List U_out(d);
  for (int k = 0; k < d; ++k) {
    NumericVector uk(dims[k]);
    for (int i = 0; i < dims[k]; ++i) uk[i] = Ucur[k][i];
    U_out[k] = uk;
  }
  return List::create(Named("U") = U_out, Named("lambda") = lambda_new);
}

// Dense tensor lambda * u_1 x ... x u_d. Each entry is computed as
// (((lambda * u_1[i_1]) * u_2[i_2]) * ...) * u_d[i_d].
// [[Rcpp::export]]
NumericVector make_rank1_vec_cpp(double lambda, List Ulist) {
  int d = Ulist.size();
  std::vector< std::vector<double> > U(d);
  std::vector<int> dims(d);
  R_xlen_t N = 1;
  for (int k = 0; k < d; ++k) {
    NumericVector uk = Ulist[k];
    U[k]    = std::vector<double>(uk.begin(), uk.end());
    dims[k] = (int)uk.size();
    N      *= dims[k];
  }

  NumericVector out(N);
  std::vector<int> idx(d, 0);

  for (R_xlen_t lin = 0; lin < N; ++lin) {
    double val = lambda;
    for (int k = 0; k < d; ++k) val *= U[k][idx[k]];
    out[lin] = val;

    // Advance odometer
    if (lin < N - 1) {
      int carry = 0;
      idx[carry]++;
      while (carry < d - 1 && idx[carry] == dims[carry]) {
        idx[carry] = 0;
        carry++;
        idx[carry]++;
      }
    }
  }

  // The dim attribute makes the result an R array without a copy.
  IntegerVector rdims(d);
  for (int k = 0; k < d; ++k) rdims[k] = dims[k];
  out.attr("dim") = rdims;
  return out;
}

// Replaces a component in place: residual += new - cache, cache = new, where
// new = lambda * u_1 x ... x u_d.
// [[Rcpp::export]]
void update_rank1_cache_inplace_cpp(NumericVector residual,
                                    NumericVector component_cache,
                                    double lambda, List Ulist) {
  int d = Ulist.size();
  std::vector< std::vector<double> > U(d);
  std::vector<int> dims(d);
  R_xlen_t N = 1;
  for (int k = 0; k < d; ++k) {
    NumericVector uk = Ulist[k];
    U[k]    = std::vector<double>(uk.begin(), uk.end());
    dims[k] = (int)uk.size();
    N      *= dims[k];
  }
  if (residual.size() != N || component_cache.size() != N)
    stop("Residual/cache length does not match the factor dimensions.");

  std::vector<int> idx(d, 0);
  for (R_xlen_t lin = 0; lin < N; ++lin) {
    double value = lambda;
    for (int k = 0; k < d; ++k) value *= U[k][idx[k]];

    residual[lin] += value - component_cache[lin];
    component_cache[lin] = value;

    if (lin < N - 1) {
      int carry = 0;
      idx[carry]++;
      while (carry < d - 1 && idx[carry] == dims[carry]) {
        idx[carry] = 0;
        carry++;
        idx[carry]++;
      }
    }
  }
}

// Dense components (caches), residual = sum of components - observed, and the
// objective 0.5 ||residual||^2 at the start, in one pass. Entries are
// multiplied as in make_rank1_vec_cpp and summed over components in order.
// [[Rcpp::export]]
List initialize_decomposition_state_cpp(NumericVector observed,
                                        List components) {
  IntegerVector dims = observed.attr("dim");
  const int d = dims.size(), r = components.size();
  const R_xlen_t N = observed.size();
  if (d < 2 || r < 1) stop("Initialization requires tensor modes and components.");
  R_xlen_t expected = 1;
  for (int k = 0; k < d; ++k) {
    if (dims[k] < 1 || expected > N / dims[k])
      stop("Observed tensor dimensions do not match its length.");
    expected *= dims[k];
  }
  if (expected != N) stop("Observed tensor dimensions do not match its length.");
  typedef std::vector< std::vector<double> > FactorVectors;
  std::vector<FactorVectors> U(r, FactorVectors(d));
  std::vector<double> lambda(r);
  List caches(r);
  std::vector<double*> cache_ptr(r);
  for (int i = 0; i < r; ++i) {
    List component = components[i];
    lambda[i] = as<double>(component["lambda"]);
    if (!std::isfinite(lambda[i]) || lambda[i] <= 0.0)
      stop("Components must have positive finite weights.");
    List factors = component["U"];
    if (factors.size() != d) stop("Component order does not match observed tensor.");
    for (int k = 0; k < d; ++k) {
      NumericVector u = factors[k];
      if (u.size() != dims[k]) stop("Component factors have wrong dimensions.");
      U[i][k] = std::vector<double>(u.begin(), u.end());
    }
    NumericVector component_cache(N);
    caches[i] = component_cache;
    cache_ptr[i] = component_cache.begin();
  }
  NumericVector residual(N);
  residual.attr("dim") = clone(dims);
  const double* observed_ptr = observed.begin();
  double* residual_ptr = residual.begin();
  std::vector<int> idx(d, 0);
  long double residual_sq = 0.0L;
  for (R_xlen_t lin = 0; lin < N; ++lin) {
    double estimate = 0.0;
    for (int i = 0; i < r; ++i) {
      double value = lambda[i];
      for (int k = 0; k < d; ++k) value *= U[i][k][idx[k]];
      cache_ptr[i][lin] = value;
      if (i == 0) estimate = value; else estimate += value;
    }
    const double value = estimate - observed_ptr[lin];
    residual_ptr[lin] = value;
    residual_sq += static_cast<long double>(value * value);
    int k = 0;
    while (k < d && ++idx[k] == dims[k]) { idx[k] = 0; ++k; }
  }
  return List::create(Named("residual") = residual, Named("caches") = caches,
    Named("objective") = static_cast<double>(0.5L * residual_sq));
}

typedef std::vector< std::vector<double> > FactorVectors;

// A list of components list(lambda, U) as weights and factor vectors, and back.
static void read_components(List components, std::vector<double>& lambda,
                            std::vector<FactorVectors>& U) {
  const int r = components.size();
  lambda.resize(r);
  U.resize(r);
  for (int i = 0; i < r; ++i) {
    List comp = components[i];
    lambda[i] = as<double>(comp["lambda"]);
    List factors = comp["U"];
    U[i].resize(factors.size());
    for (int k = 0; k < factors.size(); ++k) {
      NumericVector u = factors[k];
      U[i][k] = std::vector<double>(u.begin(), u.end());
    }
  }
}

static List write_components(const std::vector<double>& lambda,
                             const std::vector<FactorVectors>& U) {
  const int r = lambda.size();
  List out(r);
  for (int i = 0; i < r; ++i) {
    List factors(U[i].size());
    for (size_t k = 0; k < U[i].size(); ++k) factors[k] = wrap(U[i][k]);
    out[i] = List::create(Named("lambda") = lambda[i], Named("U") = factors);
  }
  return out;
}

// Contractions of the residual (sum of the components) - observed with the
// factors of every component: g[i][k] with all factors of component i but
// u_k, and full[i] with all of them. Returns the objective 0.5 ||residual||^2.
// One pass over the observed tensor: the residual is formed in blocks of
// mode-1 fibres, and its products with the factors are matrix products
// (BLAS dgemm).
static double residual_contractions(const NumericVector& observed,
                                    const std::vector<double>& lambda,
                                    const std::vector<FactorVectors>& U,
                                    std::vector<FactorVectors>& g,
                                    std::vector<double>& full) {
  IntegerVector dims = observed.attr("dim");
  const int d = dims.size(), r = lambda.size(), p0 = dims[0];
  const R_xlen_t fibres = observed.size() / p0;
  // Blocks of about 2^15 entries (256 KB) of the residual.
  const int block = std::max(1, 32768 / p0);
  g.assign(r, FactorVectors(d));
  for (int i = 0; i < r; ++i)
    for (int k = 0; k < d; ++k) g[i][k].assign(dims[k], 0.0);
  full.assign(r, 0.0);
  // U0: the first factors, p0 x r. For the fibres of a block, P holds the
  // products of the other factors (block x r) and W = P diag(lambda).
  std::vector<double> U0((R_xlen_t)p0 * r), G0((R_xlen_t)p0 * r, 0.0),
    P((R_xlen_t)block * r), W((R_xlen_t)block * r), C((R_xlen_t)block * r),
    residual((R_xlen_t)p0 * block), pre(d + 1), suf(d + 1);
  for (int i = 0; i < r; ++i)
    std::copy(U[i][0].begin(), U[i][0].end(), U0.begin() + (R_xlen_t)p0 * i);
  std::vector<int> idx(d, 0), block_idx(d, 0);
  const double one = 1.0, zero = 0.0, minus_one = -1.0;
  const int inc = 1;
  long double residual_sq = 0.0L;
  for (R_xlen_t first = 0; first < fibres; first += block) {
    const int b = std::min<R_xlen_t>(block, fibres - first);
    block_idx = idx;
    for (int f = 0; f < b; ++f) {
      for (int i = 0; i < r; ++i) {
        double product = 1.0;
        for (int k = 1; k < d; ++k) product *= U[i][k][idx[k]];
        P[f + b * i] = product;
        W[f + b * i] = lambda[i] * product;
      }
      int k = 1;
      while (k < d && ++idx[k] == dims[k]) { idx[k] = 0; ++k; }
    }
    // residual = U0 W' - observed, the p0 x b block of the mode-1 unfolding.
    const int len = p0 * b;
    std::copy(observed.begin() + first * p0,
              observed.begin() + first * p0 + len, residual.begin());
    F77_CALL(dgemm)("N", "T", &p0, &b, &r, &one, U0.data(), &p0, W.data(), &b,
                    &minus_one, residual.data(), &p0 FCONE FCONE);
    residual_sq += F77_CALL(ddot)(&len, residual.data(), &inc,
                                  residual.data(), &inc);
    // C = residual' U0 (b x r): each fibre contracted with u_1 of each
    // component. G0 += residual P: the mode-1 contractions.
    F77_CALL(dgemm)("T", "N", &b, &r, &p0, &one, residual.data(), &p0,
                    U0.data(), &p0, &zero, C.data(), &b FCONE FCONE);
    F77_CALL(dgemm)("N", "N", &p0, &r, &b, &one, residual.data(), &p0,
                    P.data(), &b, &one, G0.data(), &p0 FCONE FCONE);
    // The other modes, from the contracted fibres.
    for (int f = 0; f < b; ++f) {
      for (int i = 0; i < r; ++i) {
        const double contracted = C[f + b * i];
        pre[1] = 1.0; suf[d] = 1.0;
        for (int k = 1; k < d; ++k) pre[k + 1] = pre[k] * U[i][k][block_idx[k]];
        for (int k = d - 1; k >= 1; --k) suf[k] = suf[k + 1] * U[i][k][block_idx[k]];
        full[i] += contracted * P[f + b * i];
        for (int k = 1; k < d; ++k)
          g[i][k][block_idx[k]] += contracted * pre[k] * suf[k + 1];
      }
      int k = 1;
      while (k < d && ++block_idx[k] == dims[k]) { block_idx[k] = 0; ++k; }
    }
  }
  for (int i = 0; i < r; ++i)
    std::copy(G0.begin() + (R_xlen_t)p0 * i, G0.begin() + (R_xlen_t)p0 * (i + 1),
              g[i][0].begin());
  return static_cast<double>(0.5L * residual_sq);
}

// The contractions g and full as list(g, full), g a list of lists of vectors.
static List contractions_list(const std::vector<FactorVectors>& g,
                              const std::vector<double>& full) {
  List g_list(g.size());
  for (size_t i = 0; i < g.size(); ++i) {
    List gi(g[i].size());
    for (size_t k = 0; k < g[i].size(); ++k) gi[k] = wrap(g[i][k]);
    g_list[i] = gi;
  }
  return List::create(Named("g") = g_list, Named("full") = wrap(full));
}

// Objective and residual contractions (residual_contractions()) at the start.
// [[Rcpp::export]]
List decomposition_contractions_cpp(NumericVector observed, List components) {
  std::vector<double> lambda, full;
  std::vector<FactorVectors> U, g;
  read_components(components, lambda, U);
  const double objective = residual_contractions(observed, lambda, U, g, full);
  return List::create(Named("objective") = objective,
    Named("contractions") = contractions_list(g, full));
}

// One RGD iteration (step alpha; RGN for alpha = 1) over all components,
// updated one at a time in the order order_i (one-based), each with the
// residual that includes the components already updated in this iteration.
//
// 1. contractions holds the contractions of the residual with the factors of
//    every component (residual_contractions()), from
//    decomposition_contractions_cpp() or the previous iteration.
// 2. Before component i is updated, the change of each earlier component j,
//    from T_j to T_j', is added to these contractions exactly:
//    <T_j' - T_j, ...> needs only inner products of factors, O(r^2 sum p_k)
//    operations in total.
// 3. One pass over the observed tensor gives the objective and the
//    contractions at the new components, for the next iteration.
//
// The result equals updating the components one at a time with
// rgd_step_fused_cpp up to rounding.
// [[Rcpp::export]]
List rgd_sweep_gs_batch_cpp(NumericVector observed, List contractions,
                           List components, IntegerVector order_i,
                           double alpha) {
  IntegerVector dims = observed.attr("dim");
  const int d = dims.size(), r = components.size();
  std::vector<double> lambda;
  std::vector<FactorVectors> U;
  read_components(components, lambda, U);
  std::vector<FactorVectors> g(r, FactorVectors(d));
  List g_list = contractions["g"];
  for (int i = 0; i < r; ++i) {
    List gi = g_list[i];
    for (int k = 0; k < d; ++k) g[i][k] = as< std::vector<double> >(gi[k]);
  }
  std::vector<double> full = as< std::vector<double> >(contractions["full"]);

  // Step 2 and the retractions, in the order order_i.
  std::vector<FactorVectors> updated = U;
  std::vector<double> next_lambda = lambda;
  std::vector<long double> pre_old(d + 1), pre_new(d + 1),
    suf_old(d + 1), suf_new(d + 1), dot_old(d), dot_new(d);
  for (int s = 0; s < r; ++s) {
    const int i = order_i[s] - 1;
    for (int previous = 0; previous < s; ++previous) {
      const int j = order_i[previous] - 1;
      for (int k = 0; k < d; ++k) {
        dot_old[k] = 0.0L; dot_new[k] = 0.0L;
        for (int a = 0; a < dims[k]; ++a) {
          dot_old[k] += static_cast<long double>(U[j][k][a]) * U[i][k][a];
          dot_new[k] += static_cast<long double>(updated[j][k][a]) * U[i][k][a];
        }
      }
      pre_old[0] = pre_new[0] = suf_old[d] = suf_new[d] = 1.0L;
      for (int k = 0; k < d; ++k) {
        pre_old[k + 1] = pre_old[k] * dot_old[k];
        pre_new[k + 1] = pre_new[k] * dot_new[k];
      }
      for (int k = d - 1; k >= 0; --k) {
        suf_old[k] = suf_old[k + 1] * dot_old[k];
        suf_new[k] = suf_new[k + 1] * dot_new[k];
      }
      full[i] += static_cast<double>(next_lambda[j] * pre_new[d] - lambda[j] * pre_old[d]);
      for (int k = 0; k < d; ++k) {
        const long double old_scale = lambda[j] * pre_old[k] * suf_old[k + 1];
        const long double new_scale = next_lambda[j] * pre_new[k] * suf_new[k + 1];
        for (int a = 0; a < dims[k]; ++a)
          g[i][k][a] += static_cast<double>(new_scale * updated[j][k][a] - old_scale * U[j][k][a]);
      }
    }
    exact_tangent_hosvd(U[i], g[i], lambda[i], alpha, full[i], updated[i], next_lambda[i]);
    if (next_lambda[i] < 0.0) {
      next_lambda[i] = -next_lambda[i];
      for (int a = 0; a < dims[0]; ++a) updated[i][0][a] = -updated[i][0][a];
    }
    if (!std::isfinite(next_lambda[i]) || next_lambda[i] <= std::numeric_limits<double>::epsilon())
      stop("Component %d retracted to a zero/nonfinite tensor.", i + 1);
  }

  // Step 3.
  std::vector<FactorVectors> next_g;
  std::vector<double> next_full;
  const double objective = residual_contractions(observed, next_lambda, updated,
                                                 next_g, next_full);
  return List::create(Named("components") = write_components(next_lambda, updated),
    Named("objective") = objective,
    Named("contractions") = contractions_list(next_g, next_full));
}

// For a design X (n x prod(p_k), rows vec(X_m)) and factors u_1, ..., u_d,
// returns d matrices: column j of matrix k holds, for each observation, X_m
// contracted with all factors but u_k, at index j of mode k.
// [[Rcpp::export]]
List modewise_design_fibres_cpp(NumericMatrix X, List Ulist) {
  const int n = X.nrow();
  const int d = Ulist.size();
  if (d < 1) stop("Ulist must contain at least one mode vector.");

  std::vector<int> dims(d);
  std::vector< std::vector<double> > U(d);
  R_xlen_t p_tot = 1;
  for (int k = 0; k < d; ++k) {
    NumericVector uk = Ulist[k];
    dims[k] = uk.size();
    if (dims[k] < 1) stop("Every mode vector must be non-empty.");
    U[k] = std::vector<double>(uk.begin(), uk.end());
    p_tot *= (R_xlen_t)dims[k];
  }
  if ((R_xlen_t)X.ncol() != p_tot)
    stop("ncol(X) does not equal prod(lengths(Ulist)).");

  std::vector<R_xlen_t> stride(d, 1);
  for (int k = 1; k < d; ++k)
    stride[k] = stride[k - 1] * (R_xlen_t)dims[k - 1];

  std::vector<NumericMatrix> fibres;
  fibres.reserve(d);
  for (int k = 0; k < d; ++k) fibres.emplace_back(n, dims[k]);

  std::vector<int> idx(d, 0);
  std::vector<double> uval(d, 0.0), pre(d + 1, 1.0), suf(d + 1, 1.0);
  const double* xptr = REAL(X);

  for (R_xlen_t lin = 0; lin < p_tot; ++lin) {
    R_xlen_t tmp = lin;
    for (int k = d - 1; k >= 0; --k) {
      idx[k] = (int)(tmp / stride[k]);
      tmp -= (R_xlen_t)idx[k] * stride[k];
      uval[k] = U[k][idx[k]];
    }
    pre[0] = 1.0;
    for (int k = 0; k < d; ++k) pre[k + 1] = pre[k] * uval[k];
    suf[d] = 1.0;
    for (int k = d - 1; k >= 0; --k) suf[k] = uval[k] * suf[k + 1];

    const double* xcol = xptr + (R_xlen_t)n * lin;
    for (int k = 0; k < d; ++k) {
      const double weight = pre[k] * suf[k + 1];
      double* out = REAL(fibres[k]) + (R_xlen_t)n * idx[k];
      for (int row = 0; row < n; ++row) out[row] += xcol[row] * weight;
    }
  }

  List ans(d);
  for (int k = 0; k < d; ++k) ans[k] = fibres[k];
  return ans;
}

// Kronecker product of the factors u_from, ..., u_{to - 1}, with the index of
// u_from fastest (the order of vec()).
static std::vector<double> kron_factors(const FactorVectors& U, int from,
                                        int to) {
  std::vector<double> out(1, 1.0);
  for (int k = from; k < to; ++k) {
    std::vector<double> next(out.size() * U[k].size());
    for (size_t b = 0; b < U[k].size(); ++b)
      for (size_t a = 0; a < out.size(); ++a)
        next[a + b * out.size()] = out[a] * U[k][b];
    out.swap(next);
  }
  return out;
}

// For v indexed by modes from, ..., to - 1 (the first fastest), the
// contraction of v with the factors of all these modes but mode.
static std::vector<double> contract_except(const std::vector<double>& v,
                                           const FactorVectors& U, int from,
                                           int to, int mode) {
  std::vector<double> out(U[mode].size(), 0.0);
  std::vector<int> idx(to, 0);
  for (size_t lin = 0; lin < v.size(); ++lin) {
    double weight = v[lin];
    for (int k = from; k < to; ++k) if (k != mode) weight *= U[k][idx[k]];
    out[idx[mode]] += weight;
    int k = from;
    while (k < to && ++idx[k] == (int)U[k].size()) { idx[k] = 0; ++k; }
  }
  return out;
}

// Householder reflection with first column +-u (u a unit vector): its other
// columns Q are an orthonormal basis of the complement of u, Q = I[, -1] -
// v coef', as in .orth_complement_householder() in R/geometry.R.
static void householder(const std::vector<double>& u, std::vector<double>& v,
                        std::vector<double>& coef) {
  const int p = u.size();
  v = u;
  v[0] += (u[0] >= 0.0) ? 1.0 : -1.0;
  double vv = 0.0;
  for (int a = 0; a < p; ++a) vv += v[a] * v[a];
  coef.assign(p - 1, 0.0);
  for (int a = 1; a < p; ++a) coef[a - 1] = 2.0 * v[a] / vv;
}

// Solves A x = b (A k x k, column-major) as solve() in R: LU factorization by
// LAPACK dgesv, and an error if the reciprocal condition number estimated by
// dgecon is below the machine epsilon. b is replaced by x.
static void solve_linear(std::vector<double> A, std::vector<double>& b,
                         int k) {
  double anorm = 0.0;
  for (int c = 0; c < k; ++c) {
    double column = 0.0;
    for (int row = 0; row < k; ++row) column += std::abs(A[row + c * k]);
    anorm = std::max(anorm, column);
  }
  std::vector<int> ipiv(k), iwork(k);
  std::vector<double> work(4 * k);
  int nrhs = 1, info = 0;
  double rcond = 0.0;
  F77_CALL(dgesv)(&k, &nrhs, A.data(), &k, ipiv.data(), b.data(), &k, &info);
  if (info == 0)
    F77_CALL(dgecon)("1", &k, A.data(), &k, &anorm, &rcond, work.data(),
                     iwork.data(), &info FCONE);
  if (info != 0 || rcond < std::numeric_limits<double>::epsilon())
    stop("The restricted tangent normal operator is singular; use a better "
         "start or set a positive `ridge` in segre_control().");
}

// y = A x (trans "N") or y = A' x (trans "T") for an m x k matrix A (BLAS
// dgemv).
static void matvec(const char* trans, int m, int k, const double* A,
                   const double* x, double* y) {
  const double one = 1.0, zero = 0.0;
  const int inc = 1;
  F77_CALL(dgemv)(trans, &m, &k, &one, A, &m, x, &inc, &zero, y, &inc FCONE);
}

// One RGD iteration (step alpha) or RGN iteration (rgn = true, with ridge)
// of tensor regression over all components, updated one at a time in the
// order order_i (one-based), each with the residual that includes the
// components already updated in this iteration. X is n x p_in with rows
// vec(X_m), Y is the n x q response, and the components have the
// output_order output modes first, then the input modes.
//
// 1. One pass over X computes, for every component and input mode k, the
//    n x p_k matrix F_k of X_m contracted with the other input factors of the
//    component. A component keeps its factors until it is updated, so these
//    are the matrices its update needs. They also give the scores s = X u_in
//    of the components and the residual R = (fitted - observed).
// 2. For each component, with u_out the Kronecker product of the output
//    factors:
//    RGD: the contractions of the gradient sum_m X_m x R_m with all factors
//    but one are F_k' R u_out (input modes) and the contractions of R' s
//    with the other output factors (output modes); the update is that of
//    decomposition, exact_tangent_hosvd().
//    RGN: least squares over the tangent space with the other components
//    fixed, target T = Y - (other components) = lambda s u_out' - R. The
//    coordinate a and the input coordinates solve the normal equations with
//    matrix A'A + ridge I, A = [s, F_k Q_k], Q_k the basis of the complement
//    of u_k (householder()); the output directions are the projections of
//    the contractions of T' s, divided by ||s||^2 + ridge. These matrices are
//    returned for their condition numbers.
// 3. The residual is updated with the new prediction lambda (X u_in) u_out'.
// [[Rcpp::export]]
List regression_sweep_cpp(NumericMatrix X, NumericMatrix Y,
                          List components, IntegerVector order_i,
                          int output_order, bool rgn, double alpha,
                          double ridge) {
  const int n = X.nrow(), r = components.size();
  std::vector<double> lambda;
  std::vector<FactorVectors> U;
  read_components(components, lambda, U);
  const int d = U[0].size(), d_in = d - output_order;
  std::vector<int> dims(d);
  for (int k = 0; k < d; ++k) dims[k] = U[0][k].size();
  const int p_in = X.ncol();
  const int q = Y.ncol();

  // Step 1.
  std::vector< std::vector< std::vector<double> > > F(r,
    std::vector< std::vector<double> >(d_in));
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < d_in; ++j) F[i][j].assign((R_xlen_t)n * dims[output_order + j], 0.0);
  std::vector<int> idx(d_in, 0);
  std::vector<double> pre(d_in + 1), suf(d_in + 1);
  const double* xptr = X.begin();
  for (R_xlen_t lin = 0; lin < p_in; ++lin) {
    const double* xcol = xptr + (R_xlen_t)n * lin;
    for (int i = 0; i < r; ++i) {
      pre[0] = 1.0; suf[d_in] = 1.0;
      for (int j = 0; j < d_in; ++j) pre[j + 1] = pre[j] * U[i][output_order + j][idx[j]];
      for (int j = d_in - 1; j >= 0; --j) suf[j] = U[i][output_order + j][idx[j]] * suf[j + 1];
      for (int j = 0; j < d_in; ++j) {
        const double weight = pre[j] * suf[j + 1];
        double* out = F[i][j].data() + (R_xlen_t)n * idx[j];
        for (int m = 0; m < n; ++m) out[m] += xcol[m] * weight;
      }
    }
    int j = 0;
    while (j < d_in && ++idx[j] == dims[output_order + j]) { idx[j] = 0; ++j; }
  }
  std::vector< std::vector<double> > S(r, std::vector<double>(n));
  NumericMatrix R(n, q);
  for (int i = 0; i < r; ++i) {
    matvec("N", n, dims[output_order], F[i][0].data(),
           U[i][output_order].data(), S[i].data());
    const std::vector<double> u_out = kron_factors(U[i], 0, output_order);
    for (int b = 0; b < q; ++b)
      for (int m = 0; m < n; ++m) R(m, b) += lambda[i] * S[i][m] * u_out[b];
  }
  for (int b = 0; b < q; ++b)
    for (int m = 0; m < n; ++m) R(m, b) -= Y(m, b);

  // Steps 2 and 3, in the order order_i.
  List grams(r);
  std::vector<double> s_new(n), r_out(n), r_in(q);
  for (int t = 0; t < r; ++t) {
    const int i = order_i[t] - 1;
    const FactorVectors& Ui = U[i];
    const std::vector<double>& s = S[i];
    const std::vector<double> u_out = kron_factors(Ui, 0, output_order);
    matvec("N", n, q, R.begin(), u_out.data(), r_out.data());
    matvec("T", n, q, R.begin(), s.data(), r_in.data());

    FactorVectors Unew;
    double lambda_new;
    if (!rgn) {
      FactorVectors g(d);
      double full = 0.0;
      for (int m = 0; m < n; ++m) full += s[m] * r_out[m];
      for (int k = 0; k < output_order; ++k)
        g[k] = contract_except(r_in, Ui, 0, output_order, k);
      for (int j = 0; j < d_in; ++j) {
        g[output_order + j].resize(dims[output_order + j]);
        matvec("T", n, dims[output_order + j], F[i][j].data(), r_out.data(),
               g[output_order + j].data());
      }
      exact_tangent_hosvd(Ui, g, lambda[i], alpha, full, Unew, lambda_new);
    } else {
      // Target contractions: T u_out and T' s.
      double uu = 0.0, ss = 0.0;
      for (int b = 0; b < q; ++b) uu += u_out[b] * u_out[b];
      for (int m = 0; m < n; ++m) ss += s[m] * s[m];
      std::vector<double> t_out(n), t_in(q);
      for (int m = 0; m < n; ++m) t_out[m] = lambda[i] * s[m] * uu - r_out[m];
      for (int b = 0; b < q; ++b) t_in[b] = lambda[i] * u_out[b] * ss - r_in[b];

      // A = [s, F_k Q_k], its Gram matrix and A' (T u_out).
      int df_in = 1;
      for (int j = 0; j < d_in; ++j) df_in += dims[output_order + j] - 1;
      std::vector<double> A((R_xlen_t)n * df_in);
      std::copy(s.begin(), s.end(), A.begin());
      std::vector< std::vector<double> > hv(d_in), hcoef(d_in);
      int col = 1;
      for (int j = 0; j < d_in; ++j) {
        const int pk = dims[output_order + j];
        householder(Ui[output_order + j], hv[j], hcoef[j]);
        std::vector<double> Fv(n);
        matvec("N", n, pk, F[i][j].data(), hv[j].data(), Fv.data());
        for (int a = 1; a < pk; ++a, ++col)
          for (int m = 0; m < n; ++m)
            A[m + (R_xlen_t)n * col] = F[i][j][m + (R_xlen_t)n * a] - Fv[m] * hcoef[j][a - 1];
      }
      // A'A as crossprod() in R: BLAS dsyrk, upper triangle copied.
      NumericMatrix gram(df_in, df_in);
      const double one = 1.0, zero = 0.0;
      F77_CALL(dsyrk)("U", "T", &df_in, &n, &one, A.data(), &n, &zero,
                      gram.begin(), &df_in FCONE FCONE);
      for (int c2 = 0; c2 < df_in; ++c2)
        for (int c1 = c2 + 1; c1 < df_in; ++c1) gram(c1, c2) = gram(c2, c1);
      std::vector<double> x(df_in);
      matvec("T", n, df_in, A.data(), t_out.data(), x.data());
      const double gram_ss = gram(0, 0);
      for (int c = 0; c < df_in; ++c) gram(c, c) += ridge;
      grams[i] = gram;
      solve_linear(std::vector<double>(gram.begin(), gram.end()), x, df_in);

      // The tangent vector (a, w) and its retraction.
      FactorVectors w(d);
      std::vector<double> b(d, 0.0);
      for (int k = 0; k < output_order; ++k) {
        std::vector<double> v = contract_except(t_in, Ui, 0, output_order, k);
        double parallel = 0.0;
        for (int a = 0; a < dims[k]; ++a) parallel += Ui[k][a] * v[a];
        w[k].resize(dims[k]);
        for (int a = 0; a < dims[k]; ++a)
          w[k][a] = (v[a] - parallel * Ui[k][a]) / (gram_ss + ridge);
      }
      col = 1;
      for (int j = 0; j < d_in; ++j) {
        const int pk = dims[output_order + j];
        double coef_dot = 0.0;
        for (int a = 1; a < pk; ++a) coef_dot += hcoef[j][a - 1] * x[col + a - 1];
        std::vector<double>& wk = w[output_order + j];
        wk.assign(pk, 0.0);
        for (int a = 1; a < pk; ++a) wk[a] = x[col + a - 1];
        for (int a = 0; a < pk; ++a) wk[a] -= hv[j][a] * coef_dot;
        col += pk - 1;
      }
      for (int k = 0; k < d; ++k) {
        double nrm = 0.0;
        for (double value : w[k]) nrm = std::hypot(nrm, value);
        b[k] = nrm;
      }
      tangent_hosvd(Ui, x[0], w, b, Unew, lambda_new);
    }
    if (lambda_new < 0.0) {
      lambda_new = -lambda_new;
      for (double& value : Unew[0]) value = -value;
    }
    if (!std::isfinite(lambda_new) || lambda_new <= std::numeric_limits<double>::epsilon())
      stop("Component %d retracted to a zero/nonfinite tensor.", i + 1);

    // Step 3.
    const std::vector<double> u_in_new = kron_factors(Unew, output_order, d);
    const std::vector<double> u_out_new = kron_factors(Unew, 0, output_order);
    matvec("N", n, p_in, xptr, u_in_new.data(), s_new.data());
    for (int b = 0; b < q; ++b)
      for (int m = 0; m < n; ++m)
        R(m, b) += lambda_new * s_new[m] * u_out_new[b] - lambda[i] * s[m] * u_out[b];
    U[i] = Unew;
    lambda[i] = lambda_new;
  }
  return List::create(Named("components") = write_components(lambda, U),
    Named("residual") = R, Named("grams") = grams);
}
