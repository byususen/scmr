// Penalised multinomial regression for one regime, and the Potts label sweep.
// Portable C++11 for any number of classes. Iterative gradients use single
// precision; every objective value and KKT check uses double precision.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

typedef std::vector<double> Vec;

struct Info {
  double ll, pen, kkt;
  double q() const { return ll - pen; }
};

#if defined(__GNUC__) || defined(__clang__)
typedef float Lane4 __attribute__((vector_size(16)));
#define SCMR_VECTOR 1
#endif

static const int LANE = 4;

static void check_interrupt(void *) { R_CheckUserInterrupt(); }
static bool interrupted() { return R_ToplevelExec(check_interrupt, NULL) == FALSE; }

// exp for x <= 0, accurate to single precision
static inline float exp_fast(float x) {
  x = x < -80.f ? -80.f : x;
  const float f = (float)(int)(x * 1.442695040889f - .5f);
  const float r = x - f * .6931471805599453f;
  float a = 1.f / 720.f;
  a = a * r + 1.f / 120.f; a = a * r + 1.f / 24.f; a = a * r + 1.f / 6.f;
  a = a * r + .5f; a = a * r + 1.f; a = a * r + 1.f;
  const int bits = ((int)f + 127) << 23;
  float scale;
  std::memcpy(&scale, &bits, sizeof scale);
  return a * scale;
}

// Turns K rows of LANE linear predictors into probability minus indicator.
static inline void residuals(float *zb, const int *cl, int K) {
  for (int l = 0; l < LANE; l++) {
    float mx = zb[l], den = 0.f;
    for (int k = 1; k < K; k++) mx = std::max(mx, zb[k * LANE + l]);
    for (int k = 0; k < K; k++) { zb[k * LANE + l] = exp_fast(zb[k * LANE + l] - mx); den += zb[k * LANE + l]; }
    for (int k = 0; k < K; k++) zb[k * LANE + l] = zb[k * LANE + l] / den - (cl[l] == k + 1 ? 1.f : 0.f);
  }
}

// Gradient of the mean negative log-likelihood, summed by lane in gf.
static void accumulate(const float *xx, const int *yy, int blocks, int p, int K, const float *bf, float *gf) {
  std::vector<float> zb((size_t)K * LANE);
  for (int t = 0; t < blocks; t++) {
    const float *x = xx + (size_t)t * p * LANE;
    std::fill(zb.begin(), zb.end(), 0.f);
    for (int j = 0; j < p; j++)
      for (int k = 0; k < K; k++)
        for (int l = 0; l < LANE; l++) zb[k * LANE + l] += x[LANE * j + l] * bf[j * K + k];
    residuals(&zb[0], yy + (size_t)t * LANE, K);
    for (int j = 0; j < p; j++)
      for (int k = 0; k < K; k++)
        for (int l = 0; l < LANE; l++) gf[(size_t)(j * K + k) * LANE + l] += x[LANE * j + l] * zb[k * LANE + l];
  }
}

#ifdef SCMR_VECTOR
// The same with the number of classes known at compile time, so that sums stay in registers.
static inline Lane4 load(const float *a) { Lane4 v; std::memcpy(&v, a, sizeof v); return v; }
static inline void store(float *a, Lane4 v) { std::memcpy(a, &v, sizeof v); }
template <int K>
static void accumulate_k(const float *xx, const int *yy, int blocks, int p, const float *bf, float *gf) {
  for (int t = 0; t < blocks; t++) {
    const float *x = xx + (size_t)t * p * LANE;
    Lane4 z[K];
    for (int k = 0; k < K; k++) z[k] = Lane4() * 0.f;
    for (int j = 0; j < p; j++) {
      const Lane4 a = load(x + LANE * j);
      for (int k = 0; k < K; k++) z[k] += a * bf[j * K + k];
    }
    float zb[K * LANE];
    for (int k = 0; k < K; k++) store(zb + k * LANE, z[k]);
    residuals(zb, yy + (size_t)t * LANE, K);
    for (int k = 0; k < K; k++) z[k] = load(zb + k * LANE);
    for (int j = 0; j < p; j++) {
      const Lane4 a = load(x + LANE * j);
      float *g = gf + (size_t)j * K * LANE;
      for (int k = 0; k < K; k++) store(g + k * LANE, load(g + k * LANE) + a * z[k]);
    }
  }
}
#endif

// Maximises  loglik - kappa * sum(alpha |b| + (1 - alpha) b^2 / 2)  over intercepts and slopes.
class Local {
  int n, p, K, blocks;
  double kappa, alpha;
  const double *X;
  const int *Y;
  Vec mu, sd;
  std::vector<float> xx;
  std::vector<int> yy;
  double xv(int i, int j) const { return j ? X[i + (R_xlen_t)(j - 1) * n] : 1.; }

public:
  Local(const double *x, const int *y, int n_, int p_, int K_, double kap, double al)
      : n(n_), p(p_), K(K_), blocks((n_ + LANE - 1) / LANE), kappa(kap), alpha(al), X(x), Y(y),
        mu(p_, 0.), sd(p_, 1.), xx((size_t)blocks * p_ * LANE, 0.f), yy((size_t)blocks * LANE, 0) {
    for (int j = 1; j < p; j++) {
      double v = 0., w = 0.;
      for (int i = 0; i < n; i++) v += xv(i, j);
      mu[j] = v / n;
      for (int i = 0; i < n; i++) { const double d = xv(i, j) - mu[j]; w += d * d; }
      sd[j] = std::sqrt(std::max(.0001, (w + kappa * (1 - alpha)) / n));
    }
    for (int j = 0; j < p; j++)
      for (int i = 0; i < n; i++)
        xx[((size_t)(i / LANE) * p + j) * LANE + i % LANE] = (float)((xv(i, j) - mu[j]) / sd[j]);
    for (int i = 0; i < n; i++) yy[i] = Y[i];
  }

  Vec unscale(const Vec &b) const {
    Vec v = b;
    for (int j = 1; j < p; j++)
      for (int k = 0; k < K; k++) {
        const int a = j * K + k;
        v[a] /= sd[j];
        v[k] -= mu[j] * v[a];
      }
    return v;
  }

  Info assess(const Vec &v) const {
    Vec eta((size_t)n * K, 0.), s(K);
    for (int j = 0; j < p; j++)
      for (int i = 0; i < n; i++) {
        const double x = xv(i, j);
        for (int k = 0; k < K; k++) eta[(size_t)K * i + k] += x * v[K * j + k];
      }
    double ll = 0., pen = 0., e = 0.;
    for (int i = 0; i < n; i++) {
      double *z = &eta[(size_t)K * i];
      const double top = *std::max_element(z, z + K);
      double den = 0.;
      const int cl = Y[i] - 1;
      ll += z[cl] - top;
      for (int k = 0; k < K; k++) { z[k] = std::exp(z[k] - top); den += z[k]; }
      ll -= std::log(den);
      for (int k = 0; k < K; k++) z[k] /= den;
      z[cl] -= 1.;
    }
    for (int j = 0; j < p; j++) {
      std::fill(s.begin(), s.end(), 0.);
      for (int i = 0; i < n; i++) {
        const double x = xv(i, j);
        for (int k = 0; k < K; k++) s[k] += x * eta[(size_t)K * i + k];
      }
      for (int k = 0; k < K; k++) {
        const double b = v[j * K + k];
        double d = s[k];
        if (!std::isfinite(d) || !std::isfinite(b)) {
          Info bad = {-std::numeric_limits<double>::infinity(), 0., std::numeric_limits<double>::infinity()};
          return bad;
        }
        if (j) {
          pen += kappa * (alpha * std::fabs(b) + .5 * (1 - alpha) * b * b);
          d += kappa * (1 - alpha) * b;
          d = b == 0 ? std::max(0., std::fabs(d) - kappa * alpha)
                     : std::fabs(d + (b > 0 ? 1. : -1.) * kappa * alpha);
        }
        e = std::max(e, std::fabs(d));
      }
    }
    Info out = {ll, pen, e / n};
    return out;
  }

  void gradient(const Vec &b, Vec &grad) const {
    std::vector<float> bf(b.begin(), b.end()), gf((size_t)p * K * LANE, 0.f);
    const float *x = &xx[0], *c = &bf[0];
    const int *cl = &yy[0];
    float *g = &gf[0];
    switch (K) {
#ifdef SCMR_VECTOR
      case 2: accumulate_k<2>(x, cl, blocks, p, c, g); break;
      case 3: accumulate_k<3>(x, cl, blocks, p, c, g); break;
      case 4: accumulate_k<4>(x, cl, blocks, p, c, g); break;
      case 5: accumulate_k<5>(x, cl, blocks, p, c, g); break;
      case 6: accumulate_k<6>(x, cl, blocks, p, c, g); break;
      case 7: accumulate_k<7>(x, cl, blocks, p, c, g); break;
      case 8: accumulate_k<8>(x, cl, blocks, p, c, g); break;
#endif
      default: accumulate(x, cl, blocks, p, K, c, g);
    }
    for (int i = 0; i < p * K; i++) {  // padding rows have x = 0 and add nothing
      double v = 0;
      for (int l = 0; l < LANE; l++) v += gf[(size_t)LANE * i + l];
      grad[i] = v / n;
    }
  }

  // Accelerated proximal gradient with restarts. stat: converged, iterations, ll, penalty, KKT, starting objective.
  Vec solve(const double *prior, bool warm, double tol, int limit, double *stat) {
    const int size = p * K;
    Vec b(size, 0.), g(size), v(size), prev(size), gp(size), w(size);
    for (int i = 0; i < n; i++) b[Y[i] - 1]++;
    double av = 0;
    for (int k = 0; k < K; k++) { b[k] = std::log(b[k] / n); av += b[k] / K; }
    for (int k = 0; k < K; k++) b[k] -= av;
    Info base = assess(b);
    if (warm) {
      Vec raw(prior, prior + size);
      const Info old = assess(raw);
      if (old.q() > base.q()) {
        b = raw; base = old;
        for (int j = 1; j < p; j++)
          for (int k = 0; k < K; k++) { b[k] += mu[j] * raw[j * K + k]; b[j * K + k] *= sd[j]; }
      }
    }
    const double target = base.q();
    double best = target, h = .15, t = 1;
    Info sol = base;
    v = b;
    Vec bestb = b;
    int iter = 0;
    bool ok = false;
    for (iter = 1; iter <= limit; iter++) {
      if (iter % 64 == 0 && interrupted()) { stat[0] = -1; return bestb; }
      gradient(v, g);
      if (iter > 1) {
        double a = 0., d = 0.;
        for (int i = 0; i < size; i++) {
          const double diff = v[i] - prev[i];
          a += diff * diff; d += diff * (g[i] - gp[i]);
        }
        if (d > 1.e-22) h = std::min(h * 1.07, std::max(.00005, std::min(20., .88 * a / d)));
      }
      double restart = 0.;
      for (int j = 0; j < p; j++) {
        const double cut = h * kappa * alpha / (n * sd[j]);
        const double fact = 1. / (1 + h * kappa * (1 - alpha) / (n * sd[j] * sd[j]));
        for (int k = 0; k < K; k++) {
          const int i = j * K + k;
          const double x = v[i] - h * g[i];
          w[i] = j ? (x < 0 ? -1. : 1.) * std::max(0., std::fabs(x) - cut) * fact : x;
          restart += (v[i] - w[i]) * (w[i] - b[i]);
        }
      }
      double tn = (1 + std::sqrt(1 + 4 * t * t)) * .5, mom = (t - 1) / tn;
      if (restart > 0) { tn = 1; mom = 0; }
      gp = g; prev = v;
      for (int i = 0; i < size; i++) v[i] = w[i] + mom * (w[i] - b[i]);
      b.swap(w);
      t = tn;
      if (iter % 16 == 0 || iter == limit) {
        const Vec raw = unscale(b);
        const Info test = assess(raw);
        if (std::isfinite(test.q()) && test.q() >= target - 1.e-8 && test.kkt <= tol) {
          ok = true; sol = test; bestb = b;
          break;
        }
        if (test.q() > best) { best = test.q(); bestb = b; sol = test; }
        if (!std::isfinite(test.q()) || test.q() < best - 1.e-6) {
          v = b = bestb; t = 1; h = std::max(.0001, h * .5);
        }
      }
    }
    stat[0] = ok ? 1 : 0; stat[1] = std::min(iter, limit); stat[2] = sol.ll;
    stat[3] = sol.pen; stat[4] = sol.kkt; stat[5] = target;
    return unscale(bestb);
  }
};

// x: n x q matrix, y: 1..K, prior: K(q + 1) vector, opts: kappa, alpha, warm, tol, limit, K
extern "C" SEXP scmr_solve(SEXP x, SEXP y, SEXP prior, SEXP opts) {
  const double *o = REAL(opts);
  const int n = Rf_nrows(x), p = Rf_ncols(x) + 1, K = (int)o[5];
  if (n < 1 || Rf_xlength(y) != n || Rf_xlength(prior) != (R_xlen_t)p * K) Rf_error("Solver input has the wrong size.");
  SEXP ans = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)p * K + 6));
  double *stat = REAL(ans) + (R_xlen_t)p * K;
  {
    Local local(REAL(x), INTEGER(y), n, p, K, o[0], o[1]);
    const Vec b = local.solve(REAL(prior), o[2] != 0, o[3], (int)o[4], stat);
    std::copy(b.begin(), b.end(), REAL(ans));
  }
  UNPROTECT(1);
  if (stat[0] < 0) Rf_error("Interrupted by the user.");
  return ans;
}

// One ordered sweep of single-node moves with the exact change of the Potts pseudo-likelihood.
extern "C" SEXP scmr_sweep(SEXP LL, SEXP init, SEXP NB, SEXP ord, SEXP Phi, SEXP CC, SEXP limits) {
  const int m = Rf_nrows(LL), G = Rf_ncols(LL), K = Rf_ncols(CC);
  const int *c = INTEGER(CC), *lo = INTEGER(limits);
  const double *L = REAL(LL), phi = Rf_asReal(Phi);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, m + 1));
  {
    std::vector<int> a(m), units(G, 0), classes(G * K, 0), S((size_t)m * G, 0);
    for (int i = 0; i < m; i++) {
      a[i] = INTEGER(init)[i] - 1;
      units[a[i]]++;
      for (int k = 0; k < K; k++) classes[a[i] * K + k] += c[i + k * m];
    }
    for (int i = 0; i < m; i++) {
      SEXP nb = VECTOR_ELT(NB, i);
      for (int q = 0; q < Rf_length(nb); q++) S[(size_t)i * G + a[INTEGER(nb)[q] - 1]]++;
    }
    struct Norm {
      const std::vector<int> &S; int G; double phi;
      double operator()(int i, int old, int h) const {
        double mx = -std::numeric_limits<double>::infinity(), d = 0;
        for (int g = 0; g < G; g++) mx = std::max(mx, phi * (S[(size_t)i * G + g] + (h == g) - (old == g)));
        for (int g = 0; g < G; g++) d += std::exp(phi * (S[(size_t)i * G + g] + (h == g) - (old == g)) - mx);
        return mx + std::log(d);
      }
    } norm = {S, G, phi};
    Vec nc(m);
    for (int i = 0; i < m; i++) nc[i] = norm(i, -1, -1);
    double gain = 0;
    for (int t = 0; t < m; t++) {
      const int i = INTEGER(ord)[t] - 1, old = a[i];
      bool ok = units[old] > lo[0];
      for (int k = 0; k < K; k++) if (classes[old * K + k] - c[i + k * m] < lo[k + 1]) ok = false;
      if (!ok) continue;
      SEXP nb = VECTOR_ELT(NB, i);
      int best = old;
      double high = 1.e-10;
      for (int h = 0; h < G; h++) if (h != old) {
        double v = L[i + h * m] - L[i + old * m] + phi * (S[(size_t)i * G + h] - S[(size_t)i * G + old]);
        for (int q = 0; q < Rf_length(nb); q++) {
          const int r = INTEGER(nb)[q] - 1;
          v += phi * ((a[r] == h) - (a[r] == old)) + nc[r] - norm(r, old, h);
        }
        if (v > high) { best = h; high = v; }
      }
      if (best == old) continue;
      a[i] = best; units[old]--; units[best]++; gain += high;
      for (int k = 0; k < K; k++) { classes[old * K + k] -= c[i + k * m]; classes[best * K + k] += c[i + k * m]; }
      for (int q = 0; q < Rf_length(nb); q++) {
        const int r = INTEGER(nb)[q] - 1;
        S[(size_t)r * G + old]--; S[(size_t)r * G + best]++;
        nc[r] = norm(r, -1, -1);
      }
    }
    for (int i = 0; i < m; i++) REAL(out)[i] = a[i] + 1;
    REAL(out)[m] = gain;
  }
  UNPROTECT(1);
  return out;
}

static const R_CallMethodDef calls[] = {
  {"scmr_solve", (DL_FUNC)&scmr_solve, 4},
  {"scmr_sweep", (DL_FUNC)&scmr_sweep, 7},
  {NULL, NULL, 0}
};

extern "C" void R_init_scmr(DllInfo *dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
