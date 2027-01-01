// Six-class multinomial elastic net for one regime and one ordered Potts label sweep.
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
using std::vector;
using std::max;
using std::min;
typedef vector<double> V;
static const int K = 6;

struct Info { double ll, pen, kkt; double q() const { return ll - pen; } };

// Maximises loglik - kappa * sum(alpha |b| + (1 - alpha) b^2 / 2). The intercepts are not penalised.
struct Local {
  int n, p, m, N;
  double kappa, alpha;
  const double *X;
  const int *Y;
  vector<int> ix;
  V mu, sd, xx;
  double xv(int i, int j) const { return j ? X[ix[i] + (j - 1) * N] : 1.; }
  Local(const double *x, const int *y, int N0, int p0, const int *labels, int g, double kap, double a)
      : p(p0), N(N0), kappa(kap), alpha(a), X(x), Y(y) {
    for (int i = 0; i < N; i++) if (labels[i] == g) ix.push_back(i);
    n = ix.size(); m = (n + 7) / 8;
    mu.assign(p, 0.); sd.assign(p, 1.); xx.resize(m * p * 8);
    if (!n) throw std::runtime_error("Empty group");
    for (int j = 1; j < p; j++) {
      double v = 0., w = 0.;
      for (int i = 0; i < n; i++) v += xv(i, j);
      mu[j] = v / n;
      for (int i = 0; i < n; i++) { double d = xv(i, j) - mu[j]; w += d * d; }
      sd[j] = std::sqrt(max(.0001, (w + kappa * (1 - alpha)) / n));
    }
    for (int j = 0; j < p; j++) for (int i = 0; i < n; i++)
      xx[((i / 8) * p + j) * 8 + (i % 8)] = (xv(i, j) - mu[j]) / sd[j];
  }
  V unscale(const V &b) const {
    V v = b;
    for (int j = 1; j < p; j++) for (int k = 0; k < K; k++) {
      int a = j * K + k;
      v[a] /= sd[j]; v[k] -= mu[j] * v[a];
    }
    double avg = 0.;
    for (int k = 0; k < K; k++) avg += v[k] / K;
    for (int k = 0; k < K; k++) v[k] -= avg;
    return v;
  }
  Info assess(const V &v) const {
    V eta(n * K, 0.);
    for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) {
      double x = xv(i, j);
      for (int k = 0; k < K; k++) eta[K * i + k] += x * v[K * j + k];
    }
    double ll = 0., pen = 0., e = 0.;
    for (int i = 0; i < n; i++) {
      double *z = &eta[K * i]; double top = *std::max_element(z, z + K), den = 0.;
      int cl = Y[ix[i]] - 1; ll += z[cl] - top;
      for (int k = 0; k < K; k++) { z[k] = std::exp(z[k] - top); den += z[k]; }
      ll -= std::log(den);
      for (int k = 0; k < K; k++) z[k] /= den;
      z[cl] -= 1.;
    }
    for (int j = 0; j < p; j++) {
      V s(K, 0.);
      for (int i = 0; i < n; i++) { double x = xv(i, j); for (int k = 0; k < K; k++) s[k] += x * eta[K * i + k]; }
      for (int k = 0; k < K; k++) {
        double b = v[j * K + k], d = s[k];
        if (!std::isfinite(d) || !std::isfinite(b)) {
          const double inf = std::numeric_limits<double>::infinity();
          return {-inf, 0, inf};
        }
        if (j) {
          pen += kappa * (alpha * std::abs(b) + .5 * (1 - alpha) * b * b);
          d += kappa * (1 - alpha) * b;
          d = b == 0 ? max(0., std::abs(d) - kappa * alpha) : std::abs(d + std::copysign(kappa * alpha, b));
        }
        e = max(e, std::abs(d));
      }
    }
    return {ll, pen, e / n};
  }
  void gradient(const V &b, V &grad) const {
    V z(K);
    std::fill(grad.begin(), grad.end(), 0.);
    for (int i = 0; i < n; ++i) {
      std::fill(z.begin(), z.end(), 0.);
      const double *x = &xx[(i / 8) * p * 8 + i % 8];
      for (int j = 0; j < p; ++j) for (int k = 0; k < K; ++k) z[k] += x[8 * j] * b[j * K + k];
      double top = *std::max_element(z.begin(), z.end()), d = 0;
      for (double &t : z) { t = std::exp(t - top); d += t; }
      for (double &t : z) t /= d;
      z[Y[ix[i]] - 1] -= 1.;
      for (int j = 0; j < p; ++j) for (int k = 0; k < K; ++k) grad[j * K + k] += x[8 * j] * z[k];
    }
    for (double &v : grad) v /= n;
  }
  // Accelerated proximal gradient with restarts.
  V solve(const double *prior, bool warm, double tol, int limit, double *stat) {
    int size = p * K;
    V b(size, 0.), g(size), v(size), prev(size), gp(size), w(size);
    for (int i : ix) b[Y[i] - 1]++;
    double av = 0;
    for (int k = 0; k < K; k++) { b[k] = std::log(b[k] / n); av += b[k] / K; }
    for (int k = 0; k < K; k++) b[k] -= av;
    Info base = assess(b);
    if (warm) {
      V raw(prior, prior + size);
      Info old = assess(raw);
      if (old.q() > base.q()) {
        b = raw; base = old;
        for (int j = 1; j < p; j++) for (int k = 0; k < K; k++) { b[k] += mu[j] * raw[j * K + k]; b[j * K + k] *= sd[j]; }
      }
    }
    double target = base.q(), best = target, h = .15, t = 1;
    Info sol = base; v = b; V bestb = b;
    int iter = 0; bool ok = false;
    for (iter = 1; iter <= limit; iter++) {
      gradient(v, g);
      if (iter > 1) {
        double a = 0., d = 0.;
        for (int i = 0; i < size; i++) { double diff = v[i] - prev[i]; a += diff * diff; d += diff * (g[i] - gp[i]); }
        if (d > 1.e-22) h = min(h * 1.07, max(.00005, min(20., .88 * a / d)));
      }
      double restart = 0.;
      for (int j = 0; j < p; j++) {
        double cut = h * kappa * alpha / (n * sd[j]), fact = 1. / (1 + h * kappa * (1 - alpha) / (n * sd[j] * sd[j]));
        for (int k = 0; k < K; k++) {
          int i = j * K + k; double x = v[i] - h * g[i];
          w[i] = j ? std::copysign(max(0., std::abs(x) - cut) * fact, x) : x;
          restart += (v[i] - w[i]) * (w[i] - b[i]);
        }
      }
      double tn = (1 + std::sqrt(1 + 4 * t * t)) * .5, mom = (t - 1) / tn;
      if (restart > 0) { tn = 1; mom = 0; }
      gp = g; prev = v;
      for (int i = 0; i < size; i++) v[i] = w[i] + mom * (w[i] - b[i]);
      b.swap(w); t = tn;
      if (iter % 16 == 0 || iter == limit) {
        V raw = unscale(b); Info test = assess(raw);
        if (std::isfinite(test.q()) && test.q() >= target - 1.e-8 && test.kkt <= tol) { ok = true; sol = test; bestb = b; break; }
        if (test.q() > best) { best = test.q(); bestb = b; sol = test; }
        if (!std::isfinite(test.q()) || test.q() < best - 1.e-6) { v = b = bestb; t = 1; h = max(.0001, h * .5); }
      }
    }
    stat[0] = ok ? 1 : 0; stat[1] = min(iter, limit); stat[2] = sol.ll; stat[3] = sol.pen; stat[4] = sol.kkt; stat[5] = target;
    return unscale(bestb);
  }
};

#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

// dims: records, predictors, regime (1-based). opts: kappa, alpha, warm, tolerance, iterations.
API void fit_regime(double *x, int *y, int *labels, int *dims, double *opts, double *prior, double *out) {
  int n = dims[0], p = dims[1] + 1, j = dims[2];
  out[p * K] = 0.;
  try {
    vector<int> counts(K, 0);
    for (int i = 0; i < n; i++) if (labels[i] == j) counts[y[i] - 1]++;
    if (*std::min_element(counts.begin(), counts.end()) == 0) return;
    Local loc(x, y, n, p, labels, j, opts[0], opts[1]);
    V b = loc.solve(prior, opts[2] != 0, opts[3], int(opts[4]), out + p * K);
    std::copy(b.begin(), b.end(), out);
  } catch (...) { out[p * K] = 0.; }
}

// One sweep with exact pseudo-likelihood changes. Labels are 0-based and updated in place.
API double sweep(int G, int n, int lo, int *u, int *order, int *ptr, int *nb, int *cc, double *ll, double phi) {
  vector<int> S(G * n), cnt(G), C(G * K);
  for (int i = 0; i < n; i++) {
    cnt[u[i]]++;
    for (int k = 0; k < K; k++) C[u[i] * K + k] += cc[K * i + k];
    for (int j = ptr[i]; j < ptr[i + 1]; j++) S[G * i + u[nb[j]]]++;
  }
  V e(G);
  auto norm = [&](int i, int a, int b) {
    for (int k = 0; k < G; k++) e[k] = phi * (S[G * i + k] + (k == b) - (k == a));
    double top = *std::max_element(e.begin(), e.end()), total = 0;
    for (int k = 0; k < G; k++) total += std::exp(e[k] - top);
    return top + std::log(total);
  };
  V z(n);
  for (int i = 0; i < n; i++) z[i] = norm(i, -1, -1);
  double gain = 0;
  for (int l = 0; l < n; l++) {
    int i = order[l], a = u[i], h = a;
    bool ok = cnt[a] > lo;
    for (int k = 0; k < K; k++) if (C[a * K + k] - cc[K * i + k] < 3) ok = false;
    if (!ok) continue;
    double best = 1e-10;
    for (int b = 0; b < G; b++) if (b != a) {
      double v = ll[G * i + b] - ll[G * i + a] + phi * (S[G * i + b] - S[G * i + a]);
      for (int j = ptr[i]; j < ptr[i + 1]; j++) { int r = nb[j]; v += phi * ((u[r] == b) - (u[r] == a)) + z[r] - norm(r, a, b); }
      if (v > best) { h = b; best = v; }
    }
    if (h == a) continue;
    u[i] = h; cnt[a]--; cnt[h]++; gain += best;
    for (int k = 0; k < K; k++) { C[a * K + k] -= cc[K * i + k]; C[h * K + k] += cc[K * i + k]; }
    for (int j = ptr[i]; j < ptr[i + 1]; j++) { int r = nb[j]; S[G * r + a]--; S[G * r + h]++; z[r] = norm(r, -1, -1); }
  }
  return gain;
}
