// ContigSieve: reference-free metagenomic contig binning from tetranucleotide
// composition and per-sample coverage, with null models calibrated at run time
// on the input assembly itself (no external or pre-fitted models).
//
// Build: see ../build.sh.  Usage: see ../run.sh and ../NOTES.md.
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

constexpr int K = 136;  // canonical tetranucleotides

int8_t B2[256];
int CANON[256];

void init_tables() {
  for (int i = 0; i < 256; i++) B2[i] = -1;
  B2['A'] = B2['a'] = 0;
  B2['C'] = B2['c'] = 1;
  B2['G'] = B2['g'] = 2;
  B2['T'] = B2['t'] = 3;
  int idx[256];
  for (int i = 0; i < 256; i++) idx[i] = -1;
  int next = 0;
  for (int code = 0; code < 256; code++) {
    int rc = 0;
    for (int p = 0; p < 4; p++) {
      int b = (code >> (2 * p)) & 3;
      rc = (rc << 2) | (3 - b);
    }
    int c = std::min(code, rc);
    if (idx[c] < 0) idx[c] = next++;
    CANON[code] = idx[c];
  }
  if (next != K) {
    fprintf(stderr, "internal error: %d canonical tetramers\n", next);
    exit(2);
  }
}

void count_tnf(const char* s, size_t n, double* out) {
  int code = 0, valid = 0;
  for (size_t i = 0; i < n; i++) {
    int b = B2[(unsigned char)s[i]];
    if (b < 0) {
      valid = 0;
      code = 0;
      continue;
    }
    code = ((code << 2) | b) & 255;
    if (++valid >= 4) out[CANON[code]] += 1.0;
  }
}

void count_gc(const char* s, size_t n, double& gc, double& at) {
  long g = 0, t = 0;
  for (size_t i = 0; i < n; i++) {
    int b = B2[(unsigned char)s[i]];
    if (b < 0) continue;
    t++;
    if (b == 1 || b == 2) g++;
  }
  gc = (double)g;
  at = (double)t;
}

// ---------------------------------------------------------------- parameters
struct Params {
  std::string fasta, depth, bams, out;
  int threads = 1;
  int min_keep = 1000;     // contigs shorter than this are never output
  int min_cluster = 1500;  // contigs used in graph clustering
  int knn = 15;
  double pseudo = 0.5;     // TNF pseudocount per tetramer
  double eps = 1.0;        // coverage pseudo-depth in log transform
  double eta0 = 0.02;      // per-contig systematic log-coverage SD
  double eta_c = 0.04;     // comparison floor SD for cluster-level tests
  double tnf_mult = 1.0;   // multiplier on calibrated TNF null quantile
  int tnf_level = 3;       // which quantile (0:q50 1:q90 2:q95 3:q99)
  double cov_p = 0.999;    // chi-square acceptance level for coverage
  double recruit_tnf_mult = 1.0;
  int recruit_tnf_level = 2;
  double recruit_cov_p = 0.99;
  double recruit_margin = 2.0;  // best vs second-best score gap
  double gc_mult = 0.0;         // multiplier on calibrated GC null quantile (0 = off)
  double gc_w = 0.0;            // weight of the GC term in the ordering score
  int max_core = 50000;         // cap on contigs in the quadratic graph stage
  int rescue = 1;               // coverage-unique rescue merges (S >= 2)
  double rescue_cov_p = 0.99;
  double rescue_tnf = 2.0;      // relaxed TNF multiplier
  double rescue_proj = 4.0;     // relaxed projection multiplier
  double rescue_frac = 0.1;     // max size of rescued piece relative to target
  double rescue_min_len = 5000;
  int purify = 1;
  double purify_mult = 1.0;
  int use_bams = 1;             // read-pair links from the BAM manifest
  double bam_budget_gb = 2.0;   // compressed bytes read per BAM (prefix)
  int link_merge = 1;
  int link_mapq = 10;
  double link_min = 3.0;        // min read pairs between units
  double link_spec = 0.6;       // fraction of the smaller unit's links that must hit the partner
  double link_tnf = 2.0;        // relaxed TNF multiplier for linked merges
  double link_proj = 3.0;       // relaxed projection multiplier for linked merges
  double link_repeat_frac = 0.05;  // max relative size of a higher-coverage linked piece
  double link_max_ratio = 4.0;     // max coverage ratio of such a piece
  double link_strong = 3.0;        // links that override composition for small pieces
  double link_strong_spec = 0.8;
  double link_min_frac = 0.1;      // depth adaptation: thresholds scale with the
  double link_strong_frac = 0.25;  // median link weight (mostly true adjacencies)
  int proj_dim = 5;             // discriminant TNF directions (0 = off)
  double proj_mult = 2.0;       // multiplier on projected-TNF null quantile
  int verbose = 1;
};

// ---------------------------------------------------------------- data
struct Data {
  int n = 0, S = 0;
  std::vector<std::string> name;
  std::vector<int> len;
  std::vector<float> cnt;    // n*K TNF counts (float halves memory; exact below 2^24)
  std::vector<double> y;     // n*K scaled TNF frequency
  std::vector<double> m, v;  // n*S coverage mean, variance
  std::vector<double> x, w;  // n*S log coverage, inverse variance
  std::vector<char> has_depth;
  std::vector<double> gcn, atn;  // G+C count and A+C+G+T count
  std::vector<double> cv;        // n*S per-contig log-coverage variance
  std::vector<double> u;         // n*R discriminant-projected TNF
};

constexpr int NW = 13;
const int WSIZES[NW] = {1000, 1500, 2000, 3000, 5000, 8000, 12000, 20000, 35000, 60000, 100000, 170000, 300000};
constexpr int FRAG_CAP = 4000;

struct FragStore {
  std::vector<double> a[NW], b[NW];  // concatenated count vectors
  std::vector<double> ga[NW], gb[NW];  // GC fraction of each fragment
  int npairs[NW] = {0};
  long seen[NW] = {0};
  uint64_t rng = 0x9E3779B97F4A7C15ull;  // fixed seed: deterministic reservoir sampling
  uint64_t next() {
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return rng;
  }
};

bool read_fasta(const std::string& path, const Params& P, Data& D, FragStore& F) {
  std::ifstream in(path);
  if (!in) {
    fprintf(stderr, "cannot open FASTA %s\n", path.c_str());
    return false;
  }
  std::string line, cur_name, seq;
  std::unordered_set<std::string> seen_names;  // duplicate IDs: keep the first record
  bool have = false;
  auto flush = [&]() {
    if (!have) return;
    int L = 0;
    for (char c : seq)
      if (!isspace((unsigned char)c)) L++;
    if ((int)seq.size() >= P.min_keep && seen_names.insert(cur_name).second) {
      D.name.push_back(cur_name);
      D.len.push_back((int)seq.size());
      size_t off = D.cnt.size();
      D.cnt.resize(off + K, 0.0f);
      {
        double tmp[K] = {0};
        count_tnf(seq.data(), seq.size(), tmp);
        for (int k = 0; k < K; k++) D.cnt[off + k] = (float)tmp[k];
      }
      {
        double g, t;
        count_gc(seq.data(), seq.size(), g, t);
        D.gcn.push_back(g);
        D.atn.push_back(t);
      }
      // end-fragment pairs: uniform reservoir sample (Algorithm R) over all
      // eligible contigs, so the null does not depend on FASTA order
      for (int wi = 0; wi < NW; wi++) {
        int w = WSIZES[wi];
        if ((long)seq.size() < 3L * w) continue;
        long slot;
        if (F.npairs[wi] < FRAG_CAP) {
          slot = F.npairs[wi]++;
          F.a[wi].resize((size_t)(slot + 1) * K, 0.0);
          F.b[wi].resize((size_t)(slot + 1) * K, 0.0);
          F.ga[wi].push_back(0.5);
          F.gb[wi].push_back(0.5);
        } else {
          slot = (long)(F.next() % (uint64_t)(F.seen[wi] + 1));
          if (slot >= FRAG_CAP) slot = -1;
        }
        F.seen[wi]++;
        if (slot < 0) continue;
        size_t oa = (size_t)slot * K;
        std::fill(F.a[wi].begin() + oa, F.a[wi].begin() + oa + K, 0.0);
        std::fill(F.b[wi].begin() + oa, F.b[wi].begin() + oa + K, 0.0);
        count_tnf(seq.data(), w, &F.a[wi][oa]);
        count_tnf(seq.data() + seq.size() - w, w, &F.b[wi][oa]);
        double g, t;
        count_gc(seq.data(), w, g, t);
        F.ga[wi][slot] = t > 0 ? g / t : 0.5;
        count_gc(seq.data() + seq.size() - w, w, g, t);
        F.gb[wi][slot] = t > 0 ? g / t : 0.5;
      }
    }
    seq.clear();
  };
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') {
      flush();
      size_t e = 1;
      while (e < line.size() && !isspace((unsigned char)line[e])) e++;
      cur_name = line.substr(1, e - 1);
      have = true;
    } else {
      for (char c : line)
        if (!isspace((unsigned char)c)) seq.push_back(c);
    }
  }
  flush();
  D.n = (int)D.name.size();
  return true;
}

bool read_depth(const std::string& path, Data& D) {
  std::ifstream in(path);
  if (!in) {
    fprintf(stderr, "cannot open depth %s\n", path.c_str());
    return false;
  }
  std::string line;
  if (!std::getline(in, line)) return false;
  std::vector<std::string> hdr;
  {
    std::stringstream ss(line);
    std::string f;
    while (std::getline(ss, f, '\t')) hdr.push_back(f);
  }
  int nc = (int)hdr.size();
  if (nc < 3) {
    fprintf(stderr, "depth table has too few columns\n");
    return false;
  }
  // jgi layout: mean and "<sample>-var" column per sample; a table without any
  // "-var" column is read as means only; a table without per-sample columns
  // falls back to totalAvgDepth as a single sample.
  int nvar = 0;
  for (int c = 3; c < nc; c++)
    if (hdr[c].size() >= 4 && hdr[c].compare(hdr[c].size() - 4, 4, "-var") == 0) nvar++;
  int S = (nc - 3) / 2, base = 3;
  bool has_var = true;
  if (S < 1 || nvar == 0) {
    S = nc - 3;
    has_var = false;
  }
  if (S < 1) {
    S = 1;
    base = 2;
  }
  D.S = S;
  D.m.assign((size_t)D.n * S, 0.0);
  D.v.assign((size_t)D.n * S, 0.0);
  D.has_depth.assign(D.n, 0);
  std::unordered_map<std::string, int> idx;
  idx.reserve(D.n * 2);
  for (int i = 0; i < D.n; i++) idx[D.name[i]] = i;
  std::vector<std::string> f;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    f.clear();
    size_t st = 0;
    while (true) {
      size_t e = line.find('\t', st);
      if (e == std::string::npos) {
        f.push_back(line.substr(st));
        break;
      }
      f.push_back(line.substr(st, e - st));
      st = e + 1;
    }
    auto it = idx.find(f[0]);
    if (it == idx.end()) continue;
    int i = it->second;
    for (int s = 0; s < S; s++) {
      size_t cm = has_var ? base + 2 * s : base + s;
      double mv = cm < f.size() ? strtod(f[cm].c_str(), nullptr) : 0.0;
      double vv = (has_var && cm + 1 < f.size()) ? strtod(f[cm + 1].c_str(), nullptr) : mv;
      if (!std::isfinite(mv) || mv < 0) mv = 0;
      if (!std::isfinite(vv) || vv < 0) vv = 0;
      D.m[(size_t)i * S + s] = mv;
      D.v[(size_t)i * S + s] = vv;
    }
    D.has_depth[i] = 1;
  }
  return true;
}

// ---------------------------------------------------------------- TNF features
std::array<double, K> g_scale;  // 1/sqrt(global frequency)

void tnf_scaled(const double* c, double pseudo, double* out) {
  double tot = 0;
  for (int k = 0; k < K; k++) tot += c[k];
  double den = tot + K * pseudo;
  for (int k = 0; k < K; k++) out[k] = (c[k] + pseudo) / den * g_scale[k];
}

inline double sqdist(const double* a, const double* b) {
  double s = 0;
  for (int k = 0; k < K; k++) {
    double d = a[k] - b[k];
    s += d * d;
  }
  return s;
}

// Null model of the scaled TNF distance between two same-genome sequences of
// effective length Leff (harmonic-type mean), from fragment pairs of the input.
struct TnfNull {
  static constexpr int NL = 4;  // q50 q90 q95 q99
  std::vector<double> lw;
  std::vector<double> lq[NL];
  double cap_w = 60000;
  bool analytic = false;
  int kind = 0;  // 0: TNF distance, 1: absolute GC difference
  // tabulated quantiles on a uniform grid of log(Leff) for fast evaluation
  static constexpr int NT = 4096;
  static constexpr double TL0 = 5.298317366548036;  // log(200)
  double tstep = 0;
  std::vector<double> tab[NL];

  void build_table() {
    double l1 = std::log(cap_w);
    if (l1 <= TL0) l1 = TL0 + 1.0;
    tstep = (l1 - TL0) / (NT - 1);
    for (int lv = 0; lv < NL; lv++) {
      tab[lv].resize(NT);
      for (int t = 0; t < NT; t++) tab[lv][t] = eval(std::exp(TL0 + t * tstep), lv);
    }
  }
  // l = log(Leff); identical to eval() up to linear interpolation on the grid
  inline double eval_l(double l, int level) const {
    double f = (l - TL0) / tstep;
    if (f <= 0) return f == 0 ? tab[level][0] : eval(std::exp(l), level);
    if (f >= NT - 1) return tab[level][NT - 1];
    int t = (int)f;
    double r = f - t;
    return tab[level][t] + r * (tab[level][t + 1] - tab[level][t]);
  }

  double eval(double leff, int level) const {
    if (analytic) {
      if (kind == 1) {
        static const double zq[NL] = {0.674, 1.645, 1.96, 2.576};
        return zq[level] * std::sqrt(2.0 * 0.25 * 4.0 / std::max(leff, 200.0)) + 0.005;
      }
      // multinomial expectation (K-1)*(1/La+1/Lb) = 270/Leff with overdispersion 1.3;
      // quantile spread typical of within-genome heterogeneity
      static const double mult[NL] = {1.0, 1.8, 2.2, 3.2};
      return mult[level] * 1.3 * 270.0 / std::max(leff, 200.0);
    }
    double l = std::log(std::min(leff, cap_w));
    const auto& q = lq[level];
    int nw = (int)lw.size();
    if (l <= lw[0]) {
      double slope = -1.0;
      if (nw >= 2) slope = std::min(-0.3, std::max(-1.2, (q[1] - q[0]) / (lw[1] - lw[0])));
      return std::exp(q[0] + slope * (l - lw[0]));
    }
    if (l >= lw[nw - 1]) {
      double slope = -0.5;
      if (nw >= 2) slope = std::min(0.0, std::max(-1.2, (q[nw - 1] - q[nw - 2]) / (lw[nw - 1] - lw[nw - 2])));
      return std::exp(q[nw - 1] + slope * (l - lw[nw - 1]));
    }
    int j = 0;
    while (j + 1 < nw && lw[j + 1] < l) j++;
    double t = (l - lw[j]) / (lw[j + 1] - lw[j]);
    return std::exp(q[j] + t * (q[j + 1] - q[j]));
  }
};

double quantile_sorted(const std::vector<double>& s, double p) {
  if (s.empty()) return 0;
  double i = (s.size() - 1) * p;
  size_t lo = (size_t)i;
  size_t hi = std::min(lo + 1, s.size() - 1);
  return s[lo] + (s[hi] - s[lo]) * (i - lo);
}

TnfNull calibrate_tnf(const FragStore& F, double pseudo, int verbose) {
  TnfNull T;
  static const double lv[TnfNull::NL] = {0.5, 0.9, 0.95, 0.99};
  std::vector<double> ya(K), yb(K);
  for (int wi = 0; wi < NW; wi++) {
    int np = F.npairs[wi];
    if (np < 25) continue;
    std::vector<double> ds;
    ds.reserve(np);
    for (int p = 0; p < np; p++) {
      tnf_scaled(&F.a[wi][(size_t)p * K], pseudo, ya.data());
      tnf_scaled(&F.b[wi][(size_t)p * K], pseudo, yb.data());
      ds.push_back(sqdist(ya.data(), yb.data()));
    }
    std::sort(ds.begin(), ds.end());
    T.lw.push_back(std::log((double)WSIZES[wi]));
    for (int l = 0; l < TnfNull::NL; l++) T.lq[l].push_back(std::log(std::max(1e-12, quantile_sorted(ds, lv[l]))));
    T.cap_w = WSIZES[wi];
    if (verbose)
      fprintf(stderr, "[tnf-null] w=%d pairs=%d q50=%.4g q90=%.4g q99=%.4g\n", WSIZES[wi], np,
              quantile_sorted(ds, 0.5), quantile_sorted(ds, 0.9), quantile_sorted(ds, 0.99));
  }
  // enforce monotone non-increasing quantiles in w for stability
  for (int l = 0; l < TnfNull::NL; l++)
    for (size_t j = 1; j < T.lw.size(); j++) T.lq[l][j] = std::min(T.lq[l][j], T.lq[l][j - 1]);
  if (T.lw.size() < 2) {
    T.analytic = true;
    if (verbose) fprintf(stderr, "[tnf-null] too few long contigs; analytic fallback\n");
  }
  return T;
}

TnfNull calibrate_gc(const FragStore& F, int verbose) {
  TnfNull T;
  T.kind = 1;
  static const double lv[TnfNull::NL] = {0.5, 0.9, 0.95, 0.99};
  for (int wi = 0; wi < NW; wi++) {
    int np = F.npairs[wi];
    if (np < 25) continue;
    std::vector<double> ds;
    for (int p = 0; p < np; p++) ds.push_back(std::fabs(F.ga[wi][p] - F.gb[wi][p]));
    std::sort(ds.begin(), ds.end());
    T.lw.push_back(std::log((double)WSIZES[wi]));
    for (int l = 0; l < TnfNull::NL; l++)
      T.lq[l].push_back(std::log(std::max(2e-4, quantile_sorted(ds, lv[l]))));
    T.cap_w = WSIZES[wi];
    if (verbose)
      fprintf(stderr, "[gc-null] w=%d pairs=%d q50=%.4g q90=%.4g q99=%.4g\n", WSIZES[wi], np,
              quantile_sorted(ds, 0.5), quantile_sorted(ds, 0.9), quantile_sorted(ds, 0.99));
  }
  for (int l = 0; l < TnfNull::NL; l++)
    for (size_t j = 1; j < T.lw.size(); j++) T.lq[l][j] = std::min(T.lq[l][j], T.lq[l][j - 1]);
  if (T.lw.size() < 2) T.analytic = true;
  return T;
}

// Cyclic Jacobi eigen-decomposition of a symmetric n x n matrix (row-major).
// Eigenvectors are returned as columns of V.
void jacobi_eigen(std::vector<double> A, int n, std::vector<double>& d, std::vector<double>& V) {
  V.assign((size_t)n * n, 0.0);
  for (int i = 0; i < n; i++) V[(size_t)i * n + i] = 1.0;
  double norm = 0;
  for (double a : A) norm += a * a;
  for (int sweep = 0; sweep < 60; sweep++) {
    double off = 0;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) off += A[(size_t)p * n + q] * A[(size_t)p * n + q];
    if (off <= 1e-24 * norm) break;
    for (int p = 0; p < n; p++)
      for (int q = p + 1; q < n; q++) {
        double apq = A[(size_t)p * n + q];
        if (std::fabs(apq) < 1e-300) continue;
        double app = A[(size_t)p * n + p], aqq = A[(size_t)q * n + q];
        double theta = (aqq - app) / (2 * apq);
        double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
        double c = 1 / std::sqrt(t * t + 1), sn = t * c;
        for (int k = 0; k < n; k++) {
          double akp = A[(size_t)k * n + p], akq = A[(size_t)k * n + q];
          A[(size_t)k * n + p] = c * akp - sn * akq;
          A[(size_t)k * n + q] = sn * akp + c * akq;
        }
        for (int k = 0; k < n; k++) {
          double apk = A[(size_t)p * n + k], aqk = A[(size_t)q * n + k];
          A[(size_t)p * n + k] = c * apk - sn * aqk;
          A[(size_t)q * n + k] = sn * apk + c * aqk;
        }
        for (int k = 0; k < n; k++) {
          double vkp = V[(size_t)k * n + p], vkq = V[(size_t)k * n + q];
          V[(size_t)k * n + p] = c * vkp - sn * vkq;
          V[(size_t)k * n + q] = sn * vkp + c * vkq;
        }
      }
  }
  d.resize(n);
  for (int i = 0; i < n; i++) d[i] = A[(size_t)i * n + i];
}

// Discriminant projection of scaled TNF.  (1) PCA of the between-contig
// covariance gives a PC-dimensional subspace; (2) inside it, whiten by the
// shrunk within-sequence difference covariance estimated from fragment pairs
// of the input's own long contigs; (3) keep the R directions with the largest
// between/within variance ratio.
std::vector<double> build_projection(const FragStore& F, const std::vector<double>& y, const std::vector<int>& len,
                                     double pseudo, int R, int verbose) {
  const int PC = 20;
  int n = (int)len.size();
  int minl = 5000, cntl = 0;
  for (int i = 0; i < n; i++) cntl += len[i] >= minl;
  if (cntl < 50) minl = 2000;
  std::vector<double> mu(K, 0.0), St((size_t)K * K, 0.0), dlt(K);
  // deterministic stride subsample bounds the O(n K^2) covariance cost
  std::vector<int> use;
  for (int i = 0; i < n; i++)
    if (len[i] >= minl) use.push_back(i);
  if (use.size() > 20000) {
    std::vector<int> sub;
    double step = (double)use.size() / 20000.0;
    for (int t = 0; t < 20000; t++) sub.push_back(use[(size_t)(t * step)]);
    use.swap(sub);
  }
  double nt = 0;
  for (int i : use) {
    for (int k = 0; k < K; k++) mu[k] += y[(size_t)i * K + k];
    nt += 1;
  }
  if (nt < 20) return {};
  for (int k = 0; k < K; k++) mu[k] /= nt;
  for (int i : use) {
      for (int k = 0; k < K; k++) dlt[k] = y[(size_t)i * K + k] - mu[k];
      for (int a = 0; a < K; a++)
        for (int b = a; b < K; b++) St[(size_t)a * K + b] += dlt[a] * dlt[b];
    }
  for (int a = 0; a < K; a++)
    for (int b = a; b < K; b++) {
      St[(size_t)a * K + b] /= nt;
      St[(size_t)b * K + a] = St[(size_t)a * K + b];
    }
  std::vector<double> et, Ut;
  jacobi_eigen(St, K, et, Ut);
  std::vector<int> ord(K);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return et[a] > et[b]; });
  std::vector<double> E((size_t)PC * K);  // rows: PCs
  for (int r = 0; r < PC; r++)
    for (int k = 0; k < K; k++) E[(size_t)r * K + k] = Ut[(size_t)k * K + ord[r]];
  // within covariance in PC space from fragment pairs, each length normalised
  std::vector<double> Sw((size_t)PC * PC, 0.0), Sb((size_t)PC * PC, 0.0);
  std::vector<double> ya(K), yb(K), pd(PC);
  double nw = 0;
  for (int wi = 0; wi < NW; wi++) {
    int np = F.npairs[wi];
    if (np < 10) continue;
    std::vector<double> diffs((size_t)np * PC), dd(np);
    for (int p = 0; p < np; p++) {
      tnf_scaled(&F.a[wi][(size_t)p * K], pseudo, ya.data());
      tnf_scaled(&F.b[wi][(size_t)p * K], pseudo, yb.data());
      double tot = 0;
      for (int r = 0; r < PC; r++) {
        double s = 0;
        for (int k = 0; k < K; k++) s += E[(size_t)r * K + k] * (ya[k] - yb[k]);
        diffs[(size_t)p * PC + r] = s;
        tot += s * s;
      }
      dd[p] = tot;
    }
    std::vector<double> sd = dd;
    std::sort(sd.begin(), sd.end());
    double med = std::max(1e-12, quantile_sorted(sd, 0.5));
    for (int p = 0; p < np; p++) {
      const double* q = &diffs[(size_t)p * PC];
      for (int a = 0; a < PC; a++)
        for (int b = 0; b < PC; b++) Sw[(size_t)a * PC + b] += q[a] * q[b] / med;
      nw += 1;
    }
  }
  if (nw < 40) return {};
  for (auto& v : Sw) v /= nw;
  double alpha = std::min(1.0, 2.0 * PC / nw);
  double tr = 0;
  for (int a = 0; a < PC; a++) tr += Sw[(size_t)a * PC + a];
  for (int a = 0; a < PC; a++)
    for (int b = 0; b < PC; b++) {
      double target = a == b ? Sw[(size_t)a * PC + a] : 0.0;
      Sw[(size_t)a * PC + b] = (1 - alpha) * Sw[(size_t)a * PC + b] + alpha * target;
    }
  for (int a = 0; a < PC; a++) Sw[(size_t)a * PC + a] += 1e-2 * tr / PC;
  for (int a = 0; a < PC; a++) Sb[(size_t)a * PC + a] = et[ord[a]];  // St is diagonal in PC basis
  std::vector<double> ew, Uw;
  jacobi_eigen(Sw, PC, ew, Uw);
  std::vector<double> Wh((size_t)PC * PC, 0.0);
  for (int a = 0; a < PC; a++)
    for (int b = 0; b < PC; b++) {
      double s = 0;
      for (int c = 0; c < PC; c++)
        s += Uw[(size_t)a * PC + c] * Uw[(size_t)b * PC + c] / std::sqrt(std::max(ew[c], 1e-300));
      Wh[(size_t)a * PC + b] = s;
    }
  std::vector<double> Mx((size_t)PC * PC, 0.0);
  for (int a = 0; a < PC; a++)
    for (int b = 0; b < PC; b++) {
      double s = 0;
      for (int c = 0; c < PC; c++) s += Wh[(size_t)a * PC + c] * Sb[(size_t)c * PC + c] * Wh[(size_t)c * PC + b];
      Mx[(size_t)a * PC + b] = s;
    }
  for (int a = 0; a < PC; a++)
    for (int b = a + 1; b < PC; b++) {
      double m = 0.5 * (Mx[(size_t)a * PC + b] + Mx[(size_t)b * PC + a]);
      Mx[(size_t)a * PC + b] = Mx[(size_t)b * PC + a] = m;
    }
  std::vector<double> em, Vm;
  jacobi_eigen(Mx, PC, em, Vm);
  std::vector<int> o2(PC);
  std::iota(o2.begin(), o2.end(), 0);
  std::stable_sort(o2.begin(), o2.end(), [&](int a, int b) { return em[a] > em[b]; });
  R = std::min(R, PC);
  // Wp = Vr^T Wh E   (R x K)
  std::vector<double> G((size_t)R * PC, 0.0);
  for (int r = 0; r < R; r++)
    for (int b = 0; b < PC; b++) {
      double s = 0;
      for (int a = 0; a < PC; a++) s += Vm[(size_t)a * PC + o2[r]] * Wh[(size_t)a * PC + b];
      G[(size_t)r * PC + b] = s;
    }
  std::vector<double> Wp((size_t)R * K, 0.0);
  for (int r = 0; r < R; r++)
    for (int k = 0; k < K; k++) {
      double s = 0;
      for (int b = 0; b < PC; b++) s += G[(size_t)r * PC + b] * E[(size_t)b * K + k];
      Wp[(size_t)r * K + k] = s;
    }
  if (verbose) {
    fprintf(stderr, "[proj] pairs=%.0f contigs=%.0f shrink=%.2f top ratios:", nw, nt, alpha);
    for (int r = 0; r < std::min(R, 12); r++) fprintf(stderr, " %.2f", em[o2[r]]);
    fprintf(stderr, "\n");
  }
  return Wp;
}

void project(const std::vector<double>& Wp, int R, const double* y, double* u) {
  for (int r = 0; r < R; r++) {
    double s = 0;
    const double* w = &Wp[(size_t)r * K];
    for (int k = 0; k < K; k++) s += w[k] * y[k];
    u[r] = s;
  }
}

TnfNull calibrate_proj(const FragStore& F, const std::vector<double>& Wp, int R, double pseudo, int verbose) {
  TnfNull T;
  static const double lv[TnfNull::NL] = {0.5, 0.9, 0.95, 0.99};
  std::vector<double> ya(K), yb(K), ua(R), ub(R);
  for (int wi = 0; wi < NW; wi++) {
    int np = F.npairs[wi];
    if (np < 25) continue;
    std::vector<double> ds;
    for (int p = 0; p < np; p++) {
      tnf_scaled(&F.a[wi][(size_t)p * K], pseudo, ya.data());
      tnf_scaled(&F.b[wi][(size_t)p * K], pseudo, yb.data());
      project(Wp, R, ya.data(), ua.data());
      project(Wp, R, yb.data(), ub.data());
      double s = 0;
      for (int r = 0; r < R; r++) s += (ua[r] - ub[r]) * (ua[r] - ub[r]);
      ds.push_back(s);
    }
    std::sort(ds.begin(), ds.end());
    T.lw.push_back(std::log((double)WSIZES[wi]));
    for (int l = 0; l < TnfNull::NL; l++) T.lq[l].push_back(std::log(std::max(1e-12, quantile_sorted(ds, lv[l]))));
    T.cap_w = WSIZES[wi];
    if (verbose)
      fprintf(stderr, "[proj-null] w=%d q50=%.4g q90=%.4g q99=%.4g\n", WSIZES[wi], quantile_sorted(ds, 0.5),
              quantile_sorted(ds, 0.9), quantile_sorted(ds, 0.99));
  }
  for (int l = 0; l < TnfNull::NL; l++)
    for (size_t j = 1; j < T.lw.size(); j++) T.lq[l][j] = std::min(T.lq[l][j], T.lq[l][j - 1]);
  if (T.lw.size() < 2) T.analytic = true;
  return T;
}

// Wilson-Hilferty chi-square quantile
double chi2_quantile(double p, int df) {
  // inverse normal via Acklam-style rational approximation (simple bisection here)
  auto norm_cdf = [](double z) { return 0.5 * std::erfc(-z / std::sqrt(2.0)); };
  double lo = -10, hi = 10;
  for (int it = 0; it < 200; it++) {
    double mid = 0.5 * (lo + hi);
    if (norm_cdf(mid) < p) lo = mid; else hi = mid;
  }
  double z = 0.5 * (lo + hi);
  double k = df;
  double t = 1.0 - 2.0 / (9.0 * k) + z * std::sqrt(2.0 / (9.0 * k));
  return k * t * t * t;
}

// ---------------------------------------------------------------- clusters
struct View {
  const double* y;
  double len;
  const double* x;
  const double* v;
  double gc;
  const double* u;
};

struct Clu {
  double len = 0;
  std::vector<double> cnt;  // K
  double gcn = 0, atn = 0, gc = 0.5;
  std::vector<double> y;    // K scaled freq
  std::vector<double> u;    // projected
  std::vector<double> W, WX;
  std::vector<double> xm, var;  // S
  int size = 0;
};

struct Model {
  const Data* D;
  const Params* P;
  TnfNull tn, gn, pn;
  std::vector<double> Wp;
  int R = 0;
  double ell = 300;
  double cov_thr_mean = 3.0;      // threshold on Z/S for merges
  double rec_cov_thr_mean = 2.0;  // threshold for recruitment

  void finalize(Clu& c) const {
    c.gc = c.atn > 0 ? c.gcn / c.atn : 0.5;
    c.y.resize(K);
    tnf_scaled(c.cnt.data(), P->pseudo, c.y.data());
    if (R > 0) {
      c.u.resize(R);
      project(Wp, R, c.y.data(), c.u.data());
    }
    int S = D->S;
    c.xm.resize(S);
    c.var.resize(S);
    for (int s = 0; s < S; s++) {
      c.xm[s] = c.WX[s] / c.W[s];
      c.var[s] = 1.0 / c.W[s];
    }
  }
  Clu single(int i) const {
    Clu c;
    int S = D->S;
    c.len = D->len[i];
    c.gcn = D->gcn[i];
    c.atn = D->atn[i];
    c.cnt.assign(D->cnt.begin() + (size_t)i * K, D->cnt.begin() + (size_t)(i + 1) * K);
    c.W.resize(S);
    c.WX.resize(S);
    for (int s = 0; s < S; s++) {
      c.W[s] = D->w[(size_t)i * S + s];
      c.WX[s] = c.W[s] * D->x[(size_t)i * S + s];
    }
    c.size = 1;
    finalize(c);
    return c;
  }
  void absorb(Clu& a, const Clu& b) const {
    a.len += b.len;
    a.gcn += b.gcn;
    a.atn += b.atn;
    for (int k = 0; k < K; k++) a.cnt[k] += b.cnt[k];
    for (int s = 0; s < D->S; s++) {
      a.W[s] += b.W[s];
      a.WX[s] += b.WX[s];
    }
    a.size += b.size;
    finalize(a);
  }
  View cview(int i) const {
    size_t S = D->S;
    return {&D->y[(size_t)i * K], (double)D->len[i], &D->x[i * S], &D->cv[i * S],
            D->atn[i] > 0 ? D->gcn[i] / D->atn[i] : 0.5, R > 0 ? &D->u[(size_t)i * R] : nullptr};
  }
  static View kview(const Clu& c) { return {c.y.data(), c.len, c.xm.data(), c.var.data(), c.gc, c.u.data()}; }
  // Returns a combined dissimilarity (about 3 for typical same-genome pairs)
  // and sets pass when composition, GC and coverage are all compatible.
  double compare(const View& a, const View& b, double eta2, int tlevel, double tmult, double cthr,
                 bool& pass, double proj_relax = 1.0) const {
    int S = D->S;
    double z = 0;
    for (int s = 0; s < S; s++) {
      double d = a.x[s] - b.x[s];
      z += d * d / (a.v[s] + b.v[s] + eta2);
    }
    z /= S;
    pass = false;
    if (z > cthr) return 1e30;
    double leff = 2.0 / (1.0 / a.len + 1.0 / b.len);
    double l = std::log(leff);
    double sc = z;
    if (R > 0) {  // cheap discriminant gate first
      double dp = 0;
      for (int r = 0; r < R; r++) dp += (a.u[r] - b.u[r]) * (a.u[r] - b.u[r]);
      if (dp > pn.eval_l(l, tlevel) * P->proj_mult * proj_relax) return 1e30;
      sc += dp / pn.eval_l(l, 0);
    }
    if (P->gc_mult > 0 || P->gc_w > 0) {
      double dg = std::fabs(a.gc - b.gc);
      if (P->gc_mult > 0 && dg > gn.eval_l(l, tlevel) * P->gc_mult) return 1e30;
      double g50 = dg / gn.eval_l(l, 0);
      sc += P->gc_w * g50 * g50;
    }
    double dt = sqdist(a.y, b.y);
    double q = tn.eval_l(l, tlevel) * tmult;
    pass = dt <= q;
    sc += dt / tn.eval_l(l, 0);
    return sc;
  }
};

// ---------------------------------------------------------------- union-find
struct DSU {
  std::vector<int> p;
  explicit DSU(int n) : p(n) { std::iota(p.begin(), p.end(), 0); }
  int find(int a) {
    while (p[a] != a) {
      p[a] = p[p[a]];
      a = p[a];
    }
    return a;
  }
};

struct Edge {
  double d;
  int a, b;
  int requeued;
  bool operator>(const Edge& o) const {
    if (d != o.d) return d > o.d;
    if (a != o.a) return a > o.a;
    return b > o.b;
  }
};

template <class F>
void parallel_for(int n, int threads, F f) {
  threads = std::max(1, std::min(threads, n));
  if (threads == 1) {
    for (int i = 0; i < n; i++) f(i);
    return;
  }
  std::vector<std::thread> th;
  for (int t = 0; t < threads; t++)
    th.emplace_back([&, t]() {
      for (int i = t; i < n; i += threads) f(i);
    });
  for (auto& x : th) x.join();
}

// ---------------------------------------------------------------- DEFLATE / BGZF / BAM
// Minimal RFC 1951 inflate written for this tool (table-driven canonical Huffman),
// used to read BGZF-compressed BAM files for read-pair links between contigs.
struct Huffman {
  static constexpr int FAST = 10;
  uint16_t count[16];
  uint16_t symbol[320];
  int32_t fast[1 << FAST];  // (symbol << 4) | length, or -1
  bool build(const uint8_t* lens, int n) {
    for (int i = 0; i < 16; i++) count[i] = 0;
    for (int i = 0; i < n; i++) count[lens[i]]++;
    count[0] = 0;
    int left = 1;
    for (int l = 1; l < 16; l++) {
      left <<= 1;
      left -= count[l];
      if (left < 0) return false;
    }
    uint16_t offs[16];
    offs[1] = 0;
    for (int l = 1; l < 15; l++) offs[l + 1] = offs[l] + count[l];
    for (int i = 0; i < n; i++)
      if (lens[i]) symbol[offs[lens[i]]++] = (uint16_t)i;
    for (int i = 0; i < (1 << FAST); i++) fast[i] = -1;
    // canonical codes, filled bit-reversed for LSB-first lookup
    int code = 0, idx = 0;
    for (int l = 1; l <= FAST; l++) {
      for (int k = 0; k < count[l]; k++) {
        int sym = symbol[idx + k];
        int c = code + k, r = 0;
        for (int b = 0; b < l; b++) r |= ((c >> b) & 1) << (l - 1 - b);
        for (int j = r; j < (1 << FAST); j += (1 << l)) fast[j] = (sym << 4) | l;
      }
      idx += count[l];
      code = (code + count[l]) << 1;
    }
    return true;
  }
};

struct Inflater {
  const uint8_t* in;
  size_t n, pos = 0;
  uint64_t buf = 0;
  int cnt = 0;
  bool err = false;
  inline void need(int k) {
    while (cnt < k) {
      uint64_t b = 0;
      if (pos < n) b = in[pos];
      else if (pos > n + 16) err = true;
      pos++;
      buf |= b << cnt;
      cnt += 8;
    }
  }
  inline uint32_t bits(int k) {
    if (k == 0) return 0;
    need(k);
    uint32_t v = (uint32_t)(buf & ((1ull << k) - 1));
    buf >>= k;
    cnt -= k;
    return v;
  }
  inline int decode(const Huffman& h) {
    need(Huffman::FAST);
    int e = h.fast[buf & ((1u << Huffman::FAST) - 1)];
    if (e >= 0) {
      int l = e & 15;
      buf >>= l;
      cnt -= l;
      return e >> 4;
    }
    int code = 0, first = 0, index = 0;
    for (int l = 1; l < 16; l++) {
      code |= (int)bits(1);
      int c = h.count[l];
      if (code - c < first) return h.symbol[index + (code - first)];
      index += c;
      first += c;
      first <<= 1;
      code <<= 1;
    }
    err = true;
    return -1;
  }
  // inflate a raw deflate stream into o[0..cap); sets olen; returns false on error
  bool run(uint8_t* o, size_t cap, size_t& olen) {
    size_t op = 0;
    static const uint16_t LB[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27,
                                    31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
    static const uint8_t LE[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
    static const uint16_t DB[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129,
                                    193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
    static const uint8_t DE[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
    static const uint8_t ORD[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
    Huffman lit, dst;
    int last = 0;
    while (!last) {
      last = (int)bits(1);
      int type = (int)bits(2);
      if (type == 0) {
        buf = 0;  // drop to byte boundary: discard partial byte bits
        size_t back = cnt / 8;
        pos -= back;
        cnt = 0;
        if (pos + 4 > n) return false;
        unsigned len = in[pos] | (in[pos + 1] << 8);
        unsigned nlen = in[pos + 2] | (in[pos + 3] << 8);
        pos += 4;
        if ((len ^ 0xffff) != nlen || pos + len > n || op + len > cap) return false;
        memcpy(o + op, in + pos, len);
        op += len;
        pos += len;
        continue;
      }
      if (type == 1) {
        uint8_t l[320];
        int i = 0;
        for (; i < 144; i++) l[i] = 8;
        for (; i < 256; i++) l[i] = 9;
        for (; i < 280; i++) l[i] = 7;
        for (; i < 288; i++) l[i] = 8;
        lit.build(l, 288);
        uint8_t d[30];
        for (int j = 0; j < 30; j++) d[j] = 5;
        dst.build(d, 30);
      } else if (type == 2) {
        int hlit = (int)bits(5) + 257, hdist = (int)bits(5) + 1, hclen = (int)bits(4) + 4;
        if (hlit > 286 || hdist > 30) return false;
        uint8_t cl[19] = {0};
        for (int j = 0; j < hclen; j++) cl[ORD[j]] = (uint8_t)bits(3);
        Huffman ch;
        if (!ch.build(cl, 19)) return false;
        uint8_t l[320] = {0};
        int j = 0;
        while (j < hlit + hdist) {
          int sym = decode(ch);
          if (sym < 0) return false;
          if (sym < 16) {
            l[j++] = (uint8_t)sym;
          } else {
            int rep = 0, val = 0;
            if (sym == 16) {
              if (j == 0) return false;
              val = l[j - 1];
              rep = 3 + (int)bits(2);
            } else if (sym == 17) {
              rep = 3 + (int)bits(3);
            } else {
              rep = 11 + (int)bits(7);
            }
            if (j + rep > hlit + hdist) return false;
            while (rep--) l[j++] = (uint8_t)val;
          }
        }
        if (!lit.build(l, hlit)) return false;
        if (!dst.build(l + hlit, hdist)) return false;
      } else {
        return false;
      }
      while (true) {
        int sym = decode(lit);
        if (sym < 0 || err) return false;
        if (sym < 256) {
          if (op >= cap) return false;
          o[op++] = (uint8_t)sym;
        } else if (sym == 256) {
          break;
        } else {
          sym -= 257;
          if (sym >= 29) return false;
          size_t len = LB[sym] + bits(LE[sym]);
          int ds = decode(dst);
          if (ds < 0 || ds >= 30) return false;
          size_t dist = DB[ds] + bits(DE[ds]);
          if (dist > op || op + len > cap) return false;
          uint8_t* d = o + op;
          const uint8_t* src = d - dist;
          if (dist >= len) {
            memcpy(d, src, len);
          } else {
            for (size_t k = 0; k < len; k++) d[k] = src[k];  // overlapping run
          }
          op += len;
        }
      }
    }
    olen = op;
    return !err;
  }
};

// Reads a BGZF file block by block (blocks decompressed in parallel batches)
// and streams the concatenated uncompressed bytes to a consumer.
template <class Consumer>
bool bgzf_stream(const std::string& path, int threads, double budget_bytes, Consumer&& consume) {
  double done_bytes = 0;
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) return false;
  std::vector<uint8_t> raw;
  const size_t BATCH = 16u << 20;  // compressed bytes per batch
  std::vector<uint8_t> carry;
  bool ok = true;
  while (ok) {
    // read up to BATCH bytes worth of whole blocks
    raw = carry;
    carry.clear();
    size_t want = BATCH;
    size_t old = raw.size();
    raw.resize(old + want);
    size_t got = fread(raw.data() + old, 1, want, f);
    raw.resize(old + got);
    if (raw.empty()) break;
    // split into blocks
    std::vector<std::pair<size_t, size_t>> blocks;  // offset, size
    size_t p = 0;
    while (p + 18 <= raw.size()) {
      if (raw[p] != 31 || raw[p + 1] != 139 || raw[p + 2] != 8 || !(raw[p + 3] & 4)) {
        ok = false;
        break;
      }
      unsigned xlen = raw[p + 10] | (raw[p + 11] << 8);
      size_t bsize = 0;
      size_t q = p + 12, qe = p + 12 + xlen;
      if (qe > raw.size()) break;
      while (q + 4 <= qe) {
        unsigned slen = raw[q + 2] | (raw[q + 3] << 8);
        if (raw[q] == 'B' && raw[q + 1] == 'C' && slen == 2) bsize = (raw[q + 4] | (raw[q + 5] << 8)) + 1;
        q += 4 + slen;
      }
      if (bsize == 0) {
        ok = false;
        break;
      }
      if (p + bsize > raw.size()) break;
      blocks.emplace_back(p, bsize);
      p += bsize;
    }
    if (!ok) break;
    carry.assign(raw.begin() + p, raw.end());
    if (blocks.empty()) {
      if (got == 0) break;
      continue;
    }
    std::vector<std::vector<uint8_t>> outs(blocks.size());
    std::vector<char> good(blocks.size(), 1);
    parallel_for((int)blocks.size(), threads, [&](int b) {
      size_t off = blocks[b].first, sz = blocks[b].second;
      unsigned xlen = raw[off + 10] | (raw[off + 11] << 8);
      size_t cstart = off + 12 + xlen;
      if (sz < 12 + xlen + 8) {
        good[b] = 0;
        return;
      }
      size_t clen = sz - (12 + xlen) - 8;
      const uint8_t* tail = &raw[off + sz - 4];
      uint32_t isize = tail[0] | (tail[1] << 8) | (tail[2] << 16) | ((uint32_t)tail[3] << 24);
      outs[b].resize(isize);
      Inflater inf{&raw[cstart], clen};
      size_t olen = 0;
      if (!inf.run(outs[b].data(), isize, olen) || olen != isize) good[b] = 0;
    });
    for (size_t b = 0; b < blocks.size(); b++) {
      if (!good[b]) {
        ok = false;
        break;
      }
      if (!outs[b].empty() && !consume(outs[b].data(), outs[b].size())) {
        fclose(f);
        return true;  // consumer asked to stop
      }
    }
    done_bytes += (double)p;
    if (done_bytes >= budget_bytes) break;  // partial link evidence is still valid
    if (got == 0 && carry.empty()) break;
  }
  fclose(f);
  return ok;
}

// Read-pair links between contigs, counted over all BAMs in the manifest.
struct Links {
  std::unordered_map<uint64_t, double> w;  // key = (min << 32) | max contig index
  long records = 0, paired = 0, used = 0, sa_used = 0;
};

static inline int32_t rd32(const uint8_t* p) {
  return (int32_t)((uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24));
}

bool read_bam_links(const std::string& path, const std::unordered_map<std::string, int>& idx, int threads,
                    int min_mapq, double budget_bytes, Links& L, int verbose) {
  std::vector<uint8_t> st;  // pending uncompressed bytes
  size_t sp = 0;
  int stage = 0;            // 0 header, 1 refs, 2 records
  int32_t nref = 0, refs_read = 0;
  std::vector<int> refmap;
  std::vector<int32_t> reflen;
  std::vector<int32_t> clen(idx.size() + 1, -1);  // contig index -> BAM reference length
  int edge = 1000;
  std::vector<int> tl;
  bool bad = false;
  auto consume = [&](const uint8_t* data, size_t len) -> bool {
    st.erase(st.begin(), st.begin() + sp);
    sp = 0;
    st.insert(st.end(), data, data + len);
    while (true) {
      size_t avail = st.size() - sp;
      const uint8_t* q = st.data() + sp;
      if (stage == 0) {
        if (avail < 8) return true;
        if (memcmp(q, "BAM\1", 4) != 0) {
          bad = true;
          return false;
        }
        int32_t lt = rd32(q + 4);
        if (lt < 0) {
          bad = true;
          return false;
        }
        if (avail < (size_t)8 + lt + 4) return true;
        nref = rd32(q + 8 + lt);
        sp += 8 + lt + 4;
        stage = 1;
        refmap.reserve(nref);
      } else if (stage == 1) {
        if (refs_read == nref) {
          stage = 2;
          continue;
        }
        if (avail < 4) return true;
        int32_t ln = rd32(q);
        if (ln <= 0 || avail < (size_t)4 + ln + 4) {
          if (ln <= 0) bad = true;
          return !bad;
        }
        std::string nm((const char*)q + 4, ln - 1);
        auto it = idx.find(nm);
        refmap.push_back(it == idx.end() ? -1 : it->second);
        reflen.push_back(rd32(q + 4 + ln));
        if (it != idx.end() && it->second < (int)clen.size()) clen[it->second] = reflen.back();
        sp += 4 + ln + 4;
        refs_read++;
      } else {
        if (avail < 4) return true;
        int32_t bs = rd32(q);
        if (bs < 32) {
          bad = true;
          return false;
        }
        if (avail < (size_t)4 + bs) return true;
        const uint8_t* r = q + 4;
        int32_t refid = rd32(r), pos = rd32(r + 4);
        int mapq = r[9];
        int flag = r[14] | (r[15] << 8);
        int32_t lseq = rd32(r + 16), nrefid = rd32(r + 20), npos = rd32(r + 24), tlen = rd32(r + 28);
        L.records++;
        // split alignments (SA tag) of primary reads link the contigs a read spans;
        // this is the link source for unpaired long reads
        if (!(flag & 0x904) && refid >= 0 && refid < nref && mapq >= min_mapq) {
          int lrn = r[8];
          int ncig = r[12] | (r[13] << 8);
          size_t off = 32 + (size_t)lrn + 4 * (size_t)ncig + (size_t)((lseq + 1) / 2) + (size_t)lseq;
          // aligned reference span from CIGAR (M/D/N/=/X consume reference)
          int32_t span = 0;
          const uint8_t* cg = r + 32 + lrn;
          for (int c = 0; c < ncig && 32 + lrn + 4 * c + 4 <= bs; c++) {
            uint32_t op = (uint32_t)rd32(cg + 4 * c);
            int o = op & 15;
            if (o == 0 || o == 2 || o == 3 || o == 7 || o == 8) span += (int32_t)(op >> 4);
          }
          while (off + 3 <= (size_t)bs) {
            char t1 = (char)r[off], t2 = (char)r[off + 1], ty = (char)r[off + 2];
            off += 3;
            size_t vlen = 0;
            if (ty == 'A' || ty == 'c' || ty == 'C') vlen = 1;
            else if (ty == 's' || ty == 'S') vlen = 2;
            else if (ty == 'i' || ty == 'I' || ty == 'f') vlen = 4;
            else if (ty == 'Z' || ty == 'H') {
              size_t e = off;
              while (e < (size_t)bs && r[e]) e++;
              if (t1 == 'S' && t2 == 'A' && ty == 'Z') {
                std::string sa((const char*)r + off, e - off);
                size_t st0 = 0;
                int a = refmap[refid];
                int32_t la = reflen[refid];
                int sedge = std::max(1000, lseq + 500);
                bool ea = pos < sedge || pos + span > la - sedge;
                while (st0 < sa.size() && a >= 0 && ea) {
                  size_t en = sa.find(';', st0);
                  if (en == std::string::npos) en = sa.size();
                  std::string ent = sa.substr(st0, en - st0);
                  st0 = en + 1;
                  size_t c1 = ent.find(','), c2 = ent.find(',', c1 + 1), c3 = ent.find(',', c2 + 1),
                         c4 = ent.find(',', c3 + 1), c5 = ent.find(',', c4 + 1);
                  if (c1 == std::string::npos || c5 == std::string::npos) continue;
                  auto it = idx.find(ent.substr(0, c1));
                  if (it == idx.end()) continue;
                  int b = it->second;
                  int smq = atoi(ent.c_str() + c4 + 1);
                  if (b == a || smq < min_mapq) continue;
                  long spos = atol(ent.c_str() + c1 + 1) - 1;
                  int32_t lb = b < (int)clen.size() ? clen[b] : -1;
                  if (lb < 0 || !(spos < sedge || spos > (long)lb - sedge)) continue;
                  L.sa_used++;
                  uint64_t key = ((uint64_t)std::min(a, b) << 32) | (uint64_t)std::max(a, b);
                  L.w[key] += 1.0;
                }
              }
              off = e + 1;
              continue;
            } else if (ty == 'B') {
              if (off + 5 > (size_t)bs) break;
              char sub = (char)r[off];
              int32_t cntb = rd32(r + off + 1);
              size_t es = (sub == 'c' || sub == 'C') ? 1 : (sub == 's' || sub == 'S') ? 2 : 4;
              off += 5 + es * (size_t)std::max(0, cntb);
              continue;
            } else {
              break;
            }
            off += vlen;
          }
        }
        if ((flag & 1) && !(flag & 0x90C)) {  // paired, both mapped, primary
          L.paired++;
          if ((flag & 2) && refid == nrefid && tl.size() < 20000 && tlen != 0) tl.push_back(std::abs(tlen));
          if (tl.size() == 20000) {
            std::vector<int> t2 = tl;
            std::nth_element(t2.begin(), t2.begin() + t2.size() / 2, t2.end());
            edge = std::max(300, std::min(3000, 3 * t2[t2.size() / 2]));
            tl.push_back(0);  // freeze
          }
          if (refid >= 0 && nrefid >= 0 && refid != nrefid && refid < nref && nrefid < nref && mapq >= min_mapq) {
            int a = refmap[refid], b = refmap[nrefid];
            int32_t la = reflen[refid], lb = reflen[nrefid];
            bool ea = pos < edge || pos + lseq > la - edge;
            bool eb = npos < edge || npos > lb - edge - lseq;
            if (a >= 0 && b >= 0 && a != b && ea && eb) {
              uint64_t key = ((uint64_t)std::min(a, b) << 32) | (uint64_t)std::max(a, b);
              L.w[key] += 0.5;  // each pair is seen from both mates
              L.used++;
            }
          }
        }
        sp += 4 + bs;
      }
    }
  };
  bool ok = bgzf_stream(path, threads, budget_bytes, consume);
  if (verbose)
    fprintf(stderr, "[bam] %s ok=%d records=%ld paired=%ld pair_links=%ld split_links=%ld edge=%d\n", path.c_str(),
            (int)(ok && !bad), L.records, L.paired, L.used, L.sa_used, edge);
  return ok && !bad;
}

// The manifest lists one BAM per line, relative to the manifest's directory, or
// a single "-".  Any failure only disables link evidence.
void read_manifest_links(const Params& P, const Data& D, Links& links) {
  std::ifstream in(P.bams);
  if (!in) return;
  std::string dir = ".";
  size_t sl = P.bams.find_last_of('/');
  if (sl != std::string::npos) dir = P.bams.substr(0, sl);
  std::unordered_map<std::string, int> idx;
  idx.reserve(D.n * 2);
  for (int i = 0; i < D.n; i++) idx[D.name[i]] = i;
  std::string line;
  while (std::getline(in, line)) {
    while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) line.pop_back();
    size_t b = 0;
    while (b < line.size() && (line[b] == ' ' || line[b] == '\t')) b++;
    line = line.substr(b);
    size_t ws = line.find_first_of(" \t");  // "<bam> <index>" lines: keep the BAM
    if (ws != std::string::npos) line = line.substr(0, ws);
    if (line.empty() || line == "-" || line[0] == '#') continue;
    auto ends = [&](const char* suf) {
      size_t k = strlen(suf);
      return line.size() >= k && line.compare(line.size() - k, k, suf) == 0;
    };
    if (ends(".bai") || ends(".csi") || ends(".crai")) continue;  // index files listed separately
    std::string path = line[0] == '/' ? line : dir + "/" + line;
    Links one;
    bool ok = read_bam_links(path, idx, P.threads, P.link_mapq, P.bam_budget_gb * 1073741824.0, one, P.verbose);
    if (!ok) {
      if (P.verbose) fprintf(stderr, "[bam] skipping %s (unreadable)\n", path.c_str());
      continue;
    }
    for (const auto& kv : one.w) links.w[kv.first] += kv.second;
    links.records += one.records;
    links.paired += one.paired;
    links.used += one.used;
    links.sa_used += one.sa_used;
  }
  if (P.verbose) fprintf(stderr, "[bam] linked contig pairs=%zu\n", links.w.size());
  if (P.verbose >= 3)
    for (const auto& kv : links.w)
      fprintf(stderr, "[linkpair] %s %s %.1f\n", D.name[kv.first >> 32].c_str(), D.name[kv.first & 0xffffffffu].c_str(),
              kv.second);
}

double estimate_ell(const Data& D, const Model& M, int threads, int verbose) {
  // Coverage noise scale from TNF-nearest neighbours among long contigs.
  std::vector<int> ids;
  for (int i = 0; i < D.n; i++)
    if (D.has_depth[i] && D.len[i] >= 4000) ids.push_back(i);
  if (ids.size() < 30) {
    ids.clear();
    for (int i = 0; i < D.n; i++)
      if (D.has_depth[i] && D.len[i] >= 2000) ids.push_back(i);
  }
  std::stable_sort(ids.begin(), ids.end(), [&](int a, int b) { return D.len[a] > D.len[b]; });
  if (ids.size() > 4000) ids.resize(4000);
  int n = (int)ids.size();
  if (n < 10) return 300.0;
  // nearest neighbour by composition (TNF + projection); a pair is "confident"
  // when both statistics are within their q90 same-genome nulls
  std::vector<int> nn(n, -1);
  std::vector<char> conf(n, 0);
  const int R = M.R;
  parallel_for(n, threads, [&](int ii) {
    int i = ids[ii];
    double best = 1e300;
    int bj = -1;
    for (int jj = 0; jj < n; jj++) {
      if (jj == ii) continue;
      int j = ids[jj];
      double leff = 2.0 / (1.0 / D.len[i] + 1.0 / D.len[j]);
      double t = sqdist(&D.y[(size_t)i * K], &D.y[(size_t)j * K]) / M.tn.eval(leff, 0);
      if (R > 0) {
        double dp = 0;
        for (int r = 0; r < R; r++) {
          double d = D.u[(size_t)i * R + r] - D.u[(size_t)j * R + r];
          dp += d * d;
        }
        t += dp / M.pn.eval(leff, 0);
      }
      if (t < best) {
        best = t;
        bj = jj;
      }
    }
    nn[ii] = bj;
    if (bj >= 0) {
      int j = ids[bj];
      double leff = 2.0 / (1.0 / D.len[i] + 1.0 / D.len[j]);
      bool ok = sqdist(&D.y[(size_t)i * K], &D.y[(size_t)j * K]) <= M.tn.eval(leff, 1);
      if (R > 0) {
        double dp = 0;
        for (int r = 0; r < R; r++) {
          double d = D.u[(size_t)i * R + r] - D.u[(size_t)j * R + r];
          dp += d * d;
        }
        ok = ok && dp <= M.pn.eval(leff, 1);
      }
      conf[ii] = ok;
    }
  });
  int nconf = 0;
  for (int ii = 0; ii < n; ii++) nconf += conf[ii];
  const bool use_conf = nconf >= 30;
  int S = D.S;
  std::vector<double> rho;
  for (int ii = 0; ii < n; ii++) {
    if (nn[ii] < 0 || (use_conf && !conf[ii])) continue;
    int i = ids[ii], j = ids[nn[ii]];
    for (int s = 0; s < S; s++) {
      double mi = D.m[(size_t)i * S + s], mj = D.m[(size_t)j * S + s];
      double vi = std::max(D.v[(size_t)i * S + s], mi), vj = std::max(D.v[(size_t)j * S + s], mj);
      double ai = vi / ((mi + M.P->eps) * (mi + M.P->eps) * D.len[i]);
      double aj = vj / ((mj + M.P->eps) * (mj + M.P->eps) * D.len[j]);
      double a = ai + aj;
      if (a <= 0) continue;
      double r = std::log(mi + M.P->eps) - std::log(mj + M.P->eps);
      rho.push_back(r * r / a);
    }
  }
  if (rho.size() < 10) return 300.0;
  std::sort(rho.begin(), rho.end());
  double q25 = quantile_sorted(rho, 0.25);
  double ell = q25 / 0.1015;
  if (verbose)
    fprintf(stderr, "[cov-null] nn=%d confident=%d values=%zu q25 rho=%.4g -> ell=%.1f\n", n, nconf, rho.size(), q25,
            ell);
  return std::min(50000.0, std::max(30.0, ell));
}

}  // namespace

int main(int argc, char** argv) {
  Params P;
  for (int a = 1; a < argc; a++) {
    std::string k = argv[a];
    auto nxt = [&]() -> std::string {
      if (a + 1 >= argc) {
        fprintf(stderr, "missing value for %s\n", k.c_str());
        exit(2);
      }
      return argv[++a];
    };
    if (k == "--fasta") P.fasta = nxt();
    else if (k == "--depth") P.depth = nxt();
    else if (k == "--bams") P.bams = nxt();
    else if (k == "--out") P.out = nxt();
    else if (k == "--threads") P.threads = std::max(1, atoi(nxt().c_str()));
    else if (k == "--min-cluster") P.min_cluster = atoi(nxt().c_str());
    else if (k == "--knn") P.knn = atoi(nxt().c_str());
    else if (k == "--eta0") P.eta0 = atof(nxt().c_str());
    else if (k == "--eta-c") P.eta_c = atof(nxt().c_str());
    else if (k == "--eps") P.eps = atof(nxt().c_str());
    else if (k == "--tnf-mult") P.tnf_mult = atof(nxt().c_str());
    else if (k == "--tnf-level") P.tnf_level = atoi(nxt().c_str());
    else if (k == "--cov-p") P.cov_p = atof(nxt().c_str());
    else if (k == "--rec-tnf-mult") P.recruit_tnf_mult = atof(nxt().c_str());
    else if (k == "--rec-tnf-level") P.recruit_tnf_level = atoi(nxt().c_str());
    else if (k == "--rec-cov-p") P.recruit_cov_p = atof(nxt().c_str());
    else if (k == "--rec-margin") P.recruit_margin = atof(nxt().c_str());
    else if (k == "--quiet") P.verbose = 0;
    else if (k == "--gc-mult") P.gc_mult = atof(nxt().c_str());
    else if (k == "--gc-w") P.gc_w = atof(nxt().c_str());
    else if (k == "--max-core") P.max_core = std::max(2, atoi(nxt().c_str()));
    else if (k == "--rescue") P.rescue = atoi(nxt().c_str());
    else if (k == "--purify") P.purify = atoi(nxt().c_str());
    else if (k == "--use-bams") P.use_bams = atoi(nxt().c_str());
    else if (k == "--bam-budget-gb") P.bam_budget_gb = atof(nxt().c_str());
    else if (k == "--link-merge") P.link_merge = atoi(nxt().c_str());
    else if (k == "--link-min") P.link_min = atof(nxt().c_str());
    else if (k == "--link-spec") P.link_spec = atof(nxt().c_str());
    else if (k == "--link-tnf") P.link_tnf = atof(nxt().c_str());
    else if (k == "--link-proj") P.link_proj = atof(nxt().c_str());
    else if (k == "--link-mapq") P.link_mapq = atoi(nxt().c_str());
    else if (k == "--link-strong") P.link_strong = atof(nxt().c_str());
    else if (k == "--link-strong-spec") P.link_strong_spec = atof(nxt().c_str());
    else if (k == "--purify-mult") P.purify_mult = atof(nxt().c_str());
    else if (k == "--rescue-tnf") P.rescue_tnf = atof(nxt().c_str());
    else if (k == "--rescue-proj") P.rescue_proj = atof(nxt().c_str());
    else if (k == "--rescue-frac") P.rescue_frac = atof(nxt().c_str());
    else if (k == "--rescue-cov-p") P.rescue_cov_p = atof(nxt().c_str());
    else if (k == "--proj-dim") P.proj_dim = atoi(nxt().c_str());
    else if (k == "--proj-mult") P.proj_mult = atof(nxt().c_str());
    else if (k == "--debug") P.verbose = 2;
    else if (k == "--debug3") P.verbose = 3;
    else {
      fprintf(stderr, "unknown argument %s\n", k.c_str());
      return 2;
    }
  }
  if (P.fasta.empty() || P.depth.empty() || P.out.empty()) {
    fprintf(stderr, "usage: contigsieve --fasta F --depth D --bams M --out O --threads T\n");
    return 2;
  }
  init_tables();
  Data D;
  FragStore F;
  if (!read_fasta(P.fasta, P, D, F)) return 1;
  if (D.n == 0 && P.min_keep > 1) {  // tiny assembly: keep everything as singletons at least
    P.min_keep = 1;
    D = Data();
    F = FragStore();
    if (!read_fasta(P.fasta, P, D, F)) return 1;
  }
  if (!read_depth(P.depth, D)) {
    // unusable depth table: still emit every contig (as its own bin)
    FILE* fo = fopen(P.out.c_str(), "w");
    if (!fo) return 1;
    for (int i = 0; i < D.n; i++) fprintf(fo, "%s\tbin_%05d\n", D.name[i].c_str(), i + 1);
    return fclose(fo) == 0 ? 0 : 1;
  }
  const int n = D.n, S = D.S;
  Links links;
  if (P.use_bams && !P.bams.empty()) read_manifest_links(P, D, links);
  if (!links.w.empty()) {
    std::vector<double> lwv;
    lwv.reserve(links.w.size());
    for (const auto& kv : links.w) lwv.push_back(kv.second);
    std::sort(lwv.begin(), lwv.end());
    double med = quantile_sorted(lwv, 0.5);
    P.link_min = std::max(P.link_min, P.link_min_frac * med);
    P.link_strong = std::max(P.link_strong, P.link_strong_frac * med);
    if (P.verbose)
      fprintf(stderr, "[links] median weight=%.1f -> link_min=%.1f link_strong=%.1f\n", med, P.link_min,
              P.link_strong);
  }
  if (P.verbose) fprintf(stderr, "[input] contigs>=%d: %d samples: %d\n", P.min_keep, n, S);
  if (n == 0) {
    fprintf(stderr, "no contigs >= %d bp\n", P.min_keep);
    return 1;
  }

  // global tetramer frequencies -> chi-square-like scaling
  {
    std::array<double, K> tot{};
    double all = 0;
    for (int i = 0; i < n; i++)
      for (int k = 0; k < K; k++) {
        tot[k] += D.cnt[(size_t)i * K + k];
        all += D.cnt[(size_t)i * K + k];
      }
    for (int k = 0; k < K; k++) {
      double f = (tot[k] + 1.0) / (all + K);
      g_scale[k] = 1.0 / std::sqrt(f);
    }
  }
  D.y.resize((size_t)n * K);
  for (int i = 0; i < n; i++) {
    double tmp[K];
    for (int k = 0; k < K; k++) tmp[k] = D.cnt[(size_t)i * K + k];
    tnf_scaled(tmp, P.pseudo, &D.y[(size_t)i * K]);
  }

  Model M;
  M.D = &D;
  M.P = &P;
  M.tn = calibrate_tnf(F, P.pseudo, P.verbose);
  M.gn = calibrate_gc(F, P.verbose);
  M.tn.build_table();
  M.gn.build_table();
  if (P.proj_dim > 0) {
    M.Wp = build_projection(F, D.y, D.len, P.pseudo, P.proj_dim, P.verbose);
    if (!M.Wp.empty()) {
      M.R = (int)(M.Wp.size() / K);
      M.pn = calibrate_proj(F, M.Wp, M.R, P.pseudo, P.verbose);
      if (M.pn.analytic) {  // no empirical null for projected distances: do not use them
        M.R = 0;
        M.Wp.clear();
        if (P.verbose) fprintf(stderr, "[proj] too few fragment pairs for a null; projection disabled\n");
      }
    }
    if (M.R > 0) {
      M.pn.build_table();
      D.u.resize((size_t)n * M.R);
      for (int i = 0; i < n; i++) project(M.Wp, M.R, &D.y[(size_t)i * K], &D.u[(size_t)i * M.R]);
    }
  }

  // coverage transform
  D.x.resize((size_t)n * S);
  D.w.resize((size_t)n * S);
  for (size_t t = 0; t < (size_t)n * S; t++) D.x[t] = std::log(D.m[t] + P.eps);
  M.ell = estimate_ell(D, M, P.threads, P.verbose);
  const double eta02 = P.eta0 * P.eta0;
  for (int i = 0; i < n; i++)
    for (int s = 0; s < S; s++) {
      size_t t = (size_t)i * S + s;
      double vv = std::max(D.v[t], D.m[t]);
      double var = M.ell * vv / ((D.m[t] + P.eps) * (D.m[t] + P.eps) * D.len[i]) + eta02;
      D.w[t] = 1.0 / var;
    }
  M.cov_thr_mean = chi2_quantile(P.cov_p, S) / S;
  M.rec_cov_thr_mean = chi2_quantile(P.recruit_cov_p, S) / S;
  if (P.verbose)
    fprintf(stderr, "[model] ell=%.1f cov_thr(Z/S)=%.3f rec_cov_thr=%.3f\n", M.ell, M.cov_thr_mean,
            M.rec_cov_thr_mean);

  // per-contig variance vectors
  D.cv.resize((size_t)n * S);
  for (size_t t = 0; t < (size_t)n * S; t++) D.cv[t] = 1.0 / D.w[t];

  // ------------------------------------------------ kNN graph on long contigs
  std::vector<int> core;
  for (int i = 0; i < n; i++)
    if (D.has_depth[i] && D.len[i] >= P.min_cluster) core.push_back(i);
  if ((int)core.size() > P.max_core) {  // bound the quadratic graph stage; rest is recruited later
    std::stable_sort(core.begin(), core.end(), [&](int a, int b) { return D.len[a] > D.len[b]; });
    core.resize(P.max_core);
    std::sort(core.begin(), core.end());
  }
  const int nc = (int)core.size();
  if (P.verbose) fprintf(stderr, "[graph] core contigs: %d\n", nc);
  const double eta_c2 = P.eta_c * P.eta_c;
  std::vector<std::vector<std::pair<double, int>>> nbr(nc);
  parallel_for(nc, P.threads, [&](int ii) {
    int i = core[ii];
    const View vi = M.cview(i);
    std::vector<std::pair<double, int>> cand;
    for (int jj = 0; jj < nc; jj++) {
      if (jj == ii) continue;
      int j = core[jj];
      bool pass;
      double d = M.compare(vi, M.cview(j), eta_c2, P.tnf_level, P.tnf_mult, M.cov_thr_mean, pass);
      if (pass) cand.emplace_back(d, jj);
    }
    size_t k = std::min((size_t)P.knn, cand.size());
    std::partial_sort(cand.begin(), cand.begin() + k, cand.end());
    cand.resize(k);
    nbr[ii] = std::move(cand);
  });

  // ------------------------------------------------ agglomeration
  std::vector<Clu> clu(nc);
  for (int ii = 0; ii < nc; ii++) clu[ii] = M.single(core[ii]);
  DSU dsu(nc);
  std::priority_queue<Edge, std::vector<Edge>, std::greater<Edge>> pq;
  for (int ii = 0; ii < nc; ii++)
    for (auto& e : nbr[ii]) pq.push({e.first, std::min(ii, e.second), std::max(ii, e.second), 0});
  long merges = 0, requeues = 0;
  while (!pq.empty()) {
    Edge e = pq.top();
    pq.pop();
    int ra = dsu.find(e.a), rb = dsu.find(e.b);
    if (ra == rb) continue;
    bool pass;
    const Clu &A = clu[ra], &B = clu[rb];
    double d = M.compare(Model::kview(A), Model::kview(B), eta_c2, P.tnf_level, P.tnf_mult, M.cov_thr_mean, pass);
    if (!pass) continue;
    if (d > e.d + 1e-12 && !pq.empty() && d > pq.top().d && e.requeued < 8) {
      pq.push({d, e.a, e.b, e.requeued + 1});
      requeues++;
      continue;
    }
    if (P.verbose >= 2) {
      double leff = 2.0 / (1.0 / A.len + 1.0 / B.len);
      double dt = sqdist(A.y.data(), B.y.data());
      fprintf(stderr, "[merge] %s(%d,%.0f) + %s(%d,%.0f) d=%.3f t50=%.3f thi=%.3f\n", D.name[core[e.a]].c_str(), A.size,
              A.len, D.name[core[e.b]].c_str(), B.size, B.len, d, dt / M.tn.eval(leff, 0),
              dt / M.tn.eval(leff, P.tnf_level));
    }
    // merge smaller into larger (deterministic by length then index)
    int keep = ra, gone = rb;
    if (clu[rb].len > clu[ra].len || (clu[rb].len == clu[ra].len && rb < ra)) std::swap(keep, gone);
    M.absorb(clu[keep], clu[gone]);
    dsu.p[gone] = keep;
    clu[gone] = Clu();
    merges++;
  }
  if (P.verbose) fprintf(stderr, "[agglo] merges=%ld requeues=%ld\n", merges, requeues);

  // ------------------------------------------------ leave-one-out purification
  // Each member of a multi-contig cluster is re-tested against its cluster with
  // itself removed; failures are ejected and may be recruited again below.
  auto remove_member = [&](Clu& c, int i) {
    c.len -= D.len[i];
    c.gcn -= D.gcn[i];
    c.atn -= D.atn[i];
    for (int k = 0; k < K; k++) c.cnt[k] = std::max(0.0, c.cnt[k] - D.cnt[(size_t)i * K + k]);
    for (int s2 = 0; s2 < S; s2++) {
      double wv = D.w[(size_t)i * S + s2];
      c.W[s2] -= wv;
      c.WX[s2] -= wv * D.x[(size_t)i * S + s2];
      if (c.W[s2] <= 1e-12) {
        c.W[s2] = 1e-12;
        c.WX[s2] = 0;
      }
    }
    c.size -= 1;
    M.finalize(c);
  };
  std::vector<char> ejected(nc, 0);
  if (P.purify) {
    std::vector<int> members;
    for (int ii = 0; ii < nc; ii++)
      if (clu[dsu.find(ii)].size >= 3) members.push_back(ii);
    std::vector<char> eject(members.size(), 0);
    parallel_for((int)members.size(), P.threads, [&](int mi) {
      int ii = members[mi], i = core[ii];
      Clu rest = clu[dsu.find(ii)];
      remove_member(rest, i);
      bool pass;
      M.compare(M.cview(i), Model::kview(rest), eta_c2, P.tnf_level, P.tnf_mult * P.purify_mult, M.cov_thr_mean, pass,
                P.purify_mult);
      if (!pass) eject[mi] = 1;
    });
    int nej = 0;
    for (size_t mi = 0; mi < members.size(); mi++)
      if (eject[mi]) {
        int ii = members[mi];
        remove_member(clu[dsu.find(ii)], core[ii]);
        ejected[ii] = 1;
        nej++;
      }
    if (P.verbose) fprintf(stderr, "[purify] ejected=%d of %zu\n", nej, members.size());
  }

  // ------------------------------------------------ coverage-unique rescue
  // With >= 2 samples a precise coverage profile that matches exactly one larger
  // cluster is strong evidence; small compositionally atypical pieces (genomic
  // islands) are then joined under relaxed (not removed) composition gates.
  if (S >= 3 && P.rescue) {
    const double cthr = chi2_quantile(P.rescue_cov_p, S) / S;
    long rescued = 0;
    for (int round = 0; round < 4; round++) {
      std::vector<int> live;
      for (int ii = 0; ii < nc; ii++)
        if (dsu.find(ii) == ii && clu[ii].len >= P.rescue_min_len) live.push_back(ii);
      std::stable_sort(live.begin(), live.end(), [&](int a, int b) {
        if (clu[a].len != clu[b].len) return clu[a].len > clu[b].len;
        return a < b;
      });
      if (live.size() > 20000) live.resize(20000);  // bound the quadratic pass
      std::reverse(live.begin(), live.end());       // ascending length
      std::vector<int> target(live.size(), -1);
      if (P.verbose >= 3 && round == 0)
        for (int x : live)
          for (int y2 : live) {
            if (x >= y2 || clu[x].len < 20000 || clu[y2].len < 20000) continue;
            const Clu &A = clu[x], &B = clu[y2];
            double leff = 2.0 / (1.0 / A.len + 1.0 / B.len);
            double dp = 0;
            for (int r = 0; r < M.R; r++) dp += (A.u[r] - B.u[r]) * (A.u[r] - B.u[r]);
            double z = 0;
            for (int s2 = 0; s2 < S; s2++) {
              double d = A.xm[s2] - B.xm[s2];
              z += d * d / (A.var[s2] + B.var[s2] + eta_c2);
            }
            fprintf(stderr, "[pair] %s(%.0f) %s(%.0f) proj/q99=%.2f tnf/q99=%.2f z/S=%.2f\n", D.name[core[x]].c_str(), A.len,
                    D.name[core[y2]].c_str(), B.len, dp / M.pn.eval(leff, P.tnf_level),
                    sqdist(A.y.data(), B.y.data()) / M.tn.eval(leff, P.tnf_level), z / S);
          }
      parallel_for((int)live.size(), P.threads, [&](int bi) {
        int b = live[bi];
        const Clu& B = clu[b];
        int match = -1, nmatch = 0;
        for (int ai = 0; ai < (int)live.size(); ai++) {
          int a = live[ai];
          if (a == b || clu[a].len < B.len) continue;
          const Clu& A = clu[a];
          double z = 0;
          for (int s2 = 0; s2 < S; s2++) {
            double d = A.xm[s2] - B.xm[s2];
            z += d * d / (A.var[s2] + B.var[s2] + eta_c2);
          }
          z /= S;
          if (z > cthr) continue;
          nmatch++;
          match = a;
        }
        if (nmatch != 1) return;
        const Clu& A = clu[match];
        if (B.len > P.rescue_frac * A.len) return;
        bool pass;
        View va = Model::kview(A), vb = Model::kview(B);
        M.compare(va, vb, eta_c2, P.tnf_level, P.tnf_mult * P.rescue_tnf, cthr, pass, P.rescue_proj);
        if (P.verbose >= 2) {
          double leff = 2.0 / (1.0 / A.len + 1.0 / B.len);
          double dp = 0;
          for (int r = 0; r < M.R; r++) dp += (A.u[r] - B.u[r]) * (A.u[r] - B.u[r]);
          fprintf(stderr, "[rescue-cand] %s(%.0f) -> %s(%.0f) proj/q99=%.2f tnf/q99=%.2f pass=%d\n",
                  D.name[core[b]].c_str(), B.len, D.name[core[match]].c_str(), A.len,
                  M.R ? dp / M.pn.eval(leff, P.tnf_level) : 0.0,
                  sqdist(A.y.data(), B.y.data()) / M.tn.eval(leff, P.tnf_level), (int)pass);
        }
        if (pass) target[bi] = match;
      });
      long merged_now = 0;
      for (size_t bi = 0; bi < live.size(); bi++) {
        int b = live[bi], a = target[bi];
        if (a < 0 || dsu.find(a) != a || dsu.find(b) != b) continue;
        M.absorb(clu[a], clu[b]);
        dsu.p[b] = a;
        clu[b] = Clu();
        merged_now++;
      }
      rescued += merged_now;
      if (!merged_now) break;
    }
    if (P.verbose) fprintf(stderr, "[rescue] merged=%ld\n", rescued);
  }

  // ------------------------------------------------ units over all contigs
  // From here on every contig with depth is a "unit" member (contig-index space):
  // clustered contigs share their cluster's unit, all others are singletons.
  DSU dsu2(n);
  {
    std::vector<int> rep(nc, -1);
    for (int ii = 0; ii < nc; ii++) {
      if (ejected[ii]) continue;
      int r = dsu.find(ii);
      if (rep[r] < 0) rep[r] = core[ii];
      else dsu2.p[core[ii]] = rep[r];
    }
  }
  std::vector<Clu> cl2(n);
  std::vector<int> usize(n, 0);
  for (int i = 0; i < n; i++) {
    if (!D.has_depth[i]) continue;
    int r = dsu2.find(i);
    if (usize[r] == 0) cl2[r] = M.single(i);
    else M.absorb(cl2[r], M.single(i));
    usize[r]++;
  }
  clu.clear();
  clu.shrink_to_fit();

  // ------------------------------------------------ read-pair link merges
  // Units connected by >= link_min read pairs (mates near facing contig ends),
  // where the links are specific to the pair, merge under relaxed composition
  // gates; a small linked piece may have higher coverage (collapsed repeats).
  // coverage compatibility for link evidence: the standard test, or a small piece
  // with uniformly higher coverage (collapsed multi-copy sequence)
  auto link_cov_ok = [&](const Clu& CA, const Clu& CB) -> bool {
    double z = 0, sw = 0, swd = 0;
    for (int s2 = 0; s2 < S; s2++) {
      double v = CA.var[s2] + CB.var[s2] + eta_c2;
      double d = CB.xm[s2] - CA.xm[s2];
      z += d * d / v;
      sw += 1.0 / v;
      swd += d / v;
    }
    z /= S;
    if (z <= M.cov_thr_mean) return true;
    if (CB.len > P.link_repeat_frac * CA.len) return false;
    double mu = swd / sw;
    double rz = 0;
    for (int s2 = 0; s2 < S; s2++) {
      double v = CA.var[s2] + CB.var[s2] + eta_c2;
      double d = CB.xm[s2] - CA.xm[s2] - mu;
      rz += d * d / v;
    }
    bool shape_ok = S == 1 || rz / (S - 1) <= chi2_quantile(P.cov_p, S - 1) / (S - 1);
    return mu > 0 && mu <= std::log(P.link_max_ratio) && shape_ok;
  };
  if (!links.w.empty() && P.link_merge) {
    long lmerged = 0;
    for (int round = 0; round < 6; round++) {
      std::unordered_map<uint64_t, double> uw;
      std::vector<double> tot(n, 0.0);
      for (const auto& kv : links.w) {
        int a = (int)(kv.first >> 32), b = (int)(kv.first & 0xffffffffu);
        if (!D.has_depth[a] || !D.has_depth[b]) continue;
        int ua = dsu2.find(a), ub = dsu2.find(b);
        if (ua == ub) continue;
        uw[((uint64_t)std::min(ua, ub) << 32) | (uint64_t)std::max(ua, ub)] += kv.second;
        tot[ua] += kv.second;
        tot[ub] += kv.second;
      }
      std::vector<std::pair<double, uint64_t>> cand;
      for (const auto& kv : uw)
        if (kv.second >= P.link_min) cand.emplace_back(kv.second, kv.first);
      std::sort(cand.begin(), cand.end(), [](const std::pair<double, uint64_t>& x, const std::pair<double, uint64_t>& y) {
        if (x.first != y.first) return x.first > y.first;
        return x.second < y.second;
      });
      long merged = 0;
      for (const auto& c : cand) {
        int ua = (int)(c.second >> 32), ub = (int)(c.second & 0xffffffffu);
        if (dsu2.find(ua) != ua || dsu2.find(ub) != ub) continue;
        int A = ua, B = ub;
        if (cl2[B].len > cl2[A].len || (cl2[B].len == cl2[A].len && B < A)) std::swap(A, B);
        if (c.first < P.link_spec * tot[B]) continue;
        const Clu &CA = cl2[A], &CB = cl2[B];
        if (!link_cov_ok(CA, CB)) continue;
        bool pass;
        M.compare(Model::kview(CA), Model::kview(CB), eta_c2, P.tnf_level, P.tnf_mult * P.link_tnf, 1e30, pass,
                  P.link_proj);
        // many specific links to a much larger unit override composition (rRNA
        // operons and other atypical pieces); coverage was still checked above
        if (!pass && CB.len <= P.link_repeat_frac * CA.len && c.first >= P.link_strong &&
            c.first >= P.link_strong_spec * tot[B])
          pass = true;
        if (P.verbose >= 2)
          fprintf(stderr, "[link-cand] %s(%.0f) %s(%.0f) w=%.1f tot=%.1f pass=%d\n", D.name[A].c_str(), CA.len,
                  D.name[B].c_str(), CB.len, c.first, tot[B], (int)pass);
        if (!pass) continue;
        M.absorb(cl2[A], cl2[B]);
        dsu2.p[B] = A;
        usize[A] += usize[B];
        cl2[B] = Clu();
        merged++;
      }
      lmerged += merged;
      if (!merged) break;
    }
    if (P.verbose) fprintf(stderr, "[links] merged=%ld\n", lmerged);
  }

  // ------------------------------------------------ link-based relocation
  // A small member whose read-pair links point strongly and specifically to a
  // different, much larger unit is moved there (coverage permitting).
  std::vector<int> moved(n, -1);
  if (!links.w.empty() && P.link_merge) {
    std::vector<std::unordered_map<int, double>> lw(n);
    std::vector<double> ltot(n, 0.0);
    for (const auto& kv : links.w) {
      int a = (int)(kv.first >> 32), b = (int)(kv.first & 0xffffffffu);
      if (!D.has_depth[a] || !D.has_depth[b]) continue;
      lw[a][dsu2.find(b)] += kv.second;
      lw[b][dsu2.find(a)] += kv.second;
      ltot[a] += kv.second;
      ltot[b] += kv.second;
    }
    int nmoved = 0;
    for (int i = 0; i < n; i++) {
      if (!D.has_depth[i] || ltot[i] < P.link_strong) continue;
      int u = dsu2.find(i);
      if (usize[u] < 2) continue;  // singletons were handled by link merges
      int bx = -1;
      double bw = 0;
      for (const auto& kv : lw[i])
        if (kv.second > bw || (kv.second == bw && kv.first < bx)) {
          bw = kv.second;
          bx = kv.first;
        }
      if (bx < 0 || bx == u || usize[bx] < 2) continue;
      if (bw < P.link_strong || bw < P.link_strong_spec * ltot[i]) continue;
      if (D.len[i] > P.link_repeat_frac * cl2[bx].len) continue;
      Clu ci = M.single(i);
      if (!link_cov_ok(cl2[bx], ci)) continue;
      moved[i] = bx;
      nmoved++;
    }
    if (P.verbose) fprintf(stderr, "[links] relocated=%d\n", nmoved);
  }

  // ------------------------------------------------ recruitment of leftovers
  // Multi-member units act as targets; singletons (short, ejected or unclustered
  // contigs) are tested against every target and joined only if uniquely compatible.
  std::vector<int> targets, leftovers;
  for (int i = 0; i < n; i++) {
    if (!D.has_depth[i]) continue;
    int r = dsu2.find(i);
    if (r == i && usize[i] >= 2) targets.push_back(i);
    if (usize[r] == 1) leftovers.push_back(i);
  }
  // link evidence per leftover: best-linked target unit and its weight
  std::unordered_map<int, int> lpos;
  for (size_t li = 0; li < leftovers.size(); li++) lpos[leftovers[li]] = (int)li;
  std::vector<int> lbest(leftovers.size(), -1);
  std::vector<double> lbw(leftovers.size(), 0.0);
  {
    std::vector<std::unordered_map<int, double>> lw(leftovers.size());
    for (const auto& kv : links.w) {
      int a = (int)(kv.first >> 32), b = (int)(kv.first & 0xffffffffu);
      for (int t = 0; t < 2; t++) {
        int x = t ? b : a, y = t ? a : b;
        auto it = lpos.find(x);
        if (it == lpos.end() || !D.has_depth[y]) continue;
        int ry = dsu2.find(y);
        if (usize[ry] >= 2) lw[it->second][ry] += kv.second;
      }
    }
    for (size_t li = 0; li < leftovers.size(); li++)
      for (const auto& kv : lw[li])
        if (kv.second > lbw[li] || (kv.second == lbw[li] && kv.first < lbest[li])) {
          lbw[li] = kv.second;
          lbest[li] = kv.first;
        }
  }
  std::vector<int> rec(leftovers.size(), -1);
  parallel_for((int)leftovers.size(), P.threads, [&](int li) {
    int i = leftovers[li];
    double best = 1e300, second = 1e300;
    int bt = -1;
    bool bpass = false;
    for (int r : targets) {
      bool pass;
      double d = M.compare(M.cview(i), Model::kview(cl2[r]), eta_c2, P.recruit_tnf_level, P.recruit_tnf_mult,
                           M.rec_cov_thr_mean, pass);
      if (d < best) {
        second = best;
        best = d;
        bt = r;
        bpass = pass;
      } else if (d < second) {
        second = d;
      }
    }
    if (bt >= 0 && bpass && second >= best + P.recruit_margin) rec[li] = bt;
    if (rec[li] >= 0 && lbw[li] >= P.link_min && lbest[li] != rec[li]) rec[li] = -1;  // links disagree
  });
  std::vector<int> label(n, -1);
  for (int i = 0; i < n; i++) {
    if (!D.has_depth[i]) continue;
    int r = dsu2.find(i);
    if (usize[r] >= 2) label[i] = moved[i] >= 0 ? moved[i] : r;
  }
  int nrec = 0;
  for (size_t li = 0; li < leftovers.size(); li++)
    if (rec[li] >= 0) {
      label[leftovers[li]] = rec[li];
      nrec++;
    }
  if (P.verbose) fprintf(stderr, "[recruit] leftovers=%zu recruited=%d\n", leftovers.size(), nrec);

  // ------------------------------------------------ output
  // Group by label; unlabelled contigs become singleton bins.
  std::vector<std::vector<int>> groups;
  {
    std::unordered_map<int, int> gid;
    for (int i = 0; i < n; i++) {
      int a = label[i];
      if (a < 0) {
        groups.push_back({i});
        continue;
      }
      auto it = gid.find(a);
      if (it == gid.end()) {
        gid[a] = (int)groups.size();
        groups.push_back({i});
      } else {
        groups[it->second].push_back(i);
      }
    }
  }
  std::vector<long> glen(groups.size(), 0);
  for (size_t g = 0; g < groups.size(); g++)
    for (int i : groups[g]) glen[g] += D.len[i];
  std::vector<int> order(groups.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    if (glen[a] != glen[b]) return glen[a] > glen[b];
    return groups[a][0] < groups[b][0];
  });
  FILE* fo = fopen(P.out.c_str(), "w");
  if (!fo) {
    fprintf(stderr, "cannot write %s\n", P.out.c_str());
    return 1;
  }
  int nb = 0, nmulti = 0;
  for (int g : order) {
    nb++;
    if (groups[g].size() > 1) nmulti++;
    for (int i : groups[g]) fprintf(fo, "%s\tbin_%05d\n", D.name[i].c_str(), nb);
  }
  if (fclose(fo) != 0) {
    fprintf(stderr, "error writing %s\n", P.out.c_str());
    return 1;
  }
  if (P.verbose) fprintf(stderr, "[output] bins=%d multi-contig=%d\n", nb, nmulti);
  return 0;
}
