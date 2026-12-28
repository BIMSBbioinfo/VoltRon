#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

// x, y, w: cells (finite coordinates, one weight each); X, Y: pixel centers along columns / rows;
// blur: kernel width in pixels, one image channel per entry.  Returns an array (channels, rows, cols),
// or, with a single channel, the matrix (rows, cols): the buffer is the same, only its dim differs.
// [[Rcpp::export(name = ".rasterize")]]
NumericVector rasterize_points(NumericVector x, NumericVector y, NumericVector w, NumericVector X,
                              NumericVector Y, double dx, NumericVector blur, bool windowing,
                              bool wavelet) {
  const R_xlen_t N = x.size();
  const int H = (int)Y.size(), Wd = (int)X.size(), C = (int)blur.size();
  if (y.size() != N || w.size() != N) stop("x, y and w must have the same length");
  if (H < 1 || Wd < 1 || C < 1) stop("empty grid or no blur");
  
  // r = ceil(4 * max(blur)) pixels; kernel exp(-d^2 / (2 (2 blur dx)^2))
  const int r = (int)std::ceil(*std::max_element(blur.begin(), blur.end()) * 4);
  std::vector<double> den(C);
  for (int b = 0; b < C; ++b) {
    const double s = dx * blur[b] * 2;
    den[b] = 2.0 * (s * s);
  }
  
  NumericVector out((R_xlen_t)C * H * Wd);  // zero-initialised, index c + C * (row + H * col)
  // with C == 1 the index c + C * (row + H * col) is row + H * col, the layout of an R matrix
  out.attr("dim") = (C == 1) ? IntegerVector::create(H, Wd) : IntegerVector::create(C, H, Wd);
  double* W = out.begin();
  
  const int maxwin = windowing ? (2 * r + 1) : std::max(H, Wd);
  std::vector<double> k((size_t)C * (windowing ? (size_t)maxwin * maxwin : (size_t)H * Wd));
  std::vector<double> sum(C);
  
  for (R_xlen_t n = 0; n < N; ++n) {
    if ((n & 4095) == 0) checkUserInterrupt();
    int row0 = 0, row1 = H - 1, col0 = 0, col1 = Wd - 1;
    if (windowing) {
      // std::nearbyint rounds half to even, like numpy.round; clamping in double avoids overflow
      const double col = std::nearbyint((x[n] - X[0]) / dx), row = std::nearbyint((y[n] - Y[0]) / dx);
      const double hi_r = H - 1, hi_c = Wd - 1;
      row0 = (int)std::min(std::max(row - r, 0.0), hi_r);
      row1 = (int)std::min(std::max(row + r, 0.0), hi_r);
      col0 = (int)std::min(std::max(col - r, 0.0), hi_c);
      col1 = (int)std::min(std::max(col + r, 0.0), hi_c);
    }
    const int nr = row1 - row0 + 1, nc = col1 - col0 + 1;
    
    std::fill(sum.begin(), sum.end(), 0.0);
    for (int j = 0; j < nc; ++j) {
      const double ddx = X[col0 + j] - x[n];
      const double ddx2 = ddx * ddx;
      for (int i = 0; i < nr; ++i) {
        const double ddy = Y[row0 + i] - y[n];
        const double d2 = ddx2 + ddy * ddy;
        double* kp = &k[((size_t)j * nr + i) * C];
        for (int b = 0; b < C; ++b) {
          kp[b] = std::exp(-d2 / den[b]);
          sum[b] += kp[b];
        }
      }
    }
    for (int j = 0; j < nc; ++j) {
      for (int i = 0; i < nr; ++i) {
        double* kp = &k[((size_t)j * nr + i) * C];
        for (int b = 0; b < C; ++b) {
          kp[b] /= sum[b];
          kp[b] *= w[n];
        }
        // difference between scales (blur sorted from greatest to least): kernel b minus b - 1
        if (wavelet)
          for (int b = C - 1; b >= 1; --b) kp[b] = kp[b] - kp[b - 1];
        double* op = &W[(size_t)C * ((size_t)(row0 + i) + (size_t)H * (col0 + j))];
        for (int b = 0; b < C; ++b) op[b] += kp[b];
      }
    }
  }
  return out;
}