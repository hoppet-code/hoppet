// Accuracy of the custom log(log(x)) and exp(exp(x)) against the standard
// library in long double, over more than the range that hoppet uses, and
// their behaviour at the ends of the range.
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>

extern "C" void hoppet_init_custom_mathfunctions();
extern "C" double hoppet_loglog(double x);
extern "C" double hoppet_expexp(double x);

static int failures = 0;

static void check(bool ok, const char *what) {
  if (ok) return;
  std::printf("FAILED: %s\n", what);
  ++failures;
}

int main() {
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const int n = 1000000;
  hoppet_init_custom_mathfunctions();
  hoppet_init_custom_mathfunctions();    // a second call is harmless

  // Arguments are Q/lambda_eff, i.e. at least 2
  const double loglog_limit = 1e-14;
  double worst = 0, at = 0, back = 0, previous = -inf;
  for (int i = 0; i <= n; ++i) {
    const double x = 1.001 * std::pow(1e12, double(i) / n);
    const double val = hoppet_loglog(x);
    const double err = std::fabs(double(val - std::log(std::log((long double)x))));
    if (!(err <= worst)) { worst = err; at = x; }
    back = std::max(back, previous - val);
    previous = val;
  }
  // both sides of the points where the intervals change
  double step = 0;
  for (int p = 16; p < 60 * 16; ++p) {
    const double x2 = std::ldexp(1 + (p % 16) / 16.0, p / 16);
    step = std::max(step, hoppet_loglog(std::nextafter(x2, 0.0)) - hoppet_loglog(x2));
    for (double x : {std::nextafter(x2, 0.0), x2, std::nextafter(x2, inf)}) {
      const double err = std::fabs(double(hoppet_loglog(x) - std::log(std::log((long double)x))));
      if (!(err <= worst)) { worst = err; at = x; }
    }
  }
  std::printf("loglog: largest absolute error %.2e at x = %.10g (limit %.0e)\n", worst, at, loglog_limit);
  check(worst < loglog_limit, "accuracy of loglog");
  std::printf("loglog: largest step down %.1e, between intervals %.1e\n", back, step);
  check(back <= 0 && step < 1e-14, "loglog increases with x");
  check(hoppet_loglog(inf) == inf && std::isnan(hoppet_loglog(nan)), "loglog of infinity and NaN");
  check(hoppet_loglog(1.5) == std::log(std::log(1.5)), "loglog below its table");

  const double expexp_limit = 1e-14;
  const double top = std::log(std::log(DBL_MAX));
  // Rounding of exp(x) is amplified by its size, in the standard library too
  worst = at = 0;
  for (int i = 0; i <= n; ++i) {
    const double x = -40 + (top - 1e-6 + 40) * i / n;
    const long double ref = std::exp(std::exp((long double)x));
    const double err = double(std::fabs((hoppet_expexp(x) - ref) / ref)) / std::max(1.0, std::exp(x) / 20);
    if (!(err <= worst)) { worst = err; at = x; }
  }
  std::printf("expexp: largest relative error %.2e at x = %.10g (limit %.0e)\n", worst, at, expexp_limit);
  check(worst < expexp_limit, "accuracy of expexp");
  check(std::fabs(hoppet_expexp(0.0) - std::exp(1.0)) < 1e-13, "expexp(0) = e");
  check(hoppet_expexp(-inf) == 1 && hoppet_expexp(-1000) == 1, "expexp far below 0 is 1");
  check(hoppet_expexp(inf) == inf && hoppet_expexp(top + 1e-3) == inf, "expexp overflows to infinity");
  check(std::isnan(hoppet_expexp(nan)), "expexp of NaN");

  // hoppet converts Q to lnlnQ with the standard library and back with
  // expexp; the result must be well within the 1e-10 it keeps from thresholds
  worst = 0;
  for (int i = 0; i <= n; ++i) {
    const double q = 2 * std::pow(1e7, double(i) / n);
    worst = std::max(worst, std::fabs(hoppet_expexp(std::log(std::log(q))) / q - 1));
  }
  std::printf("expexp(log(log(Q)))/Q - 1: largest %.2e\n", worst);
  check(worst < 1e-12, "round trip Q -> lnlnQ -> Q");

  if (failures == 0) std::printf("all checks passed\n");
  return failures != 0;
}
