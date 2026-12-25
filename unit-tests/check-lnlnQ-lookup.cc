// Lookups in a table of a function that the interpolation reproduces exactly:
// linear in y = ln 1/x and in lnlnQ. The c, b and t distributions jump from 0
// at their thresholds, so that a lookup in the wrong segment is noticed.
// Works for the standard and the custom log(log()) and exp(exp()).
#include "hoppet.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

static const double mass[3] = {1.5, 4.75, 173.0}, Qmin = 1.0, Qmax = 1e4;
static const double lambda = std::min(0.5 * Qmin, 0.1);   // as in pdf_tabulate.F90
static const double limit = 1e-10;
static int failures = 0;
static double worst = 0;

static double value(int iflv, double x, double Q) {
  if (std::abs(iflv) >= 4 && Q < mass[std::abs(iflv) - 4]) return 0;
  return 10 + iflv + 0.3 * std::log(1 / x) + 2 * std::log(std::log(Q / lambda));
}
static void pdf(const double &x, const double &Q, double *res) {
  for (int i = -6; i <= 6; ++i) res[i + 6] = value(i, x, Q);
}
static void check(double x, double Q, const char *what) {
  double res[13];
  hoppetEval(x, Q, res);
  for (int i = -6; i <= 6; ++i) {
    const double one = hoppetEvalIFlv(x, Q, i + 6), ref = value(i, x, Q);
    const double err = std::max(std::fabs(res[i + 6] - ref), std::fabs(one - ref));
    if (err <= limit) { worst = std::max(worst, err); continue; }
    if (++failures <= 20)
      std::printf("FAILED %s: x=%g Q=%.17g flavour %d: %.12g and %.12g, expected %.12g\n", what, x, Q, i, res[i + 6], one, ref);
  }
}

int main() {
  hoppetSetPoleMassVFN(mass[0], mass[1], mass[2]);
  for (int order = 2; order <= 4; ++order) {
    hoppetSetYLnlnQInterpOrders(order, order);
    hoppetStartExtended(12.0, 0.1, Qmin, Qmax, 0.025, 1, -6, hoppet::factscheme_MSbar);
    hoppetSetCoupling(0.35, 2.0, 1);
    hoppetAssign(pdf);
    for (double x : {1e-4, 0.01, 0.3}) {
      for (int i = 0; i <= 20000; ++i)
        check(x, std::min(Qmax, Qmin * std::pow(Qmax / Qmin, i / 20000.0)), "scan");
      check(x, Qmin, "Qmin");
      check(x, Qmax, "Qmax");
      check(x, Qmin * (1 + 1e-7), "just above Qmin");
      check(x, Qmax * (1 - 1e-7), "just below Qmax");
      for (double m : mass) {
        check(x, m, "threshold");
        for (double d : {1e-8, 1e-7, 1e-6, 1e-5, 1e-4}) {
          check(x, m * (1 - d), "below threshold");
          check(x, m * (1 + d), "above threshold");
        }
      }
      // both sides of points where the custom loglog changes intervals
      for (double Q = lambda * 16; Q < Qmax; Q *= 1.0625) {
        check(x, Q, "power of 2");
        check(x, std::nextafter(Q, 0.0), "power of 2");
      }
    }
    hoppetDeleteAll();
  }
  // a charm mass equal to the lowest Q, as in CT10nlo: must not be refused
  for (double m : {1.3, 1.275, 1.4, 1.51, 1.6, 1.7}) {
    hoppetSetPoleMassVFN(m, mass[1], mass[2]);
    hoppetSetYLnlnQInterpOrders(2, 2);
    hoppetStartExtended(12.0, 0.1, m, Qmax, 0.025, 1, -6, hoppet::factscheme_MSbar);
    hoppetSetCoupling(0.35, 2.0, 1);
    hoppetAssign(pdf);
    double res[13];
    hoppetEval(0.01, 2 * m, res);
    if (!(std::fabs(res[6] - value(0, 0.01, 2 * m)) < limit)) {
      std::printf("FAILED: charm mass at Qmin = %g\n", m);
      ++failures;
    }
    hoppetDeleteAll();
  }
  // the ends of the table must be accepted for any limits
  hoppetSetPoleMassVFN(mass[0], mass[1], mass[2]);
  hoppetSetYLnlnQInterpOrders(2, 2);
  for (int i = 0; i < 200; ++i) {
    const double qlo = 1 + 0.002 * i, qhi = 3000 * std::pow(100.0, i / 200.0);
    hoppetStartExtended(5.0, 0.2, qlo, qhi, 0.05, 1, -6, hoppet::factscheme_MSbar);
    hoppetSetCoupling(0.35, 2.0, 1);
    hoppetAssign(pdf);
    for (double Q : {qlo, std::nextafter(qlo, 10.0), qhi, std::nextafter(qhi, 0.0)}) check(0.1, Q, "ends of the table");
    hoppetDeleteAll();
  }
  // also where Qmax/lambda is where the custom loglog changes intervals
  for (int i = 0; i < 64; ++i) {
    const double qhi = lambda * std::ldexp(1 + (i % 16) / 16.0, 14 + i / 16);
    hoppetStartExtended(5.0, 0.2, Qmin, qhi, 0.05, 1, -6, hoppet::factscheme_MSbar);
    hoppetSetCoupling(0.35, 2.0, 1);
    hoppetAssign(pdf);
    double Q = qhi;
    for (int k = 0; k < 20; ++k, Q = std::nextafter(Q, 0.0)) check(0.1, Q, "just below Qmax");
    hoppetDeleteAll();
  }
  std::printf("largest error %.2e (limit %.0e)\n%s\n", worst, limit, failures ? "some checks failed" : "all checks passed");
  return failures != 0;
}
