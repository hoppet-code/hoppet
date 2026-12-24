/* The C interface, on the synthetic set written by test_lhagrid */
#include "hoppet_lhagrid.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;
#define CHECK(c) do { if (!(c)) { printf("FAILED: %s\n", #c); ++failures; } } while (0)

int main(void) {
  char buf[64], tiny[5];
  double res[13], val = -3, x[6], q[11];
  int nx, nq, nfl, pid[6];
  void *p = hoppet_lhagrid_open("Syn", 1);
  CHECK(hoppet_lhagrid_data_path(buf, 64) > 17 && !strncmp(buf, "lhagrid_test_sets", 17));
  CHECK(hoppet_lhagrid_status(p) == 0);
  if (hoppet_lhagrid_status(p) != 0) return 1;
  hoppet_lhagrid_eval(p, 0.01, 100., res);
  /* the function in test_lhagrid.f90, second subgrid */
  CHECK(fabs(res[6] - (4 + 2.1 + 0.2 * log(0.01) + 0.3 * log(100.) + 2)) < 1e-13);
  CHECK(fabs(res[8] - (4 + 0.2 + 0.2 * log(0.01) + 0.3 * log(100.) + 2)) < 1e-13);
  CHECK(res[6] == hoppet_lhagrid_eval_pid(p, 21, 0.01, 100.) && res[0] == 0);
  CHECK(hoppet_lhagrid_has_flavour(p, 22) && !hoppet_lhagrid_has_flavour(p, 5));
  CHECK(hoppet_lhagrid_has_alphas(p) && fabs(hoppet_lhagrid_alphas(p, 4.) - 0.4) < 1e-14);
  CHECK(hoppet_lhagrid_quark_mass(p, 1) == 0.005 && hoppet_lhagrid_quark_mass(p, 2) == 0.002);
  CHECK(hoppet_lhagrid_get_string(p, "PdfType", buf, 64) == 5 && !strcmp(buf, "error"));
  CHECK(hoppet_lhagrid_get_string(p, "PdfType", tiny, 5) == 5 && !strcmp(tiny, "erro"));
  CHECK(hoppet_lhagrid_get_string(p, "Nothing", buf, 64) == -1);
  CHECK(!hoppet_lhagrid_get_real(p, "Nothing", &val) && val == -3);
  CHECK(hoppet_lhagrid_get_real(p, "OrderQCD", &val) && val == 1);
  hoppet_lhagrid_grid_size(p, &nx, &nq, &nfl);
  CHECK(nx == 6 && nq == 11 && nfl == 6);
  hoppet_lhagrid_grid_knots(p, x, q, pid);
  CHECK(x[0] == 1e-4 && x[5] == 1 && q[3] == 3 && q[4] == 3 && q[10] == 5000 && pid[2] == 21);
  hoppet_lhagrid_close(p);

  p = hoppet_lhagrid_open("NoSuchSet", 0);
  CHECK(hoppet_lhagrid_status(p) == 1);
  CHECK(hoppet_lhagrid_message(p, buf, 64) > 0 && !strncmp(buf, "NoSuchSet: ", 11));
  hoppet_lhagrid_close(p);
  if (!failures) printf("all checks passed\n");
  return failures != 0;
}
