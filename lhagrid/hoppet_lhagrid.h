/// C interface to the Fortran module hoppet_lhagrid, which reads LHAPDF6
/// "lhagrid1" PDF sets without LHAPDF. For use from C and C++ programs.
///
/// A small library of its own (hoppet::hoppet_lhagrid); it needs neither
/// LHAPDF nor the hoppet library. Results agree with LHAPDF's default
/// interpolation, extrapolation and tabulated alpha_s to rounding accuracy.
///
/// Sets are searched for in LHAPDF_DATA_PATH (or LHAPATH if that is not set),
/// then in /usr/share/LHAPDF and /usr/local/share/LHAPDF.
///
/// Each member is an independent object. Any number of them can be open, and
/// evaluating them from several threads at once is safe.
#ifndef HOPPET_LHAGRID_H
#define HOPPET_LHAGRID_H

#ifdef __cplusplus
extern "C" {
#endif

/// The directories searched, separated by colons; returns the full length
int hoppet_lhagrid_data_path(char *buf, int buflen);

/// Load a member. Always returns a handle, to be released with _close; check
/// its _status before using it for anything but _status and _message.
void *hoppet_lhagrid_open(const char *set_name, int member);
void hoppet_lhagrid_close(void *pdf);

/// 0: usable, 1: not found, 2: malformed file, 3: feature not supported
int hoppet_lhagrid_status(void *pdf);
/// Copy the reason for a non-zero status to buf; returns its full length.
int hoppet_lhagrid_message(void *pdf, char *buf, int buflen);

/// x*f(x,Q^2) for tbar..dbar, g, d..t (the order of hoppetEval and LHAPDF).
/// NaN for x <= 0, x above the grid, or Q2 <= 0.
void hoppet_lhagrid_eval(void *pdf, double x, double q2, double res[13]);
/// x*f(x,Q^2) for one PDG id. 0 and 21 are both the gluon; an id that is not
/// in the grid gives 0.
double hoppet_lhagrid_eval_pid(void *pdf, int id, double x, double q2);
int hoppet_lhagrid_has_flavour(void *pdf, int id);

/// alpha_s(Q^2) from the table of the set (AlphaS_Type: ipol); NaN without one
double hoppet_lhagrid_alphas(void *pdf, double q2);
int hoppet_lhagrid_has_alphas(void *pdf);

/// Metadata from the member file, the .info file or lhapdf.conf, in this order.
/// _get_string returns the full length or -1 if the key is missing.
/// _get_real returns 1, or 0 and leaves val alone if missing or not a number.
int hoppet_lhagrid_get_string(void *pdf, const char *key, char *buf, int buflen);
int hoppet_lhagrid_get_real(void *pdf, const char *key, double *val);
/// Mass of quark |id| = 1 (d), 2 (u), 3 (s) ... 6 (t); -1 if not given
double hoppet_lhagrid_quark_mass(void *pdf, int id);

/// Number of x knots, Q knots (thresholds count twice) and flavours, and
/// their values, copied into arrays of these sizes
void hoppet_lhagrid_grid_size(void *pdf, int *nx, int *nq, int *nfl);
void hoppet_lhagrid_grid_knots(void *pdf, double *x, double *q, int *pid);

/// All members of a set on one common grid, for PDF uncertainties: position and
/// weights of a point are worked out once for all members. Usage and status as
/// for _open. Fails with status 3 if the grids of the members differ.
void *hoppet_lhagrid_set_open(const char *set_name);
void hoppet_lhagrid_set_close(void *set);
int hoppet_lhagrid_set_status(void *set);
int hoppet_lhagrid_set_message(void *set, char *buf, int buflen);
/// Number of members
int hoppet_lhagrid_set_size(void *set);
/// Metadata and alpha_s of a member: a handle for the functions above, except
/// that _eval and _eval_pid give NaN. It belongs to the set, so do not close
/// it. NULL if there is no such member.
void *hoppet_lhagrid_set_member(void *set, int member);
/// x*f(x,Q^2) for one PDG id: of all members, with size() results, or of one
void hoppet_lhagrid_set_eval_pid(void *set, int id, double x, double q2, double *res);
double hoppet_lhagrid_set_eval_member_pid(void *set, int member, int id, double x, double q2);

#ifdef __cplusplus
}
#endif
#endif
