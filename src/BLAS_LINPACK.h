/* added to avoid warnings with conflicting definitions in armadillo and R
 * headers. */

#include <cstddef>

void update_rows(double *r, int p, const double *x, const double *y,
                 std::size_t count, double *z, double &rho,
                 double *c, double *s, double *work);

bool downdate_rows(double *r, int p, const double *x, const double *y,
                   std::size_t count, double *z, double &rho,
                   double *c, double *s, double *work);

void factor_first_window(double *x, int rows, int cols, double *qty,
                         double *qraux);

int invert_crossproduct(double *factor, int size);

double append_joint_row(double *r, double *row, int p, double *c, double *s);
void rotate_responses(double *d, double *y, int p, const double *c, const double *s);
