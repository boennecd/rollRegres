/* added to avoid warnings with conflicting definitions in armadillo and R
 * headers. */

void solve_coefficients(const double *factor, int p, double *coef);

void factor_first_window(double *x, int rows, int cols, double *qty,
                         double *qraux);

int invert_crossproduct(double *factor, int size);
