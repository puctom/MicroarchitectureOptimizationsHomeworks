#include <math.h>

void baseline(double* x, double *y, double* z, int n) {
  double s = 0.0;
  for (int i = 0; i < n; i++) {
    s = s + y[i] * y[i] * z[i] + x[i];
  }
  x[0] = s;
}

void comp(double *x, double *y, double* z, int n) {
  /* Write your implementation here */
  double s0 = 0.0;
    double s1 = 0.0;
    double s2 = 0.0;
    double s3 = 0.0;
    double s4 = 0.0;
    double s5 = 0.0;
    double s6 = 0.0;
    double s7 = 0.0;
    int i = 0;
    for(; i + 7 < n; i+=8) {
        s0 = s0 + y[i] * y[i] * z[i] + x[i];
        s1 = s1 + y[i + 1] * y[i + 1] * z[i + 1] + x[i + 1];
        s2 = s2 + y[i + 2] * y[i + 2] * z[i + 2] + x[i + 2];
        s3 = s3 + y[i + 3] * y[i + 3] * z[i + 3] + x[i + 3];
        s4 = s4 + y[i + 4] * y[i + 4] * z[i + 4] + x[i + 4];
        s5 = s5 + y[i + 5] * y[i + 5] * z[i + 5] + x[i + 5];
        s6 = s6 + y[i + 6] * y[i + 6] * z[i + 6] + x[i + 6];
        s7 = s7 + y[i + 7] * y[i + 7] * z[i + 7] + x[i + 7];
    }

    // cleanup
    for(; i < n; i+=1) { 
        s0 += s0 + y[i] * y[i] * z[i] + x[i];
    }

    x[0] = s0 + s1 + s2 + s3 + s4 + s5 + s6 + s7;
}