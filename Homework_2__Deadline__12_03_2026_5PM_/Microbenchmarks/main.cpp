#include <iostream>
#include <iomanip>
#include <cmath>
#include "include/microbenchmark.h"
#include <fenv.h>

using namespace std;

typedef double (*funPtr_t)();

void run_microbenchmark(microbenchmark_mode_t test) {
    funPtr_t f;
    
    string test_name;
    switch (test) {
      case FMA_LAT        : test_name = "fma latency         "; f = microbenchmark_get_fma_latency; break;
      case FMA_REC_TP     : test_name = "fma rec_tp          "; f = microbenchmark_get_fma_rec_tp    ; break;
      case SQT_LAT        : test_name = "sqt latency         "; f = microbenchmark_get_sqrt_latency; break;
      case SQT_REC_TP     : test_name = "sqt rec_tp          "; f = microbenchmark_get_sqrt_rec_tp    ; break;
      case SQT_LAT_MIN    : test_name = "sqt latency (min)   "; f = microbenchmark_get_sqrt_latency; break;
      case SQT_REC_TP_MIN : test_name = "sqt rec_tp  (min)   "; f = microbenchmark_get_sqrt_rec_tp    ; break;
      case FOO_LAT        : test_name = "foo latency         "; f = microbenchmark_get_foo_latency; break;
      case FOO_REC_TP     : test_name = "foo rec_tp          "; f = microbenchmark_get_foo_rec_tp    ; break;
      case FOO_LAT_MIN    : test_name = "foo latency (min)   "; f = microbenchmark_get_foo_latency; break;
      case FOO_REC_TP_MIN : test_name = "foo rec_tp  (min)   "; f = microbenchmark_get_foo_rec_tp    ; break;
      default: cout << "Out of range" << endl;  return;
    }
    
    /* Initialize and run microbenchmark */
    initialize_microbenchmark_data(test);
    double cycles = f();
    
    /* Print results */
    cout << "Measured "  << test_name << " : ";
    cout << "\033[1;35m" << setw(8)  << cycles << "\033[0m" << " cyc";
    cout << endl;
}

int main () {
    // feenableexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO); // Exception when nan is detected
    for (int i = START_TEST; i <= END_TEST; ++i) {
      auto test = (microbenchmark_mode_t) i;
      run_microbenchmark(test);
    }    
    cout << "End of benchmark" << endl;
    return 0;
}