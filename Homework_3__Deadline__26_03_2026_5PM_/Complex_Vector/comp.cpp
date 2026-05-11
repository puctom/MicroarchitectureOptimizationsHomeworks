#include <immintrin.h>
#include "common.h"

void slow_performance1(double* x, double* y, int n) {
    for (int i = 0; i < n; i++) {
        if (fabs(x[i]) > fabs(y[i])) {
            y[i] += x[i] + 2*i;
        }
        else {
            y[i] = x[i]*x[i] - y[i];
        }
    }
}


void myVec(double* x, double* y, int n) {
    __m256d zeros = _mm256_set1_pd(0);
    // __m256d mones = _mm256_set1_pd(-1.0); 
    __m256d signsMask = _mm256_set1_pd(-0.0);
    __m256d abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFULL));
    
    __m256d ind = _mm256_set_pd(6, 4, 2, 0);
    __m256d incr = _mm256_set1_pd(8);
    // __m256d abs_mask = _mm256_set1_pd(abs_maskOne);
    for (int i = 0; i < n; i+=4) {
        __m256d ys = _mm256_load_pd(y + i);
        __m256d xs = _mm256_load_pd(x + i);
        __m256d vmasky = _mm256_cmp_pd(ys, zeros, _CMP_GT_OQ);
        
        // Firstly , compute flags of fabs ( x [ i ]) > fabs ( y [ i ]))
        
        // __m256d xgty, xltmy, xgtmy, xlty, ypos, yneg, yflags ;
        // xgty = _mm256_cmp_pd(xs, ys, _CMP_GT_OQ);
        // xltmy = _mm256_cmp_pd(xs, mys, _CMP_LT_OQ);
        // xgtmy = _mm256_cmp_pd(xs, mys, _CMP_GT_OQ);
        // xlty = _mm256_cmp_pd(xs, ys, _CMP_LT_OQ);
        
        // ypos = _mm256_and_pd(vmasky, _mm256_or_pd(xgty, xltmy));
        // yneg = _mm256_andnot_pd(vmasky, _mm256_or_pd(xgtmy, xlty));
        // yflags = _mm256_or_pd(ypos, yneg);
        // Smarter way is to simply compute the abs values by masking out the sign bit
        // we set it to zero, hence the numbers change into their abs values, 
        // which we can simply compare
        __m256d xfabs, yfabs ;
        xfabs = _mm256_and_pd(abs_mask, xs);
        yfabs = _mm256_and_pd(abs_mask, ys);
        __m256d yflags = _mm256_cmp_pd(xfabs, yfabs, _CMP_GT_OQ );
        
        
        __m256d ysnewtop = _mm256_add_pd(xs, _mm256_add_pd(ind, ys));
        __m256d ysnewbottom = _mm256_fmsub_pd(xs, xs, ys);
        
        __m256d resys = _mm256_blendv_pd(ysnewbottom, ysnewtop, yflags);
        _mm256_store_pd(y + i, resys);
        ind = _mm256_add_pd(ind, incr);
    }
}

void maxperformance(double* x, double* y, int n) {
    myVec(x, y, n);
}


/*
* Called by the driver to register your functions
* Use add_function(func, description) to add your own functions
*/
void register_functions() {
  add_function(&slow_performance1, "slow_performance1");
  add_function(&myVec, "myVec");
  add_function(&maxperformance, "maxperformance");
}