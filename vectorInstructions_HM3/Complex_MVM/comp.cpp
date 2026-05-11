#include <immintrin.h>
#include "common.h"

void slow_performance1(complex_t* A, complex_t* x, complex_t* y, int n) {
    complex_t t, sum;
    for (int i = 0; i < n; i++) {
        sum = {0.0, 0.0};
        for (int j = 0; j < n; j++) {
            t = mul(A[i*n + j], x[j]);
            sum = add(sum, t);
        }
        y[i] = sum;
    }
}


void myVec(complex_t* A, complex_t* x, complex_t* y, int n) {
    complex_t t, sum;
    double x_scaled[64];
    for (int i = 0; i < n; i++) {
        x_scaled[i] = 2.0 * x[i].re;   
    }
    // __m256d twos = _mm256_set1_pd(2.0);
    __m256d motmot = _mm256_set_pd( 2.0, -1.0, 2.0, -1.0);
    for (int r = 0; r < n; r += 2) {
        // sum = {0.0, 0.0};
        __m256d res = _mm256_set1_pd(0);
        __m256d res2 = _mm256_set1_pd(0);
        for (int c = 0; c < n; c+=2) {
            // t = mul(A[i*n + j], x[j]);
            // sum = add(sum, t);
            double* fd = (double*) &A[r*n + c];
            double* sd = (double*) &A[(r + 1) *n + c];
            
            __m256d xrs  = _mm256_set1_pd(x_scaled[c]);
            __m256d xis  = _mm256_set1_pd(x[c].im);
            
            
            // __m256i indices = _mm256_set_epi64x(sd + 1 - fd, sd - fd, 1, 0);
            // __m256d ariri = _mm256_i64gather_pd(fd, indices, sizeof(double));
            __m128d val_r0 = _mm_loadu_pd(fd);
            __m128d val_r1 = _mm_loadu_pd(sd);
            __m256d ariri = _mm256_castpd128_pd256(val_r0);
            ariri = _mm256_insertf128_pd(ariri, val_r1, 1);
            
            __m256d airir = _mm256_permute_pd(ariri, 0b0101);
            
            res = _mm256_fmadd_pd(ariri, xrs, res);
            __m256d xis_motmot = _mm256_mul_pd(xis, motmot);
            res = _mm256_fmadd_pd(airir, xis_motmot, res);
            
            
            double* fd2 = (double*) &A[r*n + c + 1];
            double* sd2 = (double*) &A[(r + 1) *n + c + 1];
            
            __m256d xrs2  = _mm256_set1_pd(x_scaled[c + 1]);
            __m256d xis2  = _mm256_set1_pd(x[c + 1].im);
            
            
            // __m256i indices = _mm256_set_epi64x(sd + 1 - fd, sd - fd, 1, 0);
            // __m256d ariri = _mm256_i64gather_pd(fd, indices, sizeof(double));
            __m128d val_r02 = _mm_loadu_pd(fd2);
            __m128d val_r12 = _mm_loadu_pd(sd2);
            __m256d ariri2 = _mm256_castpd128_pd256(val_r02);
            ariri2 = _mm256_insertf128_pd(ariri2, val_r12, 1);
            
            __m256d airir2 = _mm256_permute_pd(ariri2, 0b0101);
            
            res2 = _mm256_fmadd_pd(ariri2, xrs2, res2);
            __m256d xis_motmot2 = _mm256_mul_pd(xis2, motmot);
            res2 = _mm256_fmadd_pd(airir2, xis_motmot2, res2);
            
            // __m256d acc12 = _mm256_mul_pd(ariri2, xrs2);
            // // acc1 = _mm256_mul_pd(acc1, twos);
            
            // __m256d acc22 = _mm256_mul_pd(airir2, xis2);
            // res2 = _mm256_add_pd(res2, _mm256_fmadd_pd(acc22, motmot, acc12));
            
            
        }
        res = _mm256_add_pd(res, res2);
        _mm256_store_pd((double*)(y+r), res);
    }
}


void myVecRowMajor(complex_t* A, complex_t* x, complex_t* y, int n) {
    const int sizeN = 64;
    __m256d xres[sizeN / 2];
    __m256d xims[sizeN / 2];
    
    for(int i=0;i<sizeN;i+=2) {
      xres[i / 2] = _mm256_set_pd(2 * x[i + 1].re, 2 * x[i + 1].re, 2 * x[i].re, 2 * x[i].re);
      xims[i / 2] = _mm256_set_pd(2 * x[i + 1].im, -1 * x[i + 1].im, 2 * x[i].im, -1 * x[i].im);
    }
  
    for (int r = 0; r < n; r += 4) {
        __m256d res11 = _mm256_setzero_pd();
        __m256d res21 = _mm256_setzero_pd();
        __m256d res31 = _mm256_setzero_pd();
        __m256d res41 = _mm256_setzero_pd();
        __m256d res12 = _mm256_setzero_pd();
        __m256d res22 = _mm256_setzero_pd();
        __m256d res32 = _mm256_setzero_pd();
        __m256d res42 = _mm256_setzero_pd();
        
        complex_t* row0 = &A[(r + 0) * n];
        complex_t* row1 = &A[(r + 1) * n];
        complex_t* row2 = &A[(r + 2) * n];
        complex_t* row3 = &A[(r + 3) * n];
        
        for (int c = 0; c < n; c+=2) {
            __m256d xrs = xres[c / 2];
            __m256d xis = xims[c / 2];
            
            __m256d ariri = _mm256_load_pd((double*)&row0[c]);
            __m256d airir = _mm256_permute_pd(ariri, 0b0101);
            
            res11 = _mm256_fmadd_pd(ariri, xrs, res11);
            res12 = _mm256_fmadd_pd(airir, xis, res12);
            
            
            __m256d ariri1 = _mm256_load_pd((double*)&row1[c]);
            __m256d airir1 = _mm256_permute_pd(ariri1, 0b0101);
            
            res21 = _mm256_fmadd_pd(ariri1, xrs, res21);
            res22 = _mm256_fmadd_pd(airir1, xis, res22);
            
            __m256d ariri2 = _mm256_load_pd((double*)&row2[c]);
            __m256d airir2 = _mm256_permute_pd(ariri2, 0b0101);
            
            res31 = _mm256_fmadd_pd(ariri2, xrs, res31);
            res32 = _mm256_fmadd_pd(airir2, xis, res32);
            
            __m256d ariri4 = _mm256_load_pd((double*)&row3[c]);
            __m256d airir4 = _mm256_permute_pd(ariri4, 0b0101);
            
            res41 = _mm256_fmadd_pd(ariri4, xrs, res41);
            res42 = _mm256_fmadd_pd(airir4, xis, res42);
        }
        __m256d res1 = _mm256_add_pd(res11, res12);
        __m256d res2 = _mm256_add_pd(res21, res22);
        __m256d res3 = _mm256_add_pd(res31, res32);
        __m256d res4 = _mm256_add_pd(res41, res42);
        
        __m128d res1reim= _mm_add_pd(_mm256_castpd256_pd128(res1), _mm256_extractf128_pd(res1, 1));
        __m128d res2reim= _mm_add_pd(_mm256_castpd256_pd128(res2), _mm256_extractf128_pd(res2, 1));
        __m128d res3reim= _mm_add_pd(_mm256_castpd256_pd128(res3), _mm256_extractf128_pd(res3, 1));
        __m128d res4reim= _mm_add_pd(_mm256_castpd256_pd128(res4), _mm256_extractf128_pd(res4, 1));
        _mm_store_pd((double*)(&y[r + 0]), res1reim);
        _mm_store_pd((double*)(&y[r + 1]), res2reim);
        _mm_store_pd((double*)(&y[r + 2]), res3reim);
        _mm_store_pd((double*)(&y[r + 3]), res4reim);
    }
}

void maxperformance(complex_t* A, complex_t* x, complex_t* y, int n) {
  myVecRowMajor(A, x, y, n);
}


/*
* Called by the driver to register your functions
* Use add_function(func, description) to add your own functions
*/
void register_functions() {
  add_function(&slow_performance1, "slow_performance1");
  add_function(&myVec, "myVec");
  add_function(&myVecRowMajor, "myVecRowMajor");
  add_function(&maxperformance, "maxperformance");
}