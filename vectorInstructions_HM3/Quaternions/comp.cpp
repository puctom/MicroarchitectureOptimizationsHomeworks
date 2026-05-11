#include <immintrin.h>
#include "common.h"
#include "quaternion.h"

void slow_performance1(quaternion_t x[N], quaternion_t y[N],quaternion_t A[N][N]) {
    for (int i = 0; i < N; i++) {
      for (int j = 0; j < N; j++) {
            A[i][j] = mul(x[i], y[j]);
        }
    }
}

inline __m256d multXY(__m256d qx, __m256d qy) {
  auto minus1Bit = 0x8000000000000000ULL; 
  __m256d signsMask2 = _mm256_castsi256_pd(_mm256_set_epi64x(0, minus1Bit, 0, minus1Bit));
  __m256d signsMask3 = _mm256_castsi256_pd(_mm256_set_epi64x(minus1Bit, 0, 0, minus1Bit));
  __m256d signsMask4 = _mm256_castsi256_pd(_mm256_set_epi64x(0, 0, minus1Bit, minus1Bit));
  
  __m256d xrs = _mm256_permute4x64_pd(qx, 0b00000000); //all rs etc
  __m256d xis = _mm256_permute4x64_pd(qx, 0b01010101);
  __m256d xjs = _mm256_permute4x64_pd(qx, 0b10101010);
  __m256d xks = _mm256_permute4x64_pd(qx, 0b11111111);
  
  __m256d yrijk = qy;
  __m256d yirkj = _mm256_permute_pd(qy, 0b0101);
  __m256d yjkri = _mm256_permute2f128_pd(qy, qy, 0b0001);
  __m256d ykjir = _mm256_permute_pd(yjkri, 0b0101);
    
  __m256d res = _mm256_mul_pd(xrs, yrijk);
  res = _mm256_fmadd_pd(xis, _mm256_xor_pd(signsMask2, yirkj), res);
  res = _mm256_fmadd_pd(xjs, _mm256_xor_pd(signsMask3, yjkri), res);
  res = _mm256_fmadd_pd(xks, _mm256_xor_pd(signsMask4, ykjir), res);
  
  return res;
}

void myVectorized(quaternion_t x[N], quaternion_t y[N],quaternion_t A[N][N]) {
    
    __m256d xs0 = _mm256_load_pd((double*)(&x[0]));
    __m256d xs1 = _mm256_load_pd((double*)(&x[1]));
    
    __m256d ys0 = _mm256_load_pd((double*)(&y[0]));
    __m256d ys1 = _mm256_load_pd((double*)(&y[1]));
    

    // I think the biggest good change is changin to different permutations of ys and xs: xs are uniform (though achieved with the same instruciton), 
    // while ys are more smartly permuted 
    _mm256_store_pd((double*)&A[0][0], multXY(xs0, ys0)  );
    _mm256_store_pd((double*)&A[0][1], multXY(xs0, ys1)  );
    _mm256_store_pd((double*)&A[1][0], multXY(xs1, ys0)  );
    _mm256_store_pd((double*)&A[1][1], multXY(xs1, ys1)  );
    
  
}


void maxperformance(quaternion_t x[N], quaternion_t y[N],quaternion_t A[N][N]) {
  myVectorized(x,y,A);
}
/*
* Called by the driver to register your functions
* Use add_function(func, description) to add your own functions
*/
void register_functions() {
  add_function(&slow_performance1, "slow_performance1");
  add_function(&myVectorized, "myVectorized");
  // add_function(&fast_performance1, "aiTest"); // For learning purposes
  add_function(&maxperformance, "maxperformance");
}