#include "include/microbenchmark.h"
#include "include/tsc_x86.h"
#include "include/foo.h"
#include <cmath>
#include <iostream>
#include <vector>
#include <algorithm>
#include <random>


std::mt19937 rng(std::random_device{}());
std::uniform_real_distribution<double> dist(1e6, 1e8);

double numOps = 1'000'000.0;
myInt64 cycles;
myInt64 start;

double a;
double b;
double c;

double a0;  double a1;  double a2;  double a3;
double a4;  double a5;  double a6;  double a7;
double a8;  double a9;  double a10; double a11;

double b0;  double b1;  double b2;  double b3;
double b4;  double b5;  double b6;  double b7;
double b8;  double b9;  double b10; double b11;

double c0;  double c1;  double c2;  double c3;
double c4;  double c5;  double c6;  double c7;
double c8;  double c9;  double c10; double c11;

double a_val;

void initialize_microbenchmark_data (microbenchmark_mode_t mode) {
    switch (mode) {
        case FMA_LAT:
            a = dist(rng);
            b = dist(rng);
            c = dist(rng);
            break;
        case FMA_REC_TP:
            a0 = dist(rng);  a1 = dist(rng);  a2 = dist(rng);  a3 = dist(rng);
            a4 = dist(rng);  a5 = dist(rng);  a6 = dist(rng);  a7 = dist(rng);
            a8 = dist(rng);  a9 = dist(rng);  a10 = dist(rng); a11 = dist(rng);
            
            b0 = dist(rng);  b1 = dist(rng);  b2 = dist(rng);  b3 = dist(rng);
            b4 = dist(rng);  b5 = dist(rng);  b6 = dist(rng);  b7 = dist(rng);
            b8 = dist(rng);  b9 = dist(rng);  b10 = dist(rng); b11 = dist(rng);
            
            c0 = dist(rng);  c1 = dist(rng);  c2 = dist(rng);  c3 = dist(rng);
            c4 = dist(rng);  c5 = dist(rng);  c6 = dist(rng);  c7 = dist(rng);
            c8 = dist(rng);  c9 = dist(rng);  c10 = dist(rng); c11 = dist(rng);
            break;
        case SQT_LAT:
            a = dist(rng);  
            break;
        case SQT_REC_TP:
            a0 = dist(rng);  a1 = dist(rng);  a2 = dist(rng);  a3 = dist(rng);
            a4 = dist(rng);  a5 = dist(rng);  a6 = dist(rng);  a7 = dist(rng);
            break;
        case SQT_LAT_MIN:
            a = 0;
            break;
        case SQT_REC_TP_MIN:
            a0 = 0;
            a1 = 0;
            a2 = 0;
            a3 = 0;
            a4 = 0;
            a5 = 0;
            a6 = 0;
            a7 = 0;
            break;
        case FOO_LAT:
           b = dist(rng);
           a = dist(rng);
            break;
        case FOO_REC_TP:
        
            a0 = dist(rng);  a1 = dist(rng);  a2 = dist(rng);  a3 = dist(rng);
            a4 = dist(rng);  a5 = dist(rng);  a6 = dist(rng);  a7 = dist(rng);
            a8 = dist(rng);  a9 = dist(rng);  a10 = dist(rng); a11 = dist(rng);
            
            b0 = dist(rng);  b1 = dist(rng);  b2 = dist(rng);  b3 = dist(rng);
            b4 = dist(rng);  b5 = dist(rng);  b6 = dist(rng);  b7 = dist(rng);
            b8 = dist(rng);  b9 = dist(rng);  b10 = dist(rng); b11 = dist(rng);
            break;
        case FOO_LAT_MIN:
            a = 1.0; b = 0;
            break;
        case FOO_REC_TP_MIN:
              a_val = 1.0;
              a0 = a_val;  a1 = a_val;  a2 = a_val;  a3 = a_val;
              a4 = a_val;  a5 = a_val;  a6 = a_val;  a7 = a_val;
              a8 = a_val;  a9 = a_val;  a10 = a_val; a11 = a_val;
              
              b0 = 0;  b1 = 0;  b2 = 0;  b3 = 0;
              b4 = 0;  b5 = 0;  b6 = 0;  b7 = 0;
              b8 = 0;  b9 = 0;  b10 = 0; b11 = 0;
            break;
        default: break;
    }
}

double microbenchmark_get_fma_latency() {
    
    // Warm-up
    for (int i = 0; i < numOps; ++i) {
        a = a + b * c;
    }
    
    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
        a = a + b * c;
    }
    cycles = stop_tsc(start);
    
    // assembly guard so that the compiler does not optimize the previous operations on a, inspired by AI tools
    asm volatile("" : "+r"(a));
    return cycles / numOps;
}


double microbenchmark_get_fma_rec_tp() {

    //warmup
    for (int i = 0; i < numOps; ++i) {
        a0 = a0 + b0 * c0;
        a1  = a1  + b1  * c1;
        a2  = a2  + b2  * c2;
        a3  = a3  + b3  * c3;
        a4  = a4  + b4  * c4;
        a5  = a5  + b5  * c5;
        a6  = a6  + b6  * c6;
        a7  = a7  + b7  * c7;
        a8  = a8  + b8  * c8;
        a9  = a9  + b9  * c9;
        a10 = a10 + b10 * c10;
        a11 = a11 + b11 * c11;
    }

    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
        a0  = a0  + b0  * c0;
        a1  = a1  + b1  * c1;
        a2  = a2  + b2  * c2;
        a3  = a3  + b3  * c3;
        a4  = a4  + b4  * c4;
        a5  = a5  + b5  * c5;
        a6  = a6  + b6  * c6;
        a7  = a7  + b7  * c7;
        a8  = a8  + b8  * c8;
        a9  = a9  + b9  * c9;
        a10 = a10 + b10 * c10;
        a11 = a11 + b11 * c11;
    }
    cycles = stop_tsc(start);

    asm volatile("" 
        : "+r"(a0), "+r"(a1), "+r"(a2), "+r"(a3), "+r"(a4),
          "+r"(a5), "+r"(a6), "+r"(a7), "+r"(a8), "+r"(a9),
          "+r"(a10), "+r"(a11));
    return cycles / (12 * numOps);
}

double microbenchmark_get_sqrt_latency() {
    double scale = 1000; // used to keep the floats in the non-trivial range of values
    int mult_latency_contribution = 4; // from the Intel specifications
    for (int i = 0; i < numOps; ++i) {
        a = sqrt(a);
        a *= scale;
    }
    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
        a = sqrt(a);
        a *= scale;
    }
    cycles = stop_tsc(start);
    // printf("Cycles = %d\n", cycles);
    asm volatile("" : "+r"(a));
    return cycles / numOps - mult_latency_contribution;
}

double microbenchmark_get_sqrt_rec_tp() {
    double scale = 1000;
    
    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
        a0 = sqrt(a0);
        a1 = sqrt(a1);
        a2 = sqrt(a2);
        a3 = sqrt(a3);
        a4 = sqrt(a4);
        a5 = sqrt(a5);
        a6 = sqrt(a6);
        a7 = sqrt(a7);
        a0 *= scale;
        a1 *= scale;
        a2 *= scale;
        a3 *= scale;
        a4 *= scale;
        a5 *= scale;
        a6 *= scale;
        a7 *= scale;
    }

    cycles = stop_tsc(start);

    asm volatile("" 
        : "+r"(a0), "+r"(a1), "+r"(a2), "+r"(a3), "+r"(a4),
          "+r"(a5), "+r"(a6), "+r"(a7));
    return cycles / (8 * numOps);

}

double microbenchmark_get_foo_latency() {
    int min_latency_contribution = 4; // from the Intel specifications
    for (int i = 0; i < numOps; ++i) {
        a = foo(a, b);
        a = std::min(10e6, a); // as the value of a grows with the operations, we clamp it to the non-trivial range 
    }
    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
        a = foo(a, b);
        a = std::min(10e6, a);
    }
    cycles = stop_tsc(start);
    asm volatile("" : "+r"(a));
    return cycles / numOps - min_latency_contribution;
}

double microbenchmark_get_foo_rec_tp() {

    for (int i = 0; i < numOps; ++i) {
      a0  = std::min(1e7, foo(a0,  b0));
      a1  = std::min(1e7, foo(a1,  b1));
      a2  = std::min(1e7, foo(a2,  b2));
      a3  = std::min(1e7, foo(a3,  b3));
      a4  = std::min(1e7, foo(a4,  b4));
      a5  = std::min(1e7, foo(a5,  b5));
      a6  = std::min(1e7, foo(a6,  b6));
      a7  = std::min(1e7, foo(a7,  b7));
      a8  = std::min(1e7, foo(a8,  b8));
      a9  = std::min(1e7, foo(a9,  b9));
      a10 = std::min(1e7, foo(a10, b10));
      a11 = std::min(1e7, foo(a11, b11));
    }

    start = start_tsc();
    for (int i = 0; i < numOps; ++i) {
      a0  = std::min(1e7, foo(a0,  b0));
      a1  = std::min(1e7, foo(a1,  b1));
      a2  = std::min(1e7, foo(a2,  b2));
      a3  = std::min(1e7, foo(a3,  b3));
      a4  = std::min(1e7, foo(a4,  b4));
      a5  = std::min(1e7, foo(a5,  b5));
      a6  = std::min(1e7, foo(a6,  b6));
      a7  = std::min(1e7, foo(a7,  b7));
      a8  = std::min(1e7, foo(a8,  b8));
      a9  = std::min(1e7, foo(a9,  b9));
      a10 = std::min(1e7, foo(a10, b10));
      a11 = std::min(1e7, foo(a11, b11));
    }



    cycles = stop_tsc(start);

    asm volatile("" 
        : "+r"(a0), "+r"(a1), "+r"(a2), "+r"(a3), "+r"(a4),
          "+r"(a5), "+r"(a6), "+r"(a7), "+r"(a8), "+r"(a9),
          "+r"(a10), "+r"(a11));
    return cycles / (12 * numOps);
}