#ifndef MICROBENCHMARK_H
#define MICROBENCHMARK_H

typedef enum {
    FMA_LAT,
    FMA_REC_TP,
    SQT_LAT,
    SQT_REC_TP,
    SQT_LAT_MIN,
    SQT_REC_TP_MIN,
    FOO_LAT,
    FOO_REC_TP,
    FOO_LAT_MIN,
    FOO_REC_TP_MIN,
    
    /* Limits */
    START_TEST = FMA_LAT,
    END_TEST = FOO_REC_TP_MIN,
} microbenchmark_mode_t;


void    initialize_microbenchmark_data(microbenchmark_mode_t mode);
double  microbenchmark_get_fma_latency ();
double  microbenchmark_get_fma_rec_tp  ();
double  microbenchmark_get_sqrt_latency();
double  microbenchmark_get_sqrt_rec_tp ();
double  microbenchmark_get_foo_latency ();
double  microbenchmark_get_foo_rec_tp  ();


#endif /* MICROBENCHMARK_H */
