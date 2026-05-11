#pragma once
#include <cmath>

typedef struct {
    float x, y;
    double mass;
    double force;
    double energy;
} Particle;

double compute_distance(Particle p0, Particle p1);
double compute_interaction(Particle p0, Particle p1);