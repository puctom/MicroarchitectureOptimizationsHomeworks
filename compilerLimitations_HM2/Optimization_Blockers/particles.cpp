#include "particles.h"
#include "utils.h"

double compute_distance(Particle p0, Particle p1){
  double dx = p0.x - p1.x;
  double dy = p0.y - p1.y;
  return sqrt(std::pow(dx, 2.0) + std::pow(dy, 2.0));
}

double compute_interaction(Particle p0, Particle p1){
  double p0_mass_log = std::log(p0.mass);
  double p1_mass_log = std::log(p1.mass);
  double dist = compute_distance(p0, p1);
  return p0_mass_log * p1_mass_log * std::log(dist);
}