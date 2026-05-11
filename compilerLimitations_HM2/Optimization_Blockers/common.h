#pragma once

#include <string>
#include "particles.h"

const int N = 100;

typedef void(*comp_func)(Particle* p, int n);
void add_function(comp_func f, std::string name);
void kernel_base(Particle* p, int n);