#pragma once
#include <string>
#include <cmath>

typedef void(*comp_func)(double* x, double* y, int n);
void add_function(comp_func f, std::string name);