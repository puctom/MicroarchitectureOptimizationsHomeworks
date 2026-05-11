#include "common.h"
#include <iostream>
#include <vector>

void slow_performance1(Particle* p, int n) {
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i == j) {
        continue; 
      }
      double dist = compute_distance(p[i], p[j]);
      double dist_sq = dist * dist;
      if (dist > 0.01) {
        double interaction_energy = compute_interaction(p[i], p[j]);
        double force_mag;
        if ((i+j)%2 == 0) {
          force_mag = (p[i].mass * p[j].mass) / (dist_sq * dist_sq);
        } else {
          force_mag = -(p[i].mass * p[j].mass) / dist;
        }
        force_mag = -force_mag; 
      
        p[i].energy += interaction_energy;
        p[i].force += force_mag;
      }
    }
  }
}


void functionsInlined(Particle* p, int n) {
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i == j) {
        continue; 
      }
      int dx = p[i].x - p[j].x;
      int dy = p[i].y - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      double dist = sqrt(dist_sq);
      if (dist > 0.01) {
        double interaction_energy = std::log(p[i].mass) * std::log(p[j].mass) * 0.5 * std::log(dist_sq);
        double force_mag;
        if ((i+j)%2 == 0) {
          force_mag = (p[i].mass * p[j].mass) / (dist_sq * dist_sq);
        } else {
          force_mag = -(p[i].mass * p[j].mass) / dist;
        }
        force_mag = -force_mag; 
      
        p[i].energy += interaction_energy;
        p[i].force += force_mag;
      }
    }
  }
}



void symmetrySimplification(Particle* p, int n) {
  for (int i = 0; i < n; i++) {
    for (int j = i + 1; j < n; j++) {
      int dx = p[i].x - p[j].x;
      int dy = p[i].y - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      double dist = sqrt(dist_sq);
      if (dist > 0.01) {
        double interaction_energy = std::log(p[i].mass) * std::log(p[j].mass) * 0.5 * std::log(dist_sq);
        double force_mag;
        if ((i+j)%2 == 0) {
          force_mag = (p[i].mass * p[j].mass) / (dist_sq * dist_sq);
        } else {
          force_mag = -(p[i].mass * p[j].mass) / dist;
        }
        force_mag = -force_mag; 
      
        p[i].energy += interaction_energy;
        p[i].force += force_mag;
        p[j].energy += interaction_energy;
        p[j].force += force_mag;
      }
    }
  }
}


void scalarReplacementOuterLoop(Particle* p, int n) {
  for (int i = 0; i < n; i++) {
    
    double energyI = 0;
    double forceI = 0;
    double pim0 = p[i].mass;
    int pix0 = p[i].x;
    int piy0 = p[i].y;
    for (int j = i + 1; j < n; j++) {
      int dx = pix0 - p[j].x;
      int dy = piy0 - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      double dist = sqrt(dist_sq);
      if (dist > 0.01) {
        double interaction_energy = std::log(pim0) * std::log(p[j].mass) * 0.5 * std::log(dist_sq);
        double force_mag;
        if ((i+j)%2 == 0) {
          force_mag = (pim0 * p[j].mass) / (dist_sq * dist_sq);
        } else {
          force_mag = -(pim0 * p[j].mass) / dist;
        }
        force_mag = -force_mag; 
      
        p[j].energy += interaction_energy;
        p[j].force += force_mag;
        energyI += interaction_energy;
        forceI += force_mag;
      }
    }
    p[i].energy += energyI;
    p[i].force += forceI;
  }
}


void precomputationsStraightforward(Particle* p, int n) {
  
  double logMass[100];
  for (int i = 0; i < n; i++) {
    logMass[i] = std::log(p[i].mass);
  }
  
  std::vector<double> sqDistLog(801, -1);
  double inv[1601];
  sqDistLog[0] = 0;
  inv[0] = 0;
  inv[800] = 0;
  
  for(int i=1;i<=800; i++) {
    inv[i] = -1.0 / (i * i);
    inv[800 + i] = 1.0 / sqrt(i);
  }
  
  for (int i = 0; i < n; i++) {
    double energyI = 0;
    double forceI = 0;
    double pim0 = p[i].mass;
    int pix0 = p[i].x;
    int piy0 = p[i].y;
    for (int j = i + 1; j < n; j++) {
      int dx = pix0 - p[j].x;
      int dy = piy0 - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      double dist = sqrt(dist_sq);
      if (dist > 0.01) {
        double interaction_energy = logMass[i] * logMass[j] * 0.5;
        double sqDLog = sqDistLog[dist_sq];
        if(sqDistLog[dist_sq] == -1) {
          sqDLog = sqDistLog[dist_sq] = std::log(dist_sq);
        }
        interaction_energy *= sqDLog;
        
        double force_mag = p[i].mass * p[j].mass;
        if ((i+j)%2 == 0) {
          force_mag *= inv[dist_sq];
        } else {
          force_mag *= inv[800 + dist_sq];
        }
      
        p[j].energy += interaction_energy;
        p[j].force += force_mag;
        energyI += interaction_energy;
        forceI += force_mag;
      }
    }
    p[i].energy += energyI;
    p[i].force += forceI;
  }
}


void branchlessApproach(Particle* p, int n) {
  
  double logMass[100];
  for (int i = 0; i < n; i++) {
    logMass[i] = std::log(p[i].mass);
  }
  
  std::vector<double> sqDistLog(801, -1);
  double inv[1601];
  sqDistLog[0] = 0;
  inv[0] = 0;
  inv[800] = 0;
  
  for(int i=1;i<=800; i++) {
    inv[i] = -1.0 / (i * i);
    inv[800 + i] = 1.0 / sqrt(i);
  }
  
  for (int i = 0; i < n; i++) {
    double energyI = 0;
    double forceI = 0;
    double pim0 = p[i].mass;
    int pix0 = p[i].x;
    int piy0 = p[i].y;
    for (int j = i + 1; j < n; j++) {
      int dx = pix0 - p[j].x;
      int dy = piy0 - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      
      double interaction_energy = logMass[i] * logMass[j] * 0.5;
      double sqDLog = sqDistLog[dist_sq];
      if(sqDistLog[dist_sq] == -1) {
        sqDLog = sqDistLog[dist_sq] = std::log(dist_sq);
      }
      interaction_energy *= sqDLog;
      
      double force_mag = p[i].mass * p[j].mass;
      force_mag *= inv[800 * ((i+j) & 1) + dist_sq];
    
      p[j].energy += interaction_energy;
      p[j].force += force_mag;
      energyI += interaction_energy;
      forceI += force_mag;
      
    }
    p[i].energy += energyI;
    p[i].force += forceI;
  }
}


struct PrecomputeTable{
  double sqDistLog[801];
  double inv[1601];
  
  constexpr PrecomputeTable() : sqDistLog{}, inv{} {
    inv[0]  = 0;
    inv[800] = 0;
    sqDistLog[0] = 0;
    for(int i=0;i<=20; i++) {
      for(int j=1;j<=20;j++) {
        int iijj = i*i + j*j;
        inv[iijj] = -1.0 / (iijj * iijj);
        inv[800 + iijj] = 1.0 / sqrt(iijj);
        sqDistLog[iijj] = std::log(iijj);
      }
    }
  }
};


constexpr PrecomputeTable table{};

void compileTimePrecomputation(Particle* p, int n) {
  
  double logMass[100];
  for (int i = 0; i < n; i++) {
    logMass[i] = std::log(p[i].mass);
  }
  
  for (int i = 0; i < n; i++) {
    double energyI = 0;
    double forceI = 0;
    double pim0 = p[i].mass;
    int pix0 = p[i].x;
    int piy0 = p[i].y;
    for (int j = i + 1; j < n; j++) {
      int dx = pix0 - p[j].x;
      int dy = piy0 - p[j].y;
      int dist_sq = dx * dx + dy * dy;
      
      double interaction_energy = logMass[i] * logMass[j] * 0.5;
      double sqDLog = table.sqDistLog[dist_sq];
      interaction_energy *= sqDLog;
      
      double force_mag = p[i].mass * p[j].mass;
      force_mag *= table.inv[800 * ((i+j) & 1) + dist_sq];
    
      p[j].energy += interaction_energy;
      p[j].force += force_mag;
      energyI += interaction_energy;
      forceI += force_mag;
      
    }
    p[i].energy += energyI;
    p[i].force += forceI;
  }
}

void loopUnrolledWithAccumulators(Particle* p, int n) {
  
  double logMass[100];
  for (int i = 0; i < n; i++) {
    logMass[i] = std::log(p[i].mass);
  }
  
  for (int i = 0; i < n - 1; i+=2) {
    double ei0 = 0;
    double fi0 = 0;
    double ei1 = 0;
    double fi1 = 0;
    int pix0 = p[i].x;
    int piy0 = p[i].y;
    int pix1 = p[i + 1].x;
    int piy1 = p[i + 1].y;
    double pim0 = p[i].mass;
    double pim1 = p[i + 1].mass;
    double logm0 =  logMass[i];
    double logm1 =  logMass[i + 1];
    
    
    
    for (int j = i + 1; j < n - 1; j+=2) {
      double sqDLog0, sqDLog1, sqDLog2, sqDLog3;
      int dx = pix0 - p[j].x;
      int dy = piy0 - p[j].y;
      int dist_sq0 = dx * dx + dy * dy;
      
      
      dx = pix0 - p[j + 1].x;
      dy = piy0 - p[j + 1].y;
      int dist_sq1 = dx * dx + dy * dy;
      sqDLog0 = table.sqDistLog[dist_sq0];
      sqDLog1 = table.sqDistLog[dist_sq1];
      
      dx = pix1 - p[j].x;
      dy = piy1 - p[j].y;
      int dist_sq2 = dx * dx + dy * dy;
      
      
      dx = pix1 - p[j + 1].x;
      dy = piy1 - p[j + 1].y;
      int dist_sq3 = dx * dx + dy * dy;
      sqDLog2 = table.sqDistLog[dist_sq2];
      sqDLog3 = table.sqDistLog[dist_sq3];
      double interaction_energy0, interaction_energy1, interaction_energy2 = 0, interaction_energy3;
      double force_mag0, force_mag1, force_mag2 = 0, force_mag3;
      
      interaction_energy0 = logm0 * logMass[j] * 0.5;
      interaction_energy0 *= sqDLog0;
      
      force_mag0 = pim0 * p[j].mass;
      force_mag0 *= table.inv[800 * ((i+j) & 1) + dist_sq0];
      
            
      interaction_energy1 = logm0 * logMass[j + 1] * 0.5;
      interaction_energy1 *= sqDLog1;
      
      force_mag1 = pim0 * p[j + 1].mass;
      force_mag1 *= table.inv[800 * ((i+j + 1) & 1) + dist_sq1];
      
            
      if(i + 1 != j) {
        interaction_energy2 = logm1 * logMass[j] * 0.5;
        interaction_energy2 *= sqDLog2;
        
        force_mag2 = pim1 * p[j].mass;
        force_mag2 *= table.inv[800 * ((i+ 1+j ) & 1) + dist_sq2];
      } 
      
                  
            
      interaction_energy3 = logm1 * logMass[j+ 1] * 0.5;
      interaction_energy3 *= sqDLog3;
      
      force_mag3 = pim1 * p[j + 1].mass;
      force_mag3 *= table.inv[800 * ((i+j ) & 1) + dist_sq3];
      
      ei0 += interaction_energy0 + interaction_energy1;
      ei1 += interaction_energy2 + interaction_energy3;
      fi0 += force_mag0 + force_mag1;
      fi1 += force_mag2 + force_mag3;
      
      p[j].energy += interaction_energy0 + interaction_energy2;
      p[j + 1].energy += interaction_energy1 + interaction_energy3;
      p[j].force += force_mag0 + force_mag2;
      p[j + 1].force += force_mag1 + force_mag3;
    }
    p[i].energy += ei0;
    p[i + 1].energy += ei1;
    p[i].force += fi0;
    p[i + 1].force += fi1;
  }
  
    // last column 
  if(n%2 == 0) {
    int j = n - 1;
      for (int i = 0; i < j; i++) {
        int dx = p[i].x - p[j].x;
        int dy = p[i].y - p[j].y;
        int dist_sq = dx * dx + dy * dy;
        double interaction_energy = logMass[i] * logMass[j] * 0.5;
        double sqDLog = table.sqDistLog[dist_sq];
        interaction_energy *= sqDLog;
        
        double force_mag = p[i].mass * p[j].mass;
        force_mag *= table.inv[800 * ((i+ j ) & 1) + dist_sq];
        
        p[i].energy += interaction_energy;
        p[i].force += force_mag;
        p[j].energy += interaction_energy;
        p[j].force += force_mag;
      }
  }
  
}


void maxperformance(Particle* p, int n) {
  loopUnrolledWithAccumulators(p, n);
}

/*
* Called by the driver to register your functions
* Use add_function(func, description) to add your own functions
*/
void register_functions() {
  add_function(&slow_performance1, "slow_performance1");
  add_function(&functionsInlined, "functionsInlined");
  add_function(&symmetrySimplification, "symmetrySimplification");
  add_function(&scalarReplacementOuterLoop, "scalarReplacementOuterLoop"); 
  add_function(&precomputationsStraightforward, "precomputationsStraightforward");
  add_function(&branchlessApproach, "branchlessApproach");
  add_function(&compileTimePrecomputation, "compileTimePrecomputation");
  add_function(&loopUnrolledWithAccumulators, "loopUnrolledWithAccumulators");
  
  add_function(&maxperformance, "maxperformance");
}