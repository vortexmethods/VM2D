#pragma once

#ifdef USE_CUDA
#include <cuda_runtime.h>

#include "neighbors.h"

namespace nbr {

class NeighborSearchGPU {
 public:
  explicit NeighborSearchGPU(const Domain& d, cudaStream_t stream = 0);
  ~NeighborSearchGPU();
  NeighborSearchGPU(const NeighborSearchGPU&) = delete;
  NeighborSearchGPU& operator=(const NeighborSearchGPU&) = delete;

  void setDomain(const Domain& d);
  void setWalls(const std::vector<std::vector<Vec2>>& polylines);  // host-данные, копируются на GPU
  // dParticles - device-массив. Результат - device-указатели.
  // StartCount/CSR/ELL синхронизируют поток (нужен размер результата); Density - асинхронно.
  NeighborView run(const Particle* dParticles, const double* epsast, double epsMultiplier, uint32_t n, const Params& p);

 private:
  struct Impl;
  Impl* impl_;
};

}  // namespace nbr

#endif