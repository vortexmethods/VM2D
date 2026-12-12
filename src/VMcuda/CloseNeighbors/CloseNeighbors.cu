// GPU-реализация (CUDA + CUB). sm_70 ... sm_90.
#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_scan.cuh>

#include <algorithm>
#include <stdexcept>
#include <string>

#include "CloseNeighbors.cuh"

#define NB_CUDA(call)                                                                       \
  do {                                                                                      \
    const cudaError_t e_ = (call);                                                          \
    if (e_ != cudaSuccess)                                                                  \
      throw std::runtime_error(std::string("CUDA error: ") + cudaGetErrorString(e_) +       \
                               " in " #call);                                               \
  } while (0)

namespace nbr {
namespace detail {

constexpr int kQThreads = 128;  // 4 варпа в блоке, варп = лист из 32 запросов
constexpr int kWarps = kQThreads / 32;
constexpr int kCandCap = 256;  // листьев-кандидатов в shared на варп (при переполнении - порциями)
constexpr int kWallCap = 64;   // отрезков стенки в shared на варп (при переполнении - из global)
constexpr unsigned kFull = 0xffffffffu;

enum GpuMode : int { M_SC = 0, M_CSR_COUNT = 1, M_CSR_WRITE = 2, M_ELL = 3, M_DENS = 4 };

template <class T>
struct DBuf {
  T* p = nullptr;
  size_t cap = 0;
  DBuf() = default;
  DBuf(const DBuf&) = delete;
  DBuf& operator=(const DBuf&) = delete;
  ~DBuf() {
    if (p) cudaFree(p);
  }
  T* reserve(size_t n) {
    if (n == 0) n = 1;
    if (n > cap) {
      const size_t c = std::max(n, cap + cap / 2);
      if (p) NB_CUDA(cudaFree(p));
      p = nullptr;
      cap = 0;
      NB_CUDA(cudaMalloc(&p, c * sizeof(T)));
      cap = c;
    }
    return p;
  }
};

struct QArgs {
  const float4* pts;  // отсортированные (x, y, r, g)
  const uint32_t* sidx;
  const float4* box;  // (minx, miny, maxx, maxy) узлов
  const float* rmx;   // r_max узлов
  uint32_t n, L, P;
  const float4* walls;
  uint32_t nWalls;
  uint32_t* start;
  uint32_t* count;
  const uint32_t* offsets;
  uint32_t* idx;
  unsigned long long* poolCounter;
  unsigned long long poolCap;
  uint32_t ellK;
  uint32_t* ellStat;
  float* i1;
  float2* i2;
};

}  // namespace detail

using namespace detail;

namespace {

__device__ __forceinline__ float4 emptyBox4() { return make_float4(kBig, kBig, -kBig, -kBig); }

__global__ void kPrepare(const Particle* __restrict__ in,  
                         uint32_t n, double ox, double oy, double ms,
                         uint32_t* __restrict__ keys, uint32_t* __restrict__ vals) 
{
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const double2 xy = reinterpret_cast<const double2*>(in)[2 * (size_t)i];
  const double qx = fmin(fmax((xy.x - ox) * ms, 0.0), 65535.0);
  const double qy = fmin(fmax((xy.y - oy) * ms, 0.0), 65535.0);
  keys[i] = morton2((uint32_t)qx, (uint32_t)qy);
  vals[i] = i;
}

__global__ void kGather(const Particle* __restrict__ in, const double* __restrict__ epsast, const double epsMultiplier,
                        const uint32_t* __restrict__ order, uint32_t n,
                        double ox, double oy, float4* __restrict__ pts, uint32_t* __restrict__ sidx) 
{
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const uint32_t o = order[i];
  const double2* d = reinterpret_cast<const double2*>(in) + 2 * (size_t)o;
  const double2 a = d[0];  // x, y
  const double b = d[1].x;  // g
  const double c = epsMultiplier * epsast[o];

  pts[i] = make_float4((float)(a.x - ox), (float)(a.y - oy), (float)c, (float)b);
  sidx[i] = o;
}

// Варп на лист: бокс листа редукцией, затем подъём к корню (второй пришедший объединяет детей).
__global__ void kBuildTree(const float4* __restrict__ pts, uint32_t n, uint32_t L, uint32_t P,
                           float4* box, float* rmx, uint32_t* flags) {
  const uint32_t gt = blockIdx.x * blockDim.x + threadIdx.x;
  const uint32_t l = gt >> 5, lane = gt & 31u;
  if (l >= P) return;  // однородно по варпу
  float4 b = emptyBox4();
  float rm = 0.0f;
  const uint32_t k = l * kLeaf + lane;
  if (l < L && k < n) {
    const float4 p = pts[k];
    b = make_float4(p.x, p.y, p.x, p.y);
    rm = p.z;
  }
  for (int o = 16; o > 0; o >>= 1) {
    b.x = fminf(b.x, __shfl_xor_sync(kFull, b.x, o));
    b.y = fminf(b.y, __shfl_xor_sync(kFull, b.y, o));
    b.z = fmaxf(b.z, __shfl_xor_sync(kFull, b.z, o));
    b.w = fmaxf(b.w, __shfl_xor_sync(kFull, b.w, o));
    rm = fmaxf(rm, __shfl_xor_sync(kFull, rm, o));
  }
  if (lane != 0) return;

  uint32_t node = P + l;
  box[node] = b;
  rmx[node] = rm;
  while (node > 1) {
    __threadfence();
    const uint32_t parent = node >> 1;
    if (atomicAdd(&flags[parent], 1u) == 0u) return;
    const uint32_t sib = node ^ 1u;
    const float4 sb = __ldcg(&box[sib]);
    const float sr = __ldcg(&rmx[sib]);
    b = make_float4(fminf(b.x, sb.x), fminf(b.y, sb.y), fmaxf(b.z, sb.z), fmaxf(b.w, sb.w));
    rm = fmaxf(rm, sr);
    box[parent] = b;
    rmx[parent] = rm;
    node = parent;
  }
}

__global__ void kKnn(const float4* __restrict__ pts, uint32_t n, uint32_t L, uint32_t P,
                     const float4* __restrict__ box, float coef, float* __restrict__ newR) {
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const float4 q = pts[i];
  float b0 = kHuge, b1 = kHuge, b2 = kHuge;

  auto scanLeaf = [&](uint32_t l) {
    const uint32_t s = l * kLeaf, e = min(n, s + kLeaf);
    for (uint32_t k = s; k < e; ++k) {
      if (k == i) continue;
      const float4 p = pts[k];
      const float dx = p.x - q.x, dy = p.y - q.y;
      knnInsert3(dx * dx + dy * dy, b0, b1, b2);
    }
  };

  const uint32_t own = i / kLeaf;
  scanLeaf(own);

  uint32_t sn[32];
  float sd[32];
  int sp = 0;
  uint32_t node = 1;
  for (;;) {
    if (node >= P) {
      const uint32_t l = node - P;
      if (l != own && l < L) scanLeaf(l);
    } else {
      uint32_t c0 = 2 * node, c1 = c0 + 1;
      const float4 x0 = box[c0], x1 = box[c1];
      float d0 = pointBoxDist2(q.x, q.y, x0.x, x0.y, x0.z, x0.w);
      float d1 = pointBoxDist2(q.x, q.y, x1.x, x1.y, x1.z, x1.w);
      if (d1 < d0) {
        const uint32_t tc = c0; c0 = c1; c1 = tc;
        const float td = d0; d0 = d1; d1 = td;
      }
      if (d1 < b2) {
        sn[sp] = c1;
        sd[sp] = d1;
        ++sp;
      }
      if (d0 < b2) {
        node = c0;
        continue;
      }
    }
    bool found = false;
    while (sp > 0) {
      --sp;
      if (sd[sp] < b2) {
        node = sn[sp];
        found = true;
        break;
      }
    }
    if (!found) break;
  }
  newR[i] = knnRadius3(b0, b1, b2, coef, q.z);
}

__global__ void kApplyR(float4* pts, const uint32_t* __restrict__ sidx, const float* __restrict__ nr,
                        uint32_t n, double* rOut, size_t stride) {
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const float r = nr[i];
  pts[i].z = r;
  if (rOut) rOut[(size_t)sidx[i] * stride] = (double)r;
}

// Основное ядро: варп обрабатывает лист из 32 запросов.
template <Criterion C, int M, bool WALL>
__global__ void __launch_bounds__(kQThreads) kQuery(const QArgs a) {
  __shared__ uint32_t sCand[kWarps][kCandCap];
  __shared__ float4 sP[kWarps][32];
  [[maybe_unused]] __shared__ uint32_t sI[kWarps][32];
  __shared__ float4 sW[kWarps][WALL ? kWallCap : 1];

  const int w = threadIdx.x >> 5;
  const int lane = threadIdx.x & 31;
  const uint32_t leaf = blockIdx.x * kWarps + w;
  if (leaf >= a.L) return;  // однородно по варпу

  const uint32_t qi = leaf * kLeaf + lane;
  const bool valid = qi < a.n;
  const float4 q = valid ? a.pts[qi] : make_float4(0.f, 0.f, 0.f, 0.f);
  const uint32_t qo = valid ? a.sidx[qi] : 0u;
  [[maybe_unused]] const float ri2 = q.z * q.z;
  const float4 gb = a.box[a.P + leaf];
  const float grm = a.rmx[a.P + leaf];
  [[maybe_unused]] const DensityKernel kern{};

  // Отрезки стенок рядом с листом -> shared
  int nw = 0;
  if constexpr (WALL) {
    const float reach = (C == Criterion::OwnRadius) ? grm : 0.5f * (grm + a.rmx[1]);
    const float ex0 = gb.x - reach, ey0 = gb.y - reach, ex1 = gb.z + reach, ey1 = gb.w + reach;
    for (uint32_t base = 0; base < a.nWalls; base += 32) {
      const uint32_t wi = base + lane;
      bool hit = false;
      float4 s = make_float4(0.f, 0.f, 0.f, 0.f);
      if (wi < a.nWalls) {
        s = a.walls[wi];
        hit = fminf(s.x, s.z) <= ex1 && fmaxf(s.x, s.z) >= ex0 &&
              fminf(s.y, s.w) <= ey1 && fmaxf(s.y, s.w) >= ey0;
      }
      const unsigned m = __ballot_sync(kFull, hit);
      const int pos = nw + __popc(m & ((1u << lane) - 1u));
      if (hit && pos < kWallCap) sW[w][pos] = s;
      nw += __popc(m);
    }
    __syncwarp();
  }

  [[maybe_unused]] auto blocked = [&](float px, float py, float tx, float ty) -> bool {
    if (nw <= kWallCap) {
      for (int k = 0; k < nw; ++k) {
        const float4 s = sW[w][k];
        if (segmentsCross(px, py, tx, ty, s.x, s.y, s.z, s.w)) return true;
      }
    } else {
      for (uint32_t k = 0; k < a.nWalls; ++k) {
        const float4 s = a.walls[k];
        if (segmentsCross(px, py, tx, ty, s.x, s.y, s.z, s.w)) return true;
      }
    }
    return false;
  };

  [[maybe_unused]] uint32_t cnt = 0, outPos = 0;
  [[maybe_unused]] float i1 = 0.0f;
  [[maybe_unused]] float2 i2 = { 0.0f, 0.0f };

  // Обработка списка листов-кандидатов: каждый кандидат -> shared, 32 проверки на поток.
  auto process = [&](int nc, bool write) {
    __syncwarp();
    for (int c = 0; c < nc; ++c) {
      const uint32_t s = sCand[w][c] * kLeaf;
      const uint32_t m = min(kLeaf, a.n - s);
      if ((uint32_t)lane < m) {
        sP[w][lane] = a.pts[s + lane];
        if ((M == M_SC || M == M_CSR_WRITE || M == M_ELL) && write) sI[w][lane] = a.sidx[s + lane];
      }
      __syncwarp();
      if (valid) {
        for (uint32_t k = 0; k < m; ++k) {
          const float4 p = sP[w][k];
          const float dx = p.x - q.x, dy = p.y - q.y;
          const float d2 = fmaf(dx, dx, dy * dy);
          bool h;
          if constexpr (C == Criterion::OwnRadius) {
            h = d2 < ri2;
          } else {
            const float t = q.z + p.z;
            h = 4.0f * d2 < t * t;
          }
          if constexpr (WALL) {
            if (h) h = !blocked(q.x, q.y, p.x, p.y);
          }
          if (h) {
            if constexpr (M == M_DENS) {
              //rho += p.w * kern(d2, q.z, p.z);
                float3 res = kern(dx, dy, q.z, p.z, p.w);
                i1 += res.x;
                i2.x += res.y;
                i2.y += res.z;
            } else if constexpr (M == M_ELL) {
              if (cnt < a.ellK) a.idx[(size_t)qo * a.ellK + cnt] = sI[w][k];
              ++cnt;
            } else {
              if (write) a.idx[outPos++] = sI[w][k];
              else ++cnt;
            }
          }
        }
      }
      __syncwarp();
    }
  };

  // Однородный по варпу обход дерева. Возвращает число кандидатов в shared
  // или -1, если список переполнялся (тогда для записи нужен повторный обход).
  auto traverse = [&](bool write) -> int {
    uint32_t stack[32];
    int sp = 0, nc = 0;
    bool ovf = false;
    uint32_t node = 1;
    for (;;) {
      const float4 nb = a.box[node];
      const float d2 = boxBoxDist2(gb.x, gb.y, gb.z, gb.w, nb.x, nb.y, nb.z, nb.w);
      bool pass;
      if constexpr (C == Criterion::OwnRadius) {
        pass = d2 < grm * grm;
      } else {
        const float s = 0.5f * (grm + a.rmx[node]);
        pass = d2 < s * s;
      }
      if (pass) {
        if (node < a.P) {
          stack[sp++] = 2 * node + 1;
          node = 2 * node;
          continue;
        }
        if (nc == kCandCap) {
          process(nc, write);
          nc = 0;
          ovf = true;
        }
        if (lane == 0) sCand[w][nc] = node - a.P;
        ++nc;
      }
      if (sp == 0) break;
      node = stack[--sp];
    }
    process(nc, write);
    return ovf ? -1 : nc;
  };

  if constexpr (M == M_SC) {
    const int nc = traverse(false);  // подсчёт
    uint32_t incl = cnt;
    for (int o = 1; o < 32; o <<= 1) {
      const uint32_t t = __shfl_up_sync(kFull, incl, o);
      if (lane >= o) incl += t;
    }
    const uint32_t tot = __shfl_sync(kFull, incl, 31);
    unsigned long long base = 0;
    if (lane == 0) base = atomicAdd(a.poolCounter, (unsigned long long)tot);
    base = __shfl_sync(kFull, base, 0);
    const bool fits = base + tot <= a.poolCap;
    if (fits && tot > 0) {
      outPos = (uint32_t)base + (incl - cnt);
      if (nc >= 0) process(nc, true);  // список кандидатов ещё в shared - без повторного обхода
      else traverse(true);
    }
    if (valid) {
      a.start[qo] = fits ? (uint32_t)(base + incl - cnt) : 0xFFFFFFFFu;
      a.count[qo] = cnt;
    }
  } else if constexpr (M == M_CSR_COUNT) {
    traverse(false);
    if (valid) a.count[qo] = cnt;
  } else if constexpr (M == M_CSR_WRITE) {
    outPos = valid ? a.offsets[qo] : 0u;
    traverse(true);
  } else if constexpr (M == M_ELL) {
    traverse(true);
    if (valid) a.count[qo] = cnt;
    uint32_t mx = valid ? cnt : 0u;
    for (int o = 16; o > 0; o >>= 1) mx = max(mx, __shfl_xor_sync(kFull, mx, o));
    if (lane == 0) atomicMax(a.ellStat, mx);
  } else {
    traverse(true);
    if (valid) {
        a.i1[qo] = i1;
        a.i2[qo] = i2;
    }
  }
}

template <int M>
void launchQuery(Criterion c, bool w, const QArgs& a, cudaStream_t st) {
  const uint32_t blocks = (a.L + kWarps - 1) / kWarps;
  if (c == Criterion::OwnRadius) {
    if (w) kQuery<Criterion::OwnRadius, M, true><<<blocks, kQThreads, 0, st>>>(a);
    else kQuery<Criterion::OwnRadius, M, false><<<blocks, kQThreads, 0, st>>>(a);
  } else {
    if (w) kQuery<Criterion::MeanRadius, M, true><<<blocks, kQThreads, 0, st>>>(a);
    else kQuery<Criterion::MeanRadius, M, false><<<blocks, kQThreads, 0, st>>>(a);
  }
  NB_CUDA(cudaGetLastError());
}

}  // namespace

struct NeighborSearchGPU::Impl {
  Domain dom{};
  cudaStream_t st = 0;
  std::vector<std::vector<Vec2>> polylines;

  DBuf<uint32_t> kA, kB, vA, vB, sidx, flags, start, count, offsets, pool, ctr32;
  DBuf<float4> pts, box, walls;
  DBuf<float> rmx, newR;
  DBuf<float> i1;
  DBuf<float2> i2;
  DBuf<unsigned long long> ctr64;
  DBuf<unsigned char> temp;

  uint32_t nWalls = 0, n = 0, L = 0, P = 0;
  unsigned long long* hp = nullptr;  // pinned
  unsigned long long poolEst = 0;

  Impl(const Domain& d, cudaStream_t s) : dom(d), st(s) {
    NB_CUDA(cudaMallocHost(&hp, 4 * sizeof(unsigned long long)));
    ctr64.reserve(1);
    ctr32.reserve(2);
  }
  ~Impl() {
    if (hp) cudaFreeHost(hp);
  }

  void uploadWalls() {
    const std::vector<float> s = wallSegments(polylines, dom);
    nWalls = (uint32_t)(s.size() / 4);
    if (nWalls) {
      walls.reserve(nWalls);
      NB_CUDA(cudaMemcpyAsync(walls.p, s.data(), s.size() * sizeof(float), cudaMemcpyHostToDevice, st));
      NB_CUDA(cudaStreamSynchronize(st));
    }
  }

  void buildTree() {
    NB_CUDA(cudaMemsetAsync(flags.p, 0, 2 * (size_t)P * sizeof(uint32_t), st));
    const uint64_t threads = (uint64_t)P * 32;
    kBuildTree<<<(unsigned)((threads + 255) / 256), 256, 0, st>>>(pts.p, n, L, P, box.p, rmx.p, flags.p);
    NB_CUDA(cudaGetLastError());
  }

  void build(const Particle* dp, const double* epsast, double epsMultiplier, uint32_t nn) {
    n = nn;
    L = (n + kLeaf - 1) / kLeaf;
    P = nextPow2(L);
    kA.reserve(n); kB.reserve(n); vA.reserve(n); vB.reserve(n);
    pts.reserve(n); sidx.reserve(n);
    box.reserve(2 * (size_t)P); rmx.reserve(2 * (size_t)P); flags.reserve(2 * (size_t)P);

    const double ox = dom.xmin, oy = dom.ymin;
    const double ext = std::max(dom.xmax - dom.xmin, dom.ymax - dom.ymin);
    const double ms = ext > 0.0 ? 65535.0 / ext : 0.0;
    const uint32_t blocks = (n + 255) / 256;

    kPrepare<<<blocks, 256, 0, st>>>(dp, n, ox, oy, ms, kA.p, vA.p);
    NB_CUDA(cudaGetLastError());

    cub::DoubleBuffer<uint32_t> dk(kA.p, kB.p), dv(vA.p, vB.p);
    size_t bytes = 0;
    NB_CUDA(cub::DeviceRadixSort::SortPairs(nullptr, bytes, dk, dv, (int)n, 0, 32, st));
    temp.reserve(bytes);
    NB_CUDA(cub::DeviceRadixSort::SortPairs(temp.p, bytes, dk, dv, (int)n, 0, 32, st));

    kGather<<<blocks, 256, 0, st>>>(dp, epsast, epsMultiplier, dv.Current(), n, ox, oy, pts.p, sidx.p);
    NB_CUDA(cudaGetLastError());
    buildTree();
  }

  void knn(float coef, double* rOut, size_t stride) {
    float* nr = newR.reserve(n);
    const uint32_t blocks = (n + 255) / 256;
    kKnn<<<blocks, 256, 0, st>>>(pts.p, n, L, P, box.p, coef, nr);
    kApplyR<<<blocks, 256, 0, st>>>(pts.p, sidx.p, nr, n, rOut, stride);
    NB_CUDA(cudaGetLastError());
    buildTree();  // обновить r_max
  }

  NeighborView run(const Particle* dp, const double* epsast, double epsMultiplier, uint32_t nn, const Params& prm) {
    NeighborView v;
    v.format = prm.output;
    v.n = nn;
    if (nn == 0) return v;

    build(dp, epsast, epsMultiplier, nn);
    //if (prm.computeRadiusKNN) knn((float)prm.knnCoef, prm.rOut, prm.rOutStride);

    const bool w = prm.useWalls && nWalls > 0;
    const Criterion c = prm.criterion;
    QArgs a{};
    a.pts = pts.p; a.sidx = sidx.p; a.box = box.p; a.rmx = rmx.p;
    a.n = n; a.L = L; a.P = P;
    a.walls = walls.p; a.nWalls = w ? nWalls : 0u;

    switch (prm.output) {
      case Output::StartCount: {
        a.start = start.reserve(n);
        a.count = count.reserve(n);
        if (poolEst == 0) poolEst = (unsigned long long)n * 128ull;
        unsigned long long total = 0;
        for (;;) {
          a.idx = pool.reserve(poolEst);
          a.poolCap = pool.cap;
          a.poolCounter = ctr64.p;
          NB_CUDA(cudaMemsetAsync(ctr64.p, 0, sizeof(unsigned long long), st));
          launchQuery<M_SC>(c, w, a, st);
          NB_CUDA(cudaMemcpyAsync(hp, ctr64.p, sizeof(unsigned long long), cudaMemcpyDeviceToHost, st));
          NB_CUDA(cudaStreamSynchronize(st));
          total = hp[0];
          if (total <= pool.cap) break;
          poolEst = total + total / 8;  // редкий случай: расширить пул и повторить
        }
        poolEst = total + total / 8;
        v.start = start.p;
        v.count = count.p;
        v.idx = pool.p;
        v.total = total;
        break;
      }
      case Output::CSR: {
        a.count = count.reserve((size_t)n + 1);
        offsets.reserve((size_t)n + 1);
        launchQuery<M_CSR_COUNT>(c, w, a, st);
        NB_CUDA(cudaMemsetAsync(count.p + n, 0, sizeof(uint32_t), st));
        size_t bytes = 0;
        NB_CUDA(cub::DeviceScan::ExclusiveSum(nullptr, bytes, count.p, offsets.p, (int)n + 1, st));
        temp.reserve(bytes);
        NB_CUDA(cub::DeviceScan::ExclusiveSum(temp.p, bytes, count.p, offsets.p, (int)n + 1, st));
        NB_CUDA(cudaMemcpyAsync(hp, offsets.p + n, sizeof(uint32_t), cudaMemcpyDeviceToHost, st));
        NB_CUDA(cudaStreamSynchronize(st));
        const uint32_t total = *reinterpret_cast<const uint32_t*>(hp);
        a.idx = pool.reserve(total);
        a.offsets = offsets.p;
        launchQuery<M_CSR_WRITE>(c, w, a, st);
        v.start = offsets.p;
        v.count = count.p;
        v.idx = pool.p;
        v.total = total;
        break;
      }
      case Output::ELL: {
        const uint32_t K = std::max(1u, prm.ellWidth);
        a.ellK = K;
        a.idx = pool.reserve((size_t)n * K);
        a.count = count.reserve(n);
        a.ellStat = ctr32.p;
        NB_CUDA(cudaMemsetAsync(ctr32.p, 0, sizeof(uint32_t), st));
        launchQuery<M_ELL>(c, w, a, st);
        NB_CUDA(cudaMemcpyAsync(hp, ctr32.p, sizeof(uint32_t), cudaMemcpyDeviceToHost, st));
        NB_CUDA(cudaStreamSynchronize(st));
        const uint32_t mx = *reinterpret_cast<const uint32_t*>(hp);
        v.count = count.p;
        v.idx = pool.p;
        v.total = (uint64_t)n * K;
        v.ellWidth = K;
        v.ellMaxCount = mx;
        v.ellOverflow = mx > K;
        break;
      }
      case Output::Density: {
        a.i1 = prm.densityOut ? (float*)prm.densityOut : i1.reserve(n);
        a.i2 = prm.densityOut ? (float2*)prm.densityOut : i2.reserve(n);
        launchQuery<M_DENS>(c, w, a, st);
        //cudaDeviceSynchronize();
        v.i1 = a.i1;
        v.i2 = a.i2;
        break;
      }
    }
    return v;
  }
};

NeighborSearchGPU::NeighborSearchGPU(const Domain& d, cudaStream_t s) : impl_(new Impl(d, s)) {}
NeighborSearchGPU::~NeighborSearchGPU() { delete impl_; }
void NeighborSearchGPU::setDomain(const Domain& d) {
  impl_->dom = d;
  impl_->uploadWalls();
}
void NeighborSearchGPU::setWalls(const std::vector<std::vector<Vec2>>& pl) {
  impl_->polylines = pl;
  impl_->uploadWalls();
}
NeighborView NeighborSearchGPU::run(const Particle* dp, const double* epsast, double epsMultiplier, uint32_t n, const Params& p) {
  return impl_->run(dp, epsast, epsMultiplier, n, p);
}

}  // namespace nbr