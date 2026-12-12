#pragma once
// Поиск соседей частиц на плоскости с индивидуальным радиусом r_i.
// Общие типы, параметры, host/device-функции и CPU-интерфейс.
// GPU-интерфейс: neighbors_gpu.h

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__CUDACC__)
#define NB_HD __host__ __device__ __forceinline__
#else
#define NB_HD inline
#endif

namespace nbr {

// Двоично совместима с double4 = (x, y, g, r).
struct alignas(16) Particle {
  double x, y, g, r;
};

struct Vec2 {
  double x, y;
};

// Расчётная область. Частицы вне неё обрабатываются корректно
// (координаты для Morton-кода зажимаются в область).
struct Domain {
  double xmin, ymin, xmax, ymax;
};

enum class Criterion : int {
  OwnRadius = 0,  // |x_i - x_j| < r_i
  MeanRadius = 1  // |x_i - x_j| < (r_i + r_j) / 2
};

enum class Output : int {
  StartCount = 0,  // основной, однопроходный: соседи i в idx[start[i] .. start[i] + count[i])
  CSR = 1,         // классический: соседи i в idx[offsets[i] .. offsets[i+1]), offsets лежит в поле start
  ELL = 2,         // idx[i*K + k], k < min(count[i], K)
  Density = 3      // rho_i = sum_j g_j * W(|x_ij|, r_i), список не хранится
};

// Ядро плотности. Для замены ядра достаточно изменить строку using DensityKernel.
//struct WendlandC2 {
//  NB_HD float operator()(float d2, float ri, float /*rj*/) const {
//    const float q = sqrtf(d2) / ri;
//    if (q >= 1.0f) return 0.0f;
//    float t = 1.0f - q;
//    t *= t;
//    t *= t;
//    return 7.0f / (3.14159265f * ri * ri) * t * (1.0f + 4.0f * q);
//  }
//};

#if defined(__CUDA_ARCH__)
__device__ __forceinline__ float fast_exp_schraudolph(float x) {
    // Для отрицательных x обязательно floor, а не приведение к int
    float scaled = x * 12102203.0f; // x * (2^23 / ln(2))
    int i = (int)floorf(scaled);    // floorf критичен для x < 0
    i += 1064986823;                // магическая константа (смещение)
    return __int_as_float(i);
}
#endif

struct Exp1degKernel {
    NB_HD float3 operator()(float dx, float dy, float ri, float /*rj*/, float Gj) const {
        float3 result = { 0.0, 0.0, 0.0 };
        
        const float d = sqrtf(dx*dx + dy*dy);
        
        if (d < 1.e-10f)
            return result;

        const float q = d / (ri/6.0f);       

#if defined(__CUDA_ARCH__)
        //float expr = Gj * __expf(-q);
        float expr = Gj * fast_exp_schraudolph(-q);
#else
        float expr = Gj * expf(-q);
#endif
        float exprdivdr = expr / d;        

        result.x = expr;
        result.y = -exprdivdr * dx;
        result.z = -exprdivdr * dy;
        
        return result;
    }

};
using DensityKernel = Exp1degKernel;// WendlandC2;

struct Params {
  Criterion criterion = Criterion::OwnRadius;
  Output output = Output::StartCount;
  bool useWalls = false;          // отбрасывать пары, у которых отрезок [x_i, x_j] пересекает стенку
  uint32_t ellWidth = 160;        // K для ELL
  bool computeRadiusKNN = false;  // до поиска: r_i = knnCoef * (среднее расстояние до 3 ближайших)
  double knnCoef = 2.0;
  double* rOut = nullptr;         // куда записать новые r (исходная нумерация): rOut[i * rOutStride]
  size_t rOutStride = 4;          // 4 => rOut = &particles[0].r
  double* densityOut = nullptr;   // Density: если nullptr - внутренний буфер
};

// Указатели принадлежат объекту поиска и действительны до следующего run().
// В GPU-версии все указатели - device.
struct NeighborView {
  Output format = Output::StartCount;
  uint32_t n = 0;
  const uint32_t* start = nullptr;  // StartCount: start[n]; CSR: offsets[n + 1]
  const uint32_t* count = nullptr;  // StartCount, CSR, ELL: полное число соседей
  const uint32_t* idx = nullptr;    // индексы соседей в исходной нумерации
  uint64_t total = 0;               // число элементов idx
  uint32_t ellWidth = 0;
  uint32_t ellMaxCount = 0;         // ELL: максимальное фактическое число соседей
  bool ellOverflow = false;         // ELL: у части частиц count > K, записаны K произвольных соседей
  const float* i1 = nullptr;
  const float2* i2 = nullptr;
};

namespace detail {

constexpr uint32_t kLeaf = 32;    // частиц в листе дерева (= размер варпа)
constexpr float kBig = 1.0e18f;   // "бесконечность" для пустых боксов (квадрат конечен во float)
constexpr float kHuge = 1.0e36f;  // "бесконечность" для квадратов расстояний

NB_HD uint32_t part1by1(uint32_t v) {
  v &= 0x0000ffffu;
  v = (v | (v << 8)) & 0x00ff00ffu;
  v = (v | (v << 4)) & 0x0f0f0f0fu;
  v = (v | (v << 2)) & 0x33333333u;
  v = (v | (v << 1)) & 0x55555555u;
  return v;
}

NB_HD uint32_t morton2(uint32_t x, uint32_t y) { return part1by1(x) | (part1by1(y) << 1); }

NB_HD float pointBoxDist2(float px, float py, float minx, float miny, float maxx, float maxy) {
  const float dx = fmaxf(fmaxf(minx - px, px - maxx), 0.0f);
  const float dy = fmaxf(fmaxf(miny - py, py - maxy), 0.0f);
  return dx * dx + dy * dy;
}

NB_HD float boxBoxDist2(float aminx, float aminy, float amaxx, float amaxy,
                        float bminx, float bminy, float bmaxx, float bmaxy) {
  const float dx = fmaxf(fmaxf(bminx - amaxx, aminx - bmaxx), 0.0f);
  const float dy = fmaxf(fmaxf(bminy - amaxy, aminy - bmaxy), 0.0f);
  return dx * dx + dy * dy;
}

// Строгое пересечение отрезков [p,q] и [a,b]; касания не учитываются.
NB_HD bool segmentsCross(float px, float py, float qx, float qy,
                         float ax, float ay, float bx, float by) {
  const float ex = bx - ax, ey = by - ay;
  const float d1 = ex * (py - ay) - ey * (px - ax);
  const float d2 = ex * (qy - ay) - ey * (qx - ax);
  if (d1 * d2 >= 0.0f) return false;
  const float fx = qx - px, fy = qy - py;
  const float d3 = fx * (ay - py) - fy * (ax - px);
  const float d4 = fx * (by - py) - fy * (bx - px);
  return d3 * d4 < 0.0f;
}

NB_HD void knnInsert3(float d2, float& b0, float& b1, float& b2) {
  if (d2 < b2) {
    if (d2 < b1) {
      b2 = b1;
      if (d2 < b0) { b1 = b0; b0 = d2; } else { b1 = d2; }
    } else {
      b2 = d2;
    }
  }
}

NB_HD float knnRadius3(float b0, float b1, float b2, float coef, float rOld) {
  const int c = int(b0 < kHuge) + int(b1 < kHuge) + int(b2 < kHuge);
  if (c == 0) return rOld;
  float s = sqrtf(b0);
  if (c > 1) s += sqrtf(b1);
  if (c > 2) s += sqrtf(b2);
  return s > 0.0f ? coef * s / float(c) : rOld;
}

inline uint32_t nextPow2(uint32_t v) {
  uint32_t p = 1;
  while (p < v) p <<= 1;
  return p;
}

// Ломаные -> отрезки (ax, ay, bx, by) во float относительно начала области.
// Замкнутый контур: последняя точка ломаной должна совпадать с первой.
inline std::vector<float> wallSegments(const std::vector<std::vector<Vec2>>& lines, const Domain& d) {
  std::vector<float> s;
  for (const auto& line : lines)
    for (size_t k = 1; k < line.size(); ++k) {
      s.push_back(float(line[k - 1].x - d.xmin));
      s.push_back(float(line[k - 1].y - d.ymin));
      s.push_back(float(line[k].x - d.xmin));
      s.push_back(float(line[k].y - d.ymin));
    }
  return s;
}

}  // namespace detail

class NeighborSearchCPU {
 public:
  explicit NeighborSearchCPU(const Domain& d);
  ~NeighborSearchCPU();
  NeighborSearchCPU(const NeighborSearchCPU&) = delete;
  NeighborSearchCPU& operator=(const NeighborSearchCPU&) = delete;

  void setDomain(const Domain& d);
  void setWalls(const std::vector<std::vector<Vec2>>& polylines);
  // particles - host-массив в исходной нумерации; не изменяется (кроме rOut, если задан).
  NeighborView run(const Particle* particles, uint32_t n, const Params& p);

 private:
  struct Impl;
  Impl* impl_;
};

}  // namespace nbr