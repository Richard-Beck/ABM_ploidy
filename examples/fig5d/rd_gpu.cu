#include "rd_gpu.hpp"
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include <string>  // needed for CUDA_CHECK's std::string

#define CUDA_CHECK(expr) do {                                 \
  cudaError_t _e = (expr);                                    \
  if (_e != cudaSuccess)                                      \
    throw std::runtime_error(std::string("CUDA error: ")+     \
      cudaGetErrorString(_e)+" @ "+__FILE__+":"+std::to_string(__LINE__)); \
} while(0)

namespace rd {

// ---- boundary helpers (device) ----
__device__ __forceinline__ int wrap_idx(int i, int n){
  int m = i % n; return m < 0 ? m + n : m;
}
__device__ __forceinline__ int clamp_idx(int i, int n){
  return i < 0 ? 0 : (i >= n ? n-1 : i);
}
__device__ __forceinline__ int reflect_idx(int i, int n){
  // mirror at edges: 0 1 2 ... n-1 n-2 ... 1 0 ...
  if (n <= 1) return 0;
  int period = 2*n - 2;           // >= 0 because n>=2 here
  int m = i % period; if (m < 0) m += period;
  return (m < n) ? m : (period - m);
}

// ---- kernels ----
__global__ void k_fill(float* __restrict__ a, int n, float v){
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = v;
}

// Sum Vmax per cell: accum[idx[k]] += rate[k]
__global__ void k_accum_vmax(float* __restrict__ accum,
                             const int* __restrict__ idx,
                             const float* __restrict__ rate,
                             int n)
{
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  int i = idx[k];
  float v = rate[k];
  if (v < 0.f) v = 0.f;
  atomicAdd(&accum[i], v);
}

// Apply MM consumption per cell: O -= (Vmax_sum * O / (Km + O))
__global__ void k_apply_mm(float* __restrict__ grid,
                           const float* __restrict__ vmax_sum,
                           float Km, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  float O = grid[i];
  float V = vmax_sum[i];
  if (V > 0.f && O > 0.f){
    float use = V * O / (Km + O);
    if (use > O) use = O; // clamp
    grid[i] = O - use;
  }
}



// apply per-site fractional consumption: g[idx[k]] *= (1 - rate[k])
__global__ void k_apply_consumers_sparse(float* __restrict__ g,
                                         const int* __restrict__ idx,
                                         const float* __restrict__ rate,
                                         int n)
{
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n) return;
  int i = idx[k];
  float r = rate[k];
  if (r < 0.f) r = 0.f; else if (r > 1.f) r = 1.f;
  g[i] *= (1.0f - r);
}



__global__ void k_apply_consumers_dense(float* __restrict__ g, const uint8_t* __restrict__ mask,
                                        int n, float keep){
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n){
    if (mask && mask[i]) g[i] = g[i] * keep;
  }
}

__global__ void k_apply_producers_dense(float* __restrict__ g, const uint8_t* __restrict__ mask,
                                        int n, float value){
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n){
    if (mask && mask[i]) g[i] = value;
  }
}

__global__ void k_gauss_h(const float* __restrict__ src, float* __restrict__ dst,
                          int nx, int ny, const float* __restrict__ w, int R, int bc_mode)
{
  int x = blockIdx.x * blockDim.x + threadIdx.x;
  int y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= nx || y >= ny) return;
  int idx = y*nx + x;

  float acc = 0.f;
  // center
  acc += w[R] * src[idx];

  // left/right taps
  #pragma unroll
  for (int r=1; r<=R; ++r){
    int xl = x - r;
    int xr = x + r;
    if (bc_mode == 0){ xl = reflect_idx(xl, nx); xr = reflect_idx(xr, nx); }
    else if (bc_mode == 1){ xl = wrap_idx(xl, nx); xr = wrap_idx(xr, nx); }
    else { xl = clamp_idx(xl, nx); xr = clamp_idx(xr, nx); }
    acc += w[R - r] * src[y*nx + xl];
    acc += w[R + r] * src[y*nx + xr];
  }
  dst[idx] = acc;
}

__global__ void k_gauss_v(const float* __restrict__ src, float* __restrict__ dst,
                          int nx, int ny, const float* __restrict__ w, int R, int bc_mode)
{
  int x = blockIdx.x * blockDim.x + threadIdx.x;
  int y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= nx || y >= ny) return;
  int idx = y*nx + x;

  float acc = 0.f;
  acc += w[R] * src[idx];
  #pragma unroll
  for (int r=1; r<=R; ++r){
    int yu = y - r;
    int yd = y + r;
    if (bc_mode == 0){ yu = reflect_idx(yu, ny); yd = reflect_idx(yd, ny); }
    else if (bc_mode == 1){ yu = wrap_idx(yu, ny); yd = wrap_idx(yd, ny); }
    else { yu = clamp_idx(yu, ny); yd = clamp_idx(yd, ny); }
    acc += w[R - r] * src[yu*nx + x];
    acc += w[R + r] * src[yd*nx + x];
  }
  dst[idx] = acc;
}

// ---- host helpers ----
static std::vector<float> make_gaussian_weights(float sigma, int& R_out){
  // Cut at 3σ
  int R = std::max(1, (int)std::ceil(3.f * std::max(0.25f, sigma)));
  int L = 2*R + 1;
  std::vector<float> w(L);
  float s2 = 2.f * sigma * sigma;
  float sum = 0.f;
  for (int i=-R;i<=R;i++){
    float v = std::exp(-(i*i)/s2);
    w[i+R] = v;
    sum += v;
  }
  for (int i=0;i<L;i++) w[i] /= sum;
  R_out = R;
  return w;
}

// ---- RDGPU impl ----
RDGPU::RDGPU(const Params& p)
: nx_(p.nx), ny_(p.ny), nxy_(p.nx*p.ny),
  sigma_(p.sigma), substeps_(p.substeps), bc_(p.bc), device_(p.device)
{
  if (nx_<=0 || ny_<=0) throw std::runtime_error("RDGPU: invalid grid size");
  CUDA_CHECK(cudaSetDevice(device_));
  CUDA_CHECK(cudaStreamCreate((cudaStream_t*)&stream_));
  allocate_buffers();
  build_weights();
  fill_grid(p.init_value);
}

RDGPU::~RDGPU() noexcept {           // <-- add noexcept
  // Best effort cleanup; never throw from a destructor
  cudaSetDevice(device_);
  if (stream_) {
    cudaStreamDestroy((cudaStream_t)stream_);
    stream_ = nullptr;
  }
  free_buffers(); // uses cudaFree without throwing
}
void RDGPU::allocate_buffers(){
  CUDA_CHECK(cudaMalloc(&d_A_, nxy_ * sizeof(float)));
  CUDA_CHECK(cudaMalloc(&d_B_, nxy_ * sizeof(float)));
  d_cur_ = d_A_; d_alt_ = d_B_;
  d_w_ = nullptr;
  d_cons_mask_ = nullptr;
  d_prod_mask_ = nullptr;
  d_cons_idx_ = nullptr;
  d_cons_rate_ = nullptr;
  d_cons_vmax_ = nullptr;
  cap_cons_ = 0;
}

void RDGPU::free_buffers(){
  if (d_A_) cudaFree(d_A_), d_A_=nullptr;
  if (d_B_) cudaFree(d_B_), d_B_=nullptr;
  if (d_w_) cudaFree(d_w_), d_w_=nullptr;
  if (d_cons_mask_) cudaFree(d_cons_mask_), d_cons_mask_=nullptr;
  if (d_prod_mask_) cudaFree(d_prod_mask_), d_prod_mask_=nullptr;
  if (d_cons_idx_)  cudaFree(d_cons_idx_),  d_cons_idx_  = nullptr;
  if (d_cons_rate_) cudaFree(d_cons_rate_), d_cons_rate_ = nullptr;
  if (d_cons_vmax_) { cudaFree(d_cons_vmax_); d_cons_vmax_ = nullptr; }
  cap_cons_ = 0;

  d_cur_ = d_alt_ = nullptr;
}

void RDGPU::fill_grid(float v){
  int threads = 256;
  int blocks = (nxy_ + threads - 1) / threads;
  k_fill<<<blocks, threads, 0, (cudaStream_t)stream_>>>(d_cur_, nxy_, v);
  CUDA_CHECK(cudaGetLastError());
}

void RDGPU::set_grid(const std::vector<float>& host){
  if ((int)host.size() != nxy_) throw std::runtime_error("set_grid: size mismatch");
  CUDA_CHECK(cudaMemcpyAsync(d_cur_, host.data(), nxy_*sizeof(float),
                             cudaMemcpyHostToDevice, (cudaStream_t)stream_));
  CUDA_CHECK(cudaStreamSynchronize((cudaStream_t)stream_));
}

void RDGPU::build_weights(){
  // (Re)build 1D Gaussian weights and upload
  int Rnew=0;
  auto w = make_gaussian_weights(sigma_, Rnew);
  R_=Rnew; L_=2*R_+1;
  if (d_w_) { cudaFree(d_w_); d_w_=nullptr; }
  CUDA_CHECK(cudaMalloc(&d_w_, L_ * sizeof(float)));
  CUDA_CHECK(cudaMemcpyAsync(d_w_, w.data(), L_*sizeof(float),
                             cudaMemcpyHostToDevice, (cudaStream_t)stream_));
  CUDA_CHECK(cudaStreamSynchronize((cudaStream_t)stream_));
}

void RDGPU::set_sigma(float sigma){
  if (sigma <= 0.f) throw std::runtime_error("sigma must be > 0");
  if (std::fabs(sigma - sigma_) < 1e-6f) return;
  sigma_ = sigma;
  build_weights();
}
void RDGPU::set_substeps(int k){
  if (k < 1) throw std::runtime_error("substeps must be >= 1");
  substeps_ = k;
}
void RDGPU::set_boundary(Boundary bc){ bc_ = bc; }

void RDGPU::update_dense(const uint8_t* cons_mask_h, float consume_frac,
                         const uint8_t* prod_mask_h, float producer_value,
                         int ticks)
{
  if (ticks <= 0) return;
  CUDA_CHECK(cudaSetDevice(device_));
  auto s = (cudaStream_t)stream_;

  // prepare device masks if provided
  if (cons_mask_h){
    if (!d_cons_mask_) CUDA_CHECK(cudaMalloc(&d_cons_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpyAsync(d_cons_mask_, cons_mask_h, nxy_*sizeof(uint8_t),
                               cudaMemcpyHostToDevice, s));
  }
  if (prod_mask_h){
    if (!d_prod_mask_) CUDA_CHECK(cudaMalloc(&d_prod_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpyAsync(d_prod_mask_, prod_mask_h, nxy_*sizeof(uint8_t),
                               cudaMemcpyHostToDevice, s));
  }
  CUDA_CHECK(cudaStreamSynchronize(s));

  // launch geometry
  dim3 blk2(32, 8);
  dim3 grd2((nx_ + blk2.x - 1)/blk2.x, (ny_ + blk2.y - 1)/blk2.y);
  int threads1 = 256;
  int blocks1 = (nxy_ + threads1 - 1) / threads1;
  int bc_mode = (bc_==Boundary::Reflect?0: (bc_==Boundary::Wrap?1:2));
  float keep = 1.0f - consume_frac;

  for (int t=0; t<ticks; ++t){
    // consumers
    if (d_cons_mask_)
      k_apply_consumers_dense<<<blocks1, threads1, 0, s>>>(d_cur_, d_cons_mask_, nxy_, keep);

    // diffusion
    for (int k=0; k<substeps_; ++k){
      k_gauss_h<<<grd2, blk2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      k_gauss_v<<<grd2, blk2, 0, s>>>(d_alt_, d_cur_, nx_, ny_, d_w_, R_, bc_mode);
    }

    // producers
    if (d_prod_mask_)
      k_apply_producers_dense<<<blocks1, threads1, 0, s>>>(d_cur_, d_prod_mask_, nxy_, producer_value);
  }
  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaStreamSynchronize(s));
}

void RDGPU::update_sparse(const int* idx_h, const float* rate_h, int n_cons,
                          const uint8_t* prod_mask_h, float producer_value,
                          int ticks)
{
  if (ticks <= 0) return;
  CUDA_CHECK(cudaSetDevice(device_));
  auto s = (cudaStream_t)stream_;

  // Ensure producer mask on device if provided
  if (prod_mask_h){
    if (!d_prod_mask_) CUDA_CHECK(cudaMalloc(&d_prod_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpyAsync(d_prod_mask_, prod_mask_h, nxy_*sizeof(uint8_t),
                               cudaMemcpyHostToDevice, s));
  }

  // Ensure sparse scratch capacity (grow-only)
  if (n_cons > cap_cons_){
    if (d_cons_idx_)  { cudaFree(d_cons_idx_);  d_cons_idx_  = nullptr; }
    if (d_cons_rate_) { cudaFree(d_cons_rate_); d_cons_rate_ = nullptr; }
    int new_cap = (int)(n_cons * 1.5f) + 1024; // slop to avoid frequent reallocs
    CUDA_CHECK(cudaMalloc(&d_cons_idx_,  new_cap * sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_cons_rate_, new_cap * sizeof(float)));
    cap_cons_ = new_cap;
  }

  // Upload sparse arrays (no-op if n_cons == 0)
  if (n_cons > 0){
    CUDA_CHECK(cudaMemcpyAsync(d_cons_idx_,  idx_h,  n_cons*sizeof(int),   cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_cons_rate_, rate_h, n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
  }

  // Common launch shapes
  dim3 threads1(256);
  dim3 blocks1( (nxy_ + threads1.x - 1) / threads1.x );
  dim3 threads2(16,16);
  dim3 blocks2( (nx_ + threads2.x - 1) / threads2.x,
                (ny_ + threads2.y - 1) / threads2.y );

  const int bc_mode =
      (bc_ == Boundary::Reflect) ? 0 :
      (bc_ == Boundary::Wrap)    ? 1 : 2;

  // Build weights on-demand (mirrors update_dense expectations)
  if (!d_w_) build_weights();

  for (int t=0; t<ticks; ++t){
    // 1) Sparse consumers
    if (n_cons > 0){
      k_apply_consumers_sparse<<< (n_cons + threads1.x - 1) / threads1.x, threads1, 0, s >>>(
          d_cur_, d_cons_idx_, d_cons_rate_, n_cons);
    }

    // 2) Diffusion: H then V, repeated substeps_
    for (int sstep=0; sstep<substeps_; ++sstep){
      k_gauss_h<<<blocks2, threads2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      // swap
      float* tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;

      k_gauss_v<<<blocks2, threads2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
    }

    // 3) Producers as Dirichlet
    if (d_prod_mask_){
      k_apply_producers_dense<<<blocks1, threads1, 0, s>>>(d_cur_, d_prod_mask_, nxy_, producer_value);
    }
  }

  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaStreamSynchronize(s));
}

// --- NEW: Apply MM with per-cell Vmax and per-cell Km ---
__global__ void k_apply_mm_km(float* field, const float* vmax_cell, const float* km_cell, int nxy){
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nxy) return;
  float O  = field[i];
  float Vm = vmax_cell[i];
  float Km = km_cell[i];
  float rate = (Vm > 0.f) ? (Vm * O / (Km + O + 1e-20f)) : 0.f;
  float v = O - rate;
  field[i] = (v < 0.f) ? 0.f : v;
}

// Max relative delta per block; writes block maxima to out[gridDim.x]
__global__ void k_max_rel_delta(const float* a, const float* b, int n, float eps, float* out){
  extern __shared__ float s[];
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  float local = 0.f;
  if (i < n){
    float an = a[i], bn = b[i];
    float denom = fabsf(an) > fabsf(bn) ? fabsf(an) : fabsf(bn);
    if (denom < eps) denom = eps;
    local = fabsf(an - bn) / denom;
  }
  s[threadIdx.x] = local;
  __syncthreads();
  // reduce to max
  for (int stride = blockDim.x>>1; stride > 0; stride >>= 1){
    if (threadIdx.x < stride) s[threadIdx.x] = fmaxf(s[threadIdx.x], s[threadIdx.x + stride]);
    __syncthreads();
  }
  if (threadIdx.x == 0) out[blockIdx.x] = s[0];
}


void RDGPU::update_sparse_mm(const int* idx_h, const float* rate_h, int n_cons,
                             const uint8_t* prod_mask_h, float producer_value,
                             float mm_Km, int ticks)
{
  if (ticks <= 0) return;
  CUDA_CHECK(cudaSetDevice(device_));
  auto s = (cudaStream_t)stream_;

  // Ensure producer mask
  if (prod_mask_h){
    if (!d_prod_mask_) CUDA_CHECK(cudaMalloc(&d_prod_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpyAsync(d_prod_mask_, prod_mask_h, nxy_*sizeof(uint8_t),
                               cudaMemcpyHostToDevice, s));
  }

  // Ensure sparse staging for idx/rate (grow-only), reuse if you already have cap_cons_
  static int cap_cons = 0; // if you didn't add to class; else use the class members you created
  static int*   d_idx  = nullptr;
  static float* d_rate = nullptr;
  if (n_cons > cap_cons){
    if (d_idx)  { cudaFree(d_idx);  d_idx  = nullptr; }
    if (d_rate) { cudaFree(d_rate); d_rate = nullptr; }
    cap_cons = (int)(n_cons * 1.5f) + 1024;
    CUDA_CHECK(cudaMalloc(&d_idx,  cap_cons*sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_rate, cap_cons*sizeof(float)));
  }
  if (n_cons > 0){
    CUDA_CHECK(cudaMemcpyAsync(d_idx,  idx_h,  n_cons*sizeof(int),   cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_rate, rate_h, n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
  }

  // Ensure per-cell Vmax accumulator
  if (!d_cons_vmax_) CUDA_CHECK(cudaMalloc(&d_cons_vmax_, nxy_*sizeof(float)));

  dim3 t1(256), bCells((nxy_+255)/256), bCons((n_cons+255)/256);
  dim3 t2(16,16), b2((nx_+15)/16,(ny_+15)/16);
  const int bc_mode = (bc_==Boundary::Reflect)?0:(bc_==Boundary::Wrap?1:2);
  if (!d_w_) build_weights();

  for (int it=0; it<ticks; ++it){
    // 1) clear vmax accumulator
    CUDA_CHECK(cudaMemsetAsync(d_cons_vmax_, 0, nxy_*sizeof(float), s));

    // 2) accumulate Vmax per cell
    if (n_cons > 0){
      k_accum_vmax<<<bCons, t1, 0, s>>>(d_cons_vmax_, d_idx, d_rate, n_cons);
    }

    // 3) apply MM consumption per cell
    k_apply_mm<<<bCells, t1, 0, s>>>(d_cur_, d_cons_vmax_, mm_Km, nxy_);

    // 4) diffusion H+V, substeps_
    const int passes = (substeps_ > 0 ? substeps_ : 1);
    for (int ss=0; ss<passes; ++ss){

      k_gauss_h<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      float* tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
      k_gauss_v<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
    }

    // 5) producers Dirichlet
    if (d_prod_mask_){
      k_apply_producers_dense<<<bCells, t1, 0, s>>>(d_cur_, d_prod_mask_, nxy_, producer_value);
    }
  }

  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaStreamSynchronize(s));
}

void RDGPU::update_sparse_mm(const int* idx_h, const float* vmax_h, const float* km_h, int n_cons,
                             const uint8_t* prod_mask_h, float producer_value,
                             int ticks)
{
  // We must upload masks/indices even if ticks==0 (used by steady-state staging).
  CUDA_CHECK(cudaSetDevice(device_));
  auto s = (cudaStream_t)stream_;

  // Ensure producer mask on device (zero if none) — even when ticks==0
  if (prod_mask_h){
    if (!d_prod_mask_) CUDA_CHECK(cudaMalloc(&d_prod_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemcpyAsync(d_prod_mask_, prod_mask_h, nxy_*sizeof(uint8_t),
                               cudaMemcpyHostToDevice, s));
  } else {
    if (!d_prod_mask_) CUDA_CHECK(cudaMalloc(&d_prod_mask_, nxy_*sizeof(uint8_t)));
    CUDA_CHECK(cudaMemsetAsync(d_prod_mask_, 0, nxy_*sizeof(uint8_t), s));
  }


  // Stage sparse (idx, vmax, km) arrays on device (grow-only scratch)
  static int   cap_cons = 0;
  static int*  d_idx    = nullptr;
  static float* d_vmax  = nullptr;
  static float* d_km    = nullptr;
  if (n_cons > cap_cons){
    if (d_idx)  { cudaFree(d_idx);  d_idx  = nullptr; }
    if (d_vmax) { cudaFree(d_vmax); d_vmax = nullptr; }
    if (d_km)   { cudaFree(d_km);   d_km   = nullptr; }
    cap_cons = (int)(n_cons * 1.5f) + 1024;
    CUDA_CHECK(cudaMalloc(&d_idx,   cap_cons*sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_vmax,  cap_cons*sizeof(float)));
    CUDA_CHECK(cudaMalloc(&d_km,    cap_cons*sizeof(float)));
  }
  if (n_cons > 0){
    CUDA_CHECK(cudaMemcpyAsync(d_idx,  idx_h,  n_cons*sizeof(int),   cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_vmax, vmax_h, n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_km,   km_h,   n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
  }

    // If ticks==0, we only needed to (re)stage buffers & mask
  if (ticks <= 0) { CUDA_CHECK(cudaStreamSynchronize(s)); return; }

  // Ensure per-cell accumulators
  if (!d_cons_vmax_) CUDA_CHECK(cudaMalloc(&d_cons_vmax_, nxy_*sizeof(float)));
  if (!d_cons_km_)   CUDA_CHECK(cudaMalloc(&d_cons_km_,   nxy_*sizeof(float)));

  dim3 t1(256), bCells((nxy_+255)/256), bCons((n_cons+255)/256);
  dim3 t2(16,16), b2((nx_+15)/16,(ny_+15)/16);
  const int bc_mode = (bc_==Boundary::Reflect)?0:(bc_==Boundary::Wrap?1:2);
  if (!d_w_) build_weights();

  for (int it=0; it<ticks; ++it){
    // 1) clear accumulators
    CUDA_CHECK(cudaMemsetAsync(d_cons_vmax_, 0, nxy_*sizeof(float), s));
    CUDA_CHECK(cudaMemsetAsync(d_cons_km_,   0, nxy_*sizeof(float), s));

    // 2) accumulate Vmax and Km per cell (sum Vmax; average Km via sum and later divide by count if needed)
    if (n_cons > 0){
      // reuse existing accumulator kernel for Vmax
      k_accum_vmax<<<bCons, t1, 0, s>>>(d_cons_vmax_, d_idx, d_vmax, n_cons);
      // simple accumulator for Km: same as Vmax but with km
      k_accum_vmax<<<bCons, t1, 0, s>>>(d_cons_km_,   d_idx, d_km,   n_cons);
    }

    // 3) apply MM consumption using per-cell Vmax and Km
    k_apply_mm_km<<<bCells, t1, 0, s>>>(d_cur_, d_cons_vmax_, d_cons_km_, nxy_);

    // 4) diffusion H+V, substeps_
    const int passes = (substeps_ > 0 ? substeps_ : 1);
    for (int ss=0; ss<passes; ++ss){
      k_gauss_h<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      float* tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
      k_gauss_v<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
    }

    // 5) producers Dirichlet
    if (d_prod_mask_){
      k_apply_producers_dense<<<bCells, t1, 0, s>>>(d_cur_, d_prod_mask_, nxy_, producer_value);
    }
  }

  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaStreamSynchronize(s));
}

void RDGPU::update_sparse_mm_until(const int* idx_h, const float* vmax_h, const float* km_h, int n_cons,
                                   const uint8_t* prod_mask_h, float producer_value,
                                   float tol_rel, int max_iter)
{
  if (max_iter <= 0) return;
  CUDA_CHECK(cudaSetDevice(device_));
  auto s = (cudaStream_t)stream_;

  // Reuse uploader from the fixed-ticks version
  update_sparse_mm(idx_h, vmax_h, km_h, n_cons, prod_mask_h, producer_value, /*ticks=*/0);

  // Stage sparse arrays again (needed because update_sparse_mm(…, ticks=0) only set buffers)
  static int   cap_cons = 0;
  static int*  d_idx    = nullptr;
  static float* d_vmax  = nullptr;
  static float* d_km    = nullptr;
  if (n_cons > cap_cons){
    if (d_idx)  { cudaFree(d_idx);  d_idx  = nullptr; }
    if (d_vmax) { cudaFree(d_vmax); d_vmax = nullptr; }
    if (d_km)   { cudaFree(d_km);   d_km   = nullptr; }
    cap_cons = (int)(n_cons * 1.5f) + 1024;
    CUDA_CHECK(cudaMalloc(&d_idx,   cap_cons*sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_vmax,  cap_cons*sizeof(float)));
    CUDA_CHECK(cudaMalloc(&d_km,    cap_cons*sizeof(float)));
  }
  if (n_cons > 0){
    CUDA_CHECK(cudaMemcpyAsync(d_idx,  idx_h,  n_cons*sizeof(int),   cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_vmax, vmax_h, n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
    CUDA_CHECK(cudaMemcpyAsync(d_km,   km_h,   n_cons*sizeof(float), cudaMemcpyHostToDevice, s));
  }

  if (!d_cons_vmax_) CUDA_CHECK(cudaMalloc(&d_cons_vmax_, nxy_*sizeof(float)));
  if (!d_cons_km_)   CUDA_CHECK(cudaMalloc(&d_cons_km_,   nxy_*sizeof(float)));

  // previous field + temp block maxima
  static float* d_prev = nullptr; static int cap_prev = 0;
  if (nxy_ > cap_prev){ if (d_prev) { cudaFree(d_prev); d_prev=nullptr; } cap_prev = nxy_; CUDA_CHECK(cudaMalloc(&d_prev, nxy_*sizeof(float))); }

  dim3 t1(256), bCells((nxy_+255)/256), bCons((n_cons+255)/256);
  dim3 t2(16,16), b2((nx_+15)/16,(ny_+15)/16);
  const int bc_mode = (bc_==Boundary::Reflect)?0:(bc_==Boundary::Wrap?1:2);
  if (!d_w_) build_weights();

  // block maxima temp
  static float* d_blk = nullptr; static int cap_blk = 0;
  int nBlocks = bCells.x;
  if (nBlocks > cap_blk){ if (d_blk){ cudaFree(d_blk); d_blk=nullptr; } cap_blk = nBlocks; CUDA_CHECK(cudaMalloc(&d_blk, cap_blk*sizeof(float))); }
  std::vector<float> h_blk(nBlocks);

  for (int it=0; it<max_iter; ++it){
    // keep previous
    CUDA_CHECK(cudaMemcpyAsync(d_prev, d_cur_, nxy_*sizeof(float), cudaMemcpyDeviceToDevice, s));

    // 1) clear accumulators
    CUDA_CHECK(cudaMemsetAsync(d_cons_vmax_, 0, nxy_*sizeof(float), s));
    CUDA_CHECK(cudaMemsetAsync(d_cons_km_,   0, nxy_*sizeof(float), s));

    // 2) accumulate per-cell Vmax, Km
    if (n_cons > 0){
      k_accum_vmax<<<bCons, t1, 0, s>>>(d_cons_vmax_, d_idx, d_vmax, n_cons);
      k_accum_vmax<<<bCons, t1, 0, s>>>(d_cons_km_,   d_idx, d_km,   n_cons);
    }

    // 3) apply MM, 4) diffuse, 5) producers
    k_apply_mm_km<<<bCells, t1, 0, s>>>(d_cur_, d_cons_vmax_, d_cons_km_, nxy_);
    const int passes = (substeps_ > 0 ? substeps_ : 1);
    for (int ss=0; ss<passes; ++ss){
      k_gauss_h<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      float* tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
      k_gauss_v<<<b2, t2, 0, s>>>(d_cur_, d_alt_, nx_, ny_, d_w_, R_, bc_mode);
      tmp = d_cur_; d_cur_ = d_alt_; d_alt_ = tmp;
    }
    if (d_prod_mask_){
      k_apply_producers_dense<<<bCells, t1, 0, s>>>(d_cur_, d_prod_mask_, nxy_, producer_value);
    }

    // 6) convergence check
    size_t shmem = t1.x * sizeof(float);
    k_max_rel_delta<<<bCells, t1, shmem, s>>>(d_cur_, d_prev, nxy_, 1e-8f, d_blk);
    CUDA_CHECK(cudaMemcpyAsync(h_blk.data(), d_blk, nBlocks*sizeof(float), cudaMemcpyDeviceToHost, s));
    CUDA_CHECK(cudaStreamSynchronize(s));
    float max_rel = 0.f;
    for (int b=0; b<nBlocks; ++b) if (h_blk[b] > max_rel) max_rel = h_blk[b];
    if (max_rel < tol_rel) break;
  }

  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaStreamSynchronize(s));
}


void RDGPU::download(std::vector<float>& out_host) const {
  out_host.resize(nxy_);
  CUDA_CHECK(cudaMemcpy(out_host.data(), d_cur_, nxy_*sizeof(float),
                        cudaMemcpyDeviceToHost));
}

} // namespace rd
