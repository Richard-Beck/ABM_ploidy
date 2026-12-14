#pragma once
#include <cstdint>
#include <vector>

namespace rd {

enum class Boundary { Reflect=0, Wrap=1, Clamp=2 };

struct Params {
  int nx=0, ny=0;
  float sigma=1.25f;       // pixels
  int substeps=1;          // H+V passes per tick
  Boundary bc=Boundary::Reflect;
  int device=0;
  float init_value=0.0f;   // initial fill
};

class RDGPU {
public:
  explicit RDGPU(const Params& p);
  ~RDGPU();

  RDGPU(const RDGPU&) = delete;
  RDGPU& operator=(const RDGPU&) = delete;

  // Parameter tweaks (rebuilds weights if sigma changes)
  void set_sigma(float sigma);
  void set_substeps(int k);
  void set_boundary(Boundary bc);

  // Dense-mask update. Masks are length nx*ny (0/1). Pass nullptr to skip a role.
  // Runs 'ticks' times: consumers -> (H+V)*substeps diffusion -> producers.
  void update_dense(const uint8_t* cons_mask_h, float consume_frac,
                    const uint8_t* prod_mask_h, float producer_value,
                    int ticks);

  // Host convenience overloads
  void update_dense(const std::vector<uint8_t>& cons_mask, float consume_frac,
                    const std::vector<uint8_t>& prod_mask, float producer_value,
                    int ticks)
  {
    update_dense(cons_mask.empty()?nullptr:cons_mask.data(), consume_frac,
                 prod_mask.empty()?nullptr:prod_mask.data(), producer_value, ticks);
  }

  // Sparse consumer update with per-site per-agent rates.
  // 'idx_h' : linear indices into grid (length n_cons)
  // 'rate_h': fractional consumptions [0..1] per index (length n_cons)
  // 'prod_mask_h': producer mask like in update_dense (can be null if none)
  // Applies: consume -> diffuse (H/V substeps, as you already do) -> producers (Dirichlet)
  void update_sparse(const int* idx_h, const float* rate_h, int n_cons,
                     const uint8_t* prod_mask_h, float producer_value,
                     int ticks);

  // Host convenience overloads
  void update_sparse(const std::vector<int>& idx,
                     const std::vector<float>& rate,
                     const std::vector<uint8_t>& prod_mask,
                     float producer_value,
                     int ticks)
  {
    update_sparse(idx.empty()?nullptr:idx.data(),
                  rate.empty()?nullptr:rate.data(),
                  (int)idx.size(),
                  prod_mask.empty()?nullptr:prod_mask.data(),
                  producer_value, ticks);
  }

  // LEGACY: Sparse MM with uniform Km (kept for compatibility with rd_gpu.cu)
  void update_sparse_mm(const int* idx_h, const float* rate_h, int n_cons,
                        const uint8_t* prod_mask_h, float producer_value,
                        float mm_Km, int ticks);

  void update_sparse_mm(const std::vector<int>& idx,
                        const std::vector<float>& rate,
                        const std::vector<uint8_t>& prod_mask,
                        float producer_value, float mm_Km, int ticks)
  {
    update_sparse_mm(idx.empty()?nullptr:idx.data(),
                     rate.empty()?nullptr:rate.data(),
                     (int)idx.size(),
                     prod_mask.empty()?nullptr:prod_mask.data(),
                     producer_value, mm_Km, ticks);
  }

  // NEW: Sparse MM with per-site Km (km_h length = n_cons)
  void update_sparse_mm(const int* idx_h, const float* vmax_h, const float* km_h, int n_cons,
                        const uint8_t* prod_mask_h, float producer_value,
                        int ticks);

  void update_sparse_mm(const std::vector<int>& idx,
                        const std::vector<float>& vmax,
                        const std::vector<float>& km,
                        const std::vector<uint8_t>& prod_mask,
                        float producer_value, int ticks)
  {
    update_sparse_mm(idx.empty()?nullptr:idx.data(),
                     vmax.empty()?nullptr:vmax.data(),
                     km.empty()?nullptr:km.data(),
                     (int)idx.size(),
                     prod_mask.empty()?nullptr:prod_mask.data(),
                     producer_value, ticks);
  }

  // NEW: Iterate until steady-state by relative max-delta
  void update_sparse_mm_until(const int* idx_h, const float* vmax_h, const float* km_h, int n_cons,
                              const uint8_t* prod_mask_h, float producer_value,
                              float tol_rel, int max_iter);

  void update_sparse_mm_until(const std::vector<int>& idx,
                              const std::vector<float>& vmax,
                              const std::vector<float>& km,
                              const std::vector<uint8_t>& prod_mask,
                              float producer_value, float tol_rel, int max_iter)
  {
    update_sparse_mm_until(idx.empty()?nullptr:idx.data(),
                           vmax.empty()?nullptr:vmax.data(),
                           km.empty()?nullptr:km.data(),
                           (int)idx.size(),
                           prod_mask.empty()?nullptr:prod_mask.data(),
                           producer_value, tol_rel, max_iter);
  }


  // Download current grid to host (row-major ny×nx)
  void download(std::vector<float>& out_host) const;

  // Upload a full field (size must be ny*nx, row-major).
  void set_grid(const std::vector<float>& host);

  // Direct device pointer to current grid
  const float* device_ptr() const { return d_cur_; }
  float*       device_ptr_mut()   { return d_cur_; }

  // Size
  int nx() const { return nx_; }
  int ny() const { return ny_; }

private:
  void allocate_buffers();
  void free_buffers();
  void build_weights();          // compute & upload 1D Gaussian weights
  void fill_grid(float v);       // set grid to constant v

private:
  int nx_=0, ny_=0, nxy_=0;
  float sigma_=1.25f;
  int substeps_=1;
  Boundary bc_=Boundary::Reflect;
  int device_=0;

  // diffusion buffers (ping-pong)
  float *d_A_=nullptr, *d_B_=nullptr;
  float *d_cur_=nullptr, *d_alt_=nullptr;

  // 1D Gaussian weights
  int R_=0;                 // radius
  int L_=0;                 // length = 2*R+1
  float* d_w_=nullptr;

  // Dense masks (allocated on demand and reused)
  uint8_t* d_cons_mask_=nullptr;
  uint8_t* d_prod_mask_=nullptr;

  // scratch buffers for sparse consumer path
  int*   d_cons_idx_  = nullptr;  // device array of indices
  float* d_cons_rate_ = nullptr;  // device array of per-site rates
  float* d_cons_km_  = nullptr;  // per-site Km (length = n_cons or nxy_ aggregator)

  int    cap_cons_    = 0;        // capacity (elements) for both arrays
  //per-cell accumulator for Vmax sums (size = nxy_)
  float* d_cons_vmax_ = nullptr;

  // CUDA stream
  void* stream_ = nullptr;  // (cudaStream_t) but hidden from header
};

} // namespace rd
