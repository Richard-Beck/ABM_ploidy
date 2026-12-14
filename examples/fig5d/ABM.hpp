#pragma once
#include <vector>
#include <atomic>
#include <algorithm>
#include <numeric>
#include <random>
#include <string>
#include <memory>
#include <cstdio>
#include <cmath>
#include <array>
#include <omp.h>
#include "agent.hpp"
#include "rd_gpu.hpp"
#include "IO.hpp"

struct ABM {
  int W=0, H=0, C=0;
  std::vector<int> grid_t, grid_next;                // -1 empty else agent id

  // per-cell atomic max-keys (move & division)
  std::unique_ptr<std::atomic<uint64_t>[]> claims_move;
  std::unique_ptr<std::atomic<uint64_t>[]> claims_div;
  std::unique_ptr<std::atomic<uint64_t>[]> claims_swap; // NEW: swap claims

  std::vector<Agent>  agents;
  std::vector<uint8_t> moved;    // per-agent flag this step
  std::vector<Intent> intents;   // per-agent intents this step

  // free list for ID reuse
  std::vector<int> free_ids;

  DeterministicRNG rng;

  // RD (reaction–diffusion)
  rd::RDGPU* rd = nullptr;
  std::vector<uint8_t> cons_mask, prod_mask; // dense masks reused each tick
  // NEW: rebuilt each tick
  std::vector<int>   cons_idx;
  std::vector<float> cons_rate;
  std::vector<float> cons_Km;

  float rd_tol = 1e-3f;
  int   rd_max_iter = 1000;
  std::vector<float> rd_field_host;
  float p_swap = 0.0f;
  // Bias field (per-cell) for movement: horizontal (x) and vertical (y) components.
  // Magnitude scales move probability; sign encodes direction preference.
  // If vy == 0 and vx != 0 -> equal left/right; if vx == 0 and vy != 0 -> equal up/down.
  std::vector<float> bias_x, bias_y;

  float rd_consume_frac = 0.10f;
  float rd_producer_value = 0.056f;   // mM
  int   rd_ticks_per_step = 100;
  float rd_mm_Km = 0.00625f;          // mM (growth/division MM50)
  float rd_mm_Km_die = -1.0f;         // mM (death MM50); <0 => fall back to rd_mm_Km
  float hill_coef_die = 1.0f;
  inline void set_mm_Km(float v){ rd_mm_Km = v; }
  inline void set_mm_Km_die(float v){ rd_mm_Km_die = v; }


  // Physical-time scaling
  float abm_dt_days = 0.5f;           // default 12h
  float diff_dt_days = 0.0f;          // computed from D & sigma
  float consume_scale = 0.0f;         // Vmax (mM/day) → per diffusion tick (mM)


  // Snapshot settings
  bool snapshot_types = true;
  bool snapshot_rd    = true;
  int  snapshot_every = 1; // steps
  std::string out_dir = "out";
  bool snapshot_rd_csv = false;      // NEW
  bool snapshot_cells_csv = false;   // NEW

  // Visualization palette for consumer subtypes
  std::vector<std::array<uint8_t,3>> consumer_palette = { {50,50,255}, {255,50,255} };
  std::vector<std::array<uint8_t,3>> karyotype_palette; // NEW


  ABM(int w, int h) : W(w), H(h), C(w*h) {
    grid_t.assign(C, -1);
    grid_next.assign(C, -1);
    claims_move.reset(new std::atomic<uint64_t>[C]);
    claims_div .reset(new std::atomic<uint64_t>[C]);
    claims_swap.reset(new std::atomic<uint64_t>[C]);
    cons_mask.assign((size_t)C, 0);
    prod_mask.assign((size_t)C, 0);
  }

  inline int idx(int x,int y) const { return y*W + x; }

  static inline uint64_t make_key(uint32_t prio, uint32_t agent){ return (uint64_t(prio)<<32) | uint64_t(agent); }
  static inline int winner_from_key(uint64_t k){ return int(k & 0xffffffffu); }

  // small-N binomial via Bernoulli sum; try Poisson if too slow.
  static inline int small_binomial(int N, float p, const DeterministicRNG& rng,
                                   int agent_id, int step, uint64_t stream_base){
    if (N <= 0 || p <= 0.f) return 0;
    if (p >= 1.f) return N;
    int X = 0;
    for (int k=0; k<N; ++k){
      double u = rng.uniform(agent_id, step, stream_base + (uint64_t)k);
      if (u < p) ++X;
    }
    return X;
  }

  // apply X missegregation events between parent P and child C
  inline void missegregate_between(Agent& P, Agent& C, int X, int agent_id, int step){
    if (X <= 0) return;

    // snapshot of parent's pre-division counts
    int cum[23]; cum[0]=0;
    int N=0;
    for (int j=0; j<22; ++j){ N += (int)P.karyotype[j]; cum[j+1]=N; }
    if (N <= 0) return;

    for (int e=0; e<X; ++e){
      // pick a copy index in [0..N-1]
      uint32_t pick_u = rng.priority_bits(agent_id, step, 1000u + (uint64_t)e);
      int pick = (int)(pick_u % (uint32_t)N);

      // map to chromosome j (linear scan is fine for 22)
      int j=0; while (pick >= cum[j+1]) ++j;

      // random direction: which daughter gains?
      bool daughterGains = (rng.priority_bits(agent_id, step, 2000u + (uint64_t)e) & 1u) != 0u;

      if (daughterGains){
        if (P.karyotype[j] > 0){ P.karyotype[j] -= 1; C.karyotype[j] += 1; }
        else if (C.karyotype[j] > 0){ C.karyotype[j] -= 1; P.karyotype[j] += 1; }
      } else {
        if (C.karyotype[j] > 0){ C.karyotype[j] -= 1; P.karyotype[j] += 1; }
        else if (P.karyotype[j] > 0){ P.karyotype[j] -= 1; C.karyotype[j] += 1; }
      }
    }

  }

  inline int pick_empty_neighbor_from_grid_t(int x,int y, uint32_t r4) const {
    static const int dx[4]={1,-1,0,0}, dy[4]={0,0,1,-1};
    int start = int(r4 & 3u);
    for (int k=0;k<4;k++){
      int dir = (start + k) & 3;
      int nx=x+dx[dir], ny=y+dy[dir];
      if ((unsigned)nx < (unsigned)W && (unsigned)ny < (unsigned)H){
        int c = idx(nx,ny);
        if (grid_t[c] == -1) return c;
      }
    }
    return -1;
  }

  // NEW: biased empty-neighbor picker. weights w[4] correspond to {+x,-x,+y,-y}.
  inline int pick_empty_neighbor_biased(int x,int y, uint32_t r4, const float w[4]) const {
    static const int dx[4]={1,-1,0,0}, dy[4]={0,0,1,-1};
    int order[4] = {0,1,2,3};
    float s[4];
    for (int d=0; d<4; ++d){
      uint32_t bits = (r4 >> (d*8)) & 0xffu; // tiny jitter to break ties
      s[d] = w[d] + (float)bits * 1e-6f;
    }
    for (int a=0; a<3; ++a){
      int best=a;
      for (int b=a+1; b<4; ++b) if (s[order[b]] > s[order[best]]) best=b;
      if (best!=a){ int tmp=order[a]; order[a]=order[best]; order[best]=tmp; }
    }
    for (int k=0; k<4; ++k){
      int dir = order[k]; if (s[dir] <= 0.f) continue;
      int nx=x+dx[dir], ny=y+dy[dir];
      if ((unsigned)nx < (unsigned)W && (unsigned)ny < (unsigned)H){
        int c = idx(nx,ny); if (grid_t[c] == -1) return c;
      }
    }
    return pick_empty_neighbor_from_grid_t(x,y,r4); // fallback
  }

  // Biased occupied-neighbor picker. weights w[4] = {+x,-x,+y,-y}.
  // Returns cell index to swap with, or -1 if none eligible.
  inline int pick_occupied_neighbor_biased(int x,int y, uint32_t r4, const float w[4]) const {
    static const int dx[4]={1,-1,0,0}, dy[4]={0,0,1,-1};
    int order[4] = {0,1,2,3};
    float s[4];
    for (int d=0; d<4; ++d){
      uint32_t bits = (r4 >> (d*8)) & 0xffu;     // tiny jitter to break ties
      s[d] = w[d] + (float)bits * 1e-6f;
    }
    // sort by weight desc
    for (int a=0; a<3; ++a){
      int best=a;
      for (int b=a+1; b<4; ++b) if (s[order[b]] > s[order[best]]) best=b;
      if (best!=a){ int tmp=order[a]; order[a]=order[best]; order[best]=tmp; }
    }
    // pick first eligible occupied neighbor (we only allow swapping with Consumers)
    for (int k=0; k<4; ++k){
      int dir = order[k]; if (s[dir] <= 0.f) continue;
      int nx = x + dx[dir], ny = y + dy[dir];
      if ((unsigned)nx < (unsigned)W && (unsigned)ny < (unsigned)H){
        int c = idx(nx,ny);
        int idn = grid_t[c];
        if (idn != -1 && agents[idn].type == Type::Consumer) return c; // vessels/barriers impervious
      }
    }
    return -1;
  }


  static inline void try_claim(std::atomic<uint64_t>& cell_key, uint64_t my_key){
    uint64_t cur = cell_key.load(std::memory_order_relaxed);
    while (my_key > cur){
      if (cell_key.compare_exchange_weak(cur, my_key,
                                         std::memory_order_acq_rel,
                                         std::memory_order_relaxed)) break;
    }
  }

  void reset_per_step(){
#pragma omp parallel for schedule(static)
    for (int c=0;c<C;c++){
      claims_move[c].store(0ull, std::memory_order_relaxed);
      claims_div [c].store(0ull, std::memory_order_relaxed);
      claims_swap[c].store(0ull, std::memory_order_relaxed);
      grid_next[c] = -1;
    }
#pragma omp parallel for schedule(static)
    for (int i=0;i<(int)moved.size();++i){ moved[i] = 0; intents[i] = Intent{0,0,0,0,0}; }
    std::fill(cons_mask.begin(), cons_mask.end(), 0);
    std::fill(prod_mask.begin(), prod_mask.end(), 0);
  }

  int alloc_agent_id(){
    if (!free_ids.empty()){ int id = free_ids.back(); free_ids.pop_back(); return id; }
    agents.push_back(Agent{}); moved.push_back(0); intents.push_back(Intent{0,0,0,0,0}); return (int)agents.size()-1;
  }

  // --- Seeding APIs ---
  // NEW: set diploid if karyotype is all zeros (does nothing otherwise)
  inline void ensure_diploid_if_zero(Agent& A){
    int s = 0; for (int j=0;j<22;++j) s += (int)A.karyotype[j];
    if (s == 0) for (int j=0;j<22;++j) A.karyotype[j] = 2;
  }

  void seed_producers(const std::vector<int>& cells, const Genome& gProd){
    for (int c : cells){ if (c<0 || c>=C) continue; if (grid_t[c] != -1) continue; int id = alloc_agent_id(); auto &A = agents[id]; A.x=c%W; A.y=c/W; A.alive=1; A.type=Type::Producer; A.subtype=0; A.g=gProd; grid_t[c]=id; }
  }
  void seed_consumers(const std::vector<int>& cells, const Genome& gCons, uint16_t subtype=0){
    for (int c : cells){ if (c<0 || c>=C) continue; if (grid_t[c] != -1) continue; int id = alloc_agent_id(); auto &A = agents[id]; A.x=c%W; A.y=c/W; A.alive=1; A.type=Type::Consumer; A.subtype=subtype; A.g=gCons; ensure_diploid_if_zero(A); grid_t[c]=id; }
  }

  // NEW: seed neutral/barrier cells from a list of linear cell indices
  void seed_neutrals(const std::vector<int>& cells){
    for (int c : cells){ if (c<0 || c>=C) continue; if (grid_t[c] != -1) continue;
    int id = alloc_agent_id(); auto &A = agents[id];
    A.x = c % W; A.y = c / W; A.alive = 1; A.type = Type::Neutral; A.subtype = 0;
    grid_t[c] = id;
    }
  }

  void init_population_random(int N0, unsigned seed, float producer_frac, int consumer_radius,
                              const Genome& gProd, const Genome& gCons){
    std::vector<int> cells(C); std::iota(cells.begin(), cells.end(), 0);
    std::mt19937_64 mt(seed);
    std::shuffle(cells.begin(), cells.end(), mt);

    agents.reserve(N0 + C/10); moved.reserve(N0 + C/10); intents.reserve(N0 + C/10);

    int nP = (int)std::round(producer_frac * (float)C);
    nP = std::max(0, std::min(nP, std::min(C, N0)));
    for (int i=0;i<nP;i++){ int c = cells[i]; int id = alloc_agent_id(); auto &A = agents[id]; A.x=c%W; A.y=c/W; A.alive=1; A.type=Type::Producer; A.subtype=0; A.g=gProd; grid_t[c]=id; }

    const int cx=W/2, cy=H/2; const int R2 = consumer_radius*consumer_radius; std::vector<int> disk_cells; disk_cells.reserve((size_t)(3.1416*consumer_radius*consumer_radius)+128);
    for (int y=std::max(0, cy-consumer_radius); y<=std::min(H-1, cy+consumer_radius); ++y){
      for (int x=std::max(0, cx-consumer_radius); x<=std::min(W-1, cx+consumer_radius); ++x){ int dx=x-cx, dy=y-cy; if (dx*dx+dy*dy<=R2){ int c=idx(x,y); if (grid_t[c]==-1) disk_cells.push_back(c); }}
    }
    std::shuffle(disk_cells.begin(), disk_cells.end(), mt);
    int remaining = N0 - nP; int nC = std::max(0, std::min((int)disk_cells.size(), remaining));
    for (int i=0;i<nC;i++){ int c=disk_cells[i]; int id=alloc_agent_id(); auto &A=agents[id]; A.x=c%W; A.y=c/W; A.alive=1; A.type=Type::Consumer; A.subtype=0; A.g=gCons; ensure_diploid_if_zero(A); grid_t[c]=id; }
  }

  // Default: normals ~60% of grid; cancer packed in small central radius.
  // normal_occ = fraction of total cells targeted for normal consumers (0..1)
  // tumor_radius_frac = radius as fraction of min(W,H) (e.g. 0.06 => 6%)
  // tumor_density = fraction of cells in tumor disk to fill with cancer (0..1)
  // If producer_frac > 0, producers are seeded first at that global fraction.
  void init_population_spheroid(float normal_occ,
                                float tumor_radius_frac,
                                float tumor_density,
                                unsigned seed,
                                const Genome& gProd,
                                const Genome& gNormal,
                                const Genome& gCancer,
                                float producer_frac = 0.0f,
                                uint16_t normal_subtype = 0,
                                uint16_t cancer_subtype = 1)
  {
    std::mt19937_64 mt(seed);

    // 0) Shuffle a global cell list
    std::vector<int> cells(C); std::iota(cells.begin(), cells.end(), 0);
    std::shuffle(cells.begin(), cells.end(), mt);

    // 1) Optional producers (seeded first, anywhere)
    int nP = std::max(0, std::min(C, (int)std::lround(producer_frac * (float)C)));
    for (int i=0; i<nP && i<C; ++i){
      int c = cells[i];
      if (grid_t[c] != -1) continue;
      int id = alloc_agent_id();
      auto &A = agents[id];
      A.x = c % W; A.y = c / W; A.alive = 1;
      A.type = Type::Producer; A.subtype = 0; A.g = gProd;
      grid_t[c] = id;
    }

    // 2) Tumor disk (cancer) centered
    const int cx = W/2, cy = H/2;
    const int R  = std::max(1, (int)std::lround(tumor_radius_frac * (float)std::min(W,H)));
    const int R2 = R*R;

    std::vector<int> tumor_cells; tumor_cells.reserve((size_t)(3.15 * R * R) + 64);
    for (int y = std::max(0, cy - R); y <= std::min(H-1, cy + R); ++y){
      for (int x = std::max(0, cx - R); x <= std::min(W-1, cx + R); ++x){
        int dx = x - cx, dy = y - cy;
        if (dx*dx + dy*dy <= R2){
          int c = y*W + x;
          if (grid_t[c] == -1) tumor_cells.push_back(c);
        }
      }
    }
    std::shuffle(tumor_cells.begin(), tumor_cells.end(), mt);
    size_t nCancer = (size_t)std::llround(tumor_density * (double)tumor_cells.size());
    nCancer = std::min(nCancer, tumor_cells.size());
    for (size_t i=0; i<nCancer; ++i){
      int c = tumor_cells[i];
      int id = alloc_agent_id();
      auto &A = agents[id];
      A.x = c % W; A.y = c / W; A.alive = 1;
      A.type = Type::Consumer; A.subtype = cancer_subtype; A.g = gCancer; ensure_diploid_if_zero(A);
      grid_t[c] = id;
    }

    // 3) Normals outside the tumor disk up to target occupancy
    const int targetNormals = std::max(0, std::min(C, (int)std::lround(normal_occ * (float)C)));
    // gather empty non-tumor cells
    std::vector<int> empty_non_tumor; empty_non_tumor.reserve(C);
    for (int y=0; y<H; ++y){
      int dy = y - cy;
      for (int x=0; x<W; ++x){
        int dx = x - cx;
        int c = y*W + x;
        if (grid_t[c] != -1) continue;
        if (dx*dx + dy*dy <= R2) continue; // keep tumor disk cancer-dominated
        empty_non_tumor.push_back(c);
      }
    }
    std::shuffle(empty_non_tumor.begin(), empty_non_tumor.end(), mt);

    // we may already have some normals (0 here), but compute the capacity needed
    int current_normals = 0;
    // (if you ever seed normals earlier, count them here to avoid overshoot)
    int need_normals = std::max(0, targetNormals - current_normals);
    int to_seed = std::min(need_normals, (int)empty_non_tumor.size());
    for (int i=0; i<to_seed; ++i){
      int c = empty_non_tumor[i];
      int id = alloc_agent_id();
      auto &A = agents[id];
      A.x = c % W; A.y = c / W; A.alive = 1;
      A.type = Type::Consumer; A.subtype = normal_subtype; A.g = gNormal; ensure_diploid_if_zero(A);
      grid_t[c] = id;
    }
  }


  void build_rd_masks() {
    const size_t n = agents.size();
#pragma omp parallel for schedule(static)
    for (int i=0;i<(int)n;i++){
      const Agent& A = agents[i]; if (!A.alive) continue; const int c = idx(A.x, A.y);
      if (A.type == Type::Consumer) cons_mask[c] = 1; else if (A.type == Type::Producer) prod_mask[c] = 1;
    }
  }

  inline void build_rd_vectors() {
    cons_idx.clear(); cons_rate.clear(); cons_Km.clear();
    prod_mask.assign((size_t)C, 0);

    cons_idx.reserve(agents.size());
    cons_rate.reserve(agents.size());
    cons_Km.reserve(agents.size());

    for (const auto& A : agents){
      if (!A.alive) continue;
      const int c = idx(A.x, A.y);
      if (A.type == Type::Consumer){
        cons_idx.push_back(c);
        float vmax = A.g.consume_rate* consume_scale;
        if (vmax < 0.f) vmax = 0.f;
        cons_rate.push_back(vmax);
        cons_Km.push_back( (A.g.mm_Km > 0.f) ? A.g.mm_Km : rd_mm_Km );
      } else if (A.type == Type::Producer){
        prod_mask[c] = 1;
      }
    }
  }


  static inline void turbo_rgba(float t, uint8_t& R, uint8_t& G, uint8_t& B, uint8_t& A){
    if (t < 0.f) t = 0.f; else if (t > 1.f) t = 1.f; float t2=t*t, t3=t2*t, t4=t3*t, t5=t4*t;
    float r = 0.13572138f + 4.61539260f*t - 42.66032258f*t2 + 132.13108234f*t3 - 152.94239396f*t4 + 59.28637943f*t5;
    float g = 0.09140261f + 2.19418839f*t +  4.84296658f*t2 -  14.18503333f*t3 +   4.27729857f*t4 +  2.82956604f*t5;
    float b = 0.10667330f + 12.64194608f*t - 60.58204836f*t2 + 110.36276771f*t3 -  62.66270605f*t4 + 13.28201397f*t5;
    auto to8 = [](float x)->uint8_t{ if (x<0.f) x=0.f; else if (x>1.f) x=1.f; return (uint8_t)std::lrintf(x*255.f); };
    R = to8(r); G = to8(g); B = to8(b); A = 255;
  }

  // Choose color for an agent (RGBA)
  inline void color_for_agent(const Agent& A, uint8_t& r,uint8_t& g,uint8_t& b,uint8_t& a) const {
    a = 255;
    switch (A.type){
    case Type::Producer: r=255; g=50;  b=50;  return;
    case Type::Neutral:  r=50;  g=200; b=50;  return;
    case Type::Consumer:
    default: {
      // ideally return to parameterize this later
      // Hard lock: subtype 0 always blue
      if (A.subtype == 0) { r = 0; g = 0; b = 255; return; }

      // Otherwise use karyotype coloring so missegregations show up
      if (!karyotype_palette.empty()){
        const auto rgb = io::pick_karyotype_color(A, karyotype_palette);
        r = rgb[0]; g = rgb[1]; b = rgb[2];
        return;
      }

      // Fallbacks if no karyotype palette was provided
      if (!consumer_palette.empty()){
        const size_t idx = (size_t)(A.subtype % consumer_palette.size());
        r = consumer_palette[idx][0]; g = consumer_palette[idx][1]; b = consumer_palette[idx][2];
      } else {
        r = 50; g = 50; b = 255;
      }
      return;
    }

    }
  }

  void render_types_rgb(std::vector<uint8_t>& out) const {
    out.assign((size_t)C*4, 255);
    for (int c=0;c<C;++c){ int id = grid_t[c]; if (id<0 || !agents[id].alive) continue; uint8_t r=0,g=0,b=0,a=255; color_for_agent(agents[id], r,g,b,a); size_t j=(size_t)c*4; out[j]=r; out[j+1]=g; out[j+2]=b; out[j+3]=a; }
  }

  void render_rd_rgba(std::vector<uint8_t>& out){
    std::vector<float> buf((size_t)C); rd->download(buf); out.assign((size_t)C*4, 255);
    const float inv = (rd_producer_value > 0.f) ? (1.0f / rd_producer_value) : 0.f;
    for (size_t i=0;i<buf.size(); ++i){ float t = buf[i] * inv; uint8_t r,g,b,a; turbo_rgba(t, r, g, b, a); size_t j = i*4; out[j+0]=r; out[j+1]=g; out[j+2]=b; out[j+3]=a; }
  }

  void step(int t){
    reset_per_step();

#pragma omp parallel for schedule(static)
    for (int i=0;i<(int)agents.size();++i){
      Agent& A = agents[i];
      if (!A.alive) continue;
      // Make non-consumers (Producers, Neutrals) inert: no die/move/divide logic
      if (A.type != Type::Consumer){ intents[i] = Intent{0,0,0,0,0}; continue; }
      // burn in before cancer starts doing stuff (hack - must make proper)
      //if(t<5000 & A.subtype==1){ intents[i] = Intent{0,0,0,0,0}; continue; }

      // Local O2 for MM (use last step's steady-state field)
      float O = 0.f;
      if (!rd_field_host.empty()){
        const int c = idx(A.x, A.y);
        O = rd_field_host[(size_t)c];
        if (O < 0.f) O = 0.f;
      }
      const float Km_div = (A.g.mm_Km > 0.f) ? A.g.mm_Km : rd_mm_Km;                // growth/division MM50
      const float Km_die = (rd_mm_Km_die > 0.f) ? rd_mm_Km_die : Km_div;

      // MM death & birth (Vmax = p_die / p_divide). Move unchanged.
      float p_die_eff = abm_dt_days*A.g.p_die    * (1.f-O/(Km_die + O + 1e-20f));
      float p_mov_eff = A.g.p_move;
      // NEW: scale move probability by local bias magnitude (recommended fields normalized to [0,1])
      if (!bias_x.empty() && !bias_y.empty()){
        const int c0 = idx(A.x, A.y);
        float bx = bias_x[(size_t)c0], by = bias_y[(size_t)c0];
        float mag = std::sqrt(bx*bx + by*by);
        p_mov_eff *= std::min(1.0f, mag);
      }
      float p_div_eff = abm_dt_days*A.g.p_divide * (O / (Km_div + O + 1e-20f));

      double u = rng.uniform(i, t, 0); if (u < p_die_eff){ intents[i].die = 1; continue; }
      u = rng.uniform(i, t, 1); if (u < p_mov_eff){ intents[i].move = 1; intents[i].dir  = (uint8_t)(rng.u64(i, t, 2) & 3ull); }
      u = rng.uniform(i, t, 3); if (u < p_div_eff) intents[i].divide = 1;
    }


#pragma omp parallel for schedule(static)
    for (int i=0;i<(int)agents.size();++i){
      Agent& A = agents[i]; if (!A.alive || intents[i].die || !intents[i].move) continue;
      uint32_t r4 = (uint32_t)rng.u64(i, t, 4);

      // First preference: empty neighbor (biased by local vector field if available)
      int empty_target = -1;
      if (!bias_x.empty() && !bias_y.empty()){
        const int c0 = idx(A.x, A.y);
        float bx = bias_x[(size_t)c0], by = bias_y[(size_t)c0];
        float w[4] = {0.f,0.f,0.f,0.f}; // {+x,-x,+y,-y}
        float ax = std::fabs(bx), ay = std::fabs(by);
        w[0] = ax; w[1] = ax;   // equal left/right weight
        w[2] = ay; w[3] = ay;   // equal up/down weight
        empty_target = pick_empty_neighbor_biased(A.x, A.y, r4, w);
      } else {
        empty_target = pick_empty_neighbor_from_grid_t(A.x, A.y, r4);
      }
      if (empty_target >= 0){
        uint32_t pr = rng.priority_bits(i, t, 5);
        uint64_t key = make_key(pr, (uint32_t)i);
        try_claim(claims_move[empty_target], key);
        continue;
      }

      // If no empty site, try biased swap
      if (p_swap > 0.f){
        double u = rng.uniform(i, t, 50);
        if (u < p_swap){
          int occ_target = -1;
          if (!bias_x.empty() && !bias_y.empty()){
            const int c0 = idx(A.x, A.y);
            float bx = bias_x[(size_t)c0], by = bias_y[(size_t)c0];
            float ax = std::fabs(bx), ay = std::fabs(by);
            float w[4] = {ax, ax, ay, ay};     // {+x,-x,+y,-y} → equal within axis
            occ_target = pick_occupied_neighbor_biased(A.x, A.y, r4, w);
          }
          // Fallback: original pseudo-random scan if bias yields none
          if (occ_target < 0){
            static const int dx[4]={1,-1,0,0}, dy[4]={0,0,1,-1};
            int start = int(r4 & 3u);
            for (int k=0;k<4;k++){
              int dir = (start + k) & 3;
              int nx=A.x+dx[dir], ny=A.y+dy[dir];
              if ((unsigned)nx < (unsigned)W && (unsigned)ny < (unsigned)H){
                int c = idx(nx, ny);
                int idn = grid_t[c];
                if (idn != -1 && agents[idn].type == Type::Consumer){ occ_target = c; break; }
              }
            }
          }
          if (occ_target >= 0){
            uint32_t pr = rng.priority_bits(i, t, 51);
            uint64_t key = make_key(pr, (uint32_t)i);
            try_claim(claims_swap[occ_target], key);
          }
        }
      }

    }


#pragma omp parallel for schedule(static)
    for (int c=0;c<C;c++){
      uint64_t k = claims_move[c].load(std::memory_order_acquire);
      if (grid_t[c] == -1 && k){ int win = winner_from_key(k); if (win >= 0 && win < (int)agents.size() && agents[win].alive && !intents[win].die){ grid_next[c] = win; moved[win] = 1; agents[win].x = c % W; agents[win].y = c / W; }}
    }

#pragma omp parallel for schedule(static)
    for (int c=0;c<C;c++){
      uint64_t k = claims_swap[c].load(std::memory_order_acquire);
      if (!k) continue;
      int win = winner_from_key(k);
      int occ = grid_t[c];

      // Validate winner & occupant
      if (occ != -1 && win >= 0 && win < (int)agents.size()){
        Agent& mover = agents[win];
        if (mover.alive && intents[win].move && !intents[win].die && !moved[win]){
          Agent& occup = agents[occ];
          if (occup.alive && !intents[occ].die && !moved[occ] && occup.type == Type::Consumer){
            const int orig_cell = idx(mover.x, mover.y);
            if (grid_next[c] == -1 && grid_next[orig_cell] == -1){
              // Execute swap: mover -> c, occupant -> mover's original cell
              grid_next[c]         = win;
              grid_next[orig_cell] = occ;

              // Update positions (use grid width, not Agent variable)
              mover.x = c % this->W;          mover.y = c / this->W;
              occup.x = orig_cell % this->W;  occup.y = orig_cell / this->W;

              moved[win] = 1;  moved[occ] = 1;
            }
          }
        }

      }
    }

#pragma omp parallel for schedule(static)
    for (int c=0;c<C;c++){
      int prev = grid_t[c];
      if (prev != -1){
        Agent& A = agents[prev];
        if (A.alive && !intents[prev].die && !moved[prev]){
          grid_next[c] = prev;
        }
      }
    }


    for (int i=0;i<(int)agents.size();++i){ if (intents[i].die && agents[i].alive){ agents[i].alive = 0; free_ids.push_back(i); } }

#pragma omp parallel for schedule(static)
    for (int i=0;i<(int)agents.size();++i){
      Agent& A = agents[i]; if (!A.alive || moved[i] || !intents[i].divide) continue; uint32_t r4 = rng.priority_bits(i, t, 6); int target = pick_empty_neighbor_from_grid_t(A.x, A.y, r4);
      if (target >= 0){ uint32_t pr = rng.priority_bits(i, t, 7); uint64_t key = make_key(pr, (uint32_t)i); try_claim(claims_div[target], key); }
    }

    struct Birth { int cell; int parent; };
    int nthreads = 1;
#pragma omp parallel
{
#pragma omp single nowait
{ nthreads = omp_get_num_threads(); }
}
std::vector<std::vector<Birth>> per_thread_births(nthreads);

#pragma omp parallel for schedule(static)
for (int c=0;c<C;c++){
  uint64_t k = claims_div[c].load(std::memory_order_acquire); if (!k) continue; int parent = winner_from_key(k);
  if (grid_t[c] == -1 && grid_next[c] == -1 && parent >=0 && parent < (int)agents.size() && agents[parent].alive && !moved[parent] && intents[parent].divide){
    int tid = omp_get_thread_num(); per_thread_births[tid].push_back({c,parent});
  }
}

std::vector<Birth> births; size_t total = 0; for (int tix=0;tix<nthreads;tix++) total += per_thread_births[tix].size(); births.reserve(total);
for (int tix=0;tix<nthreads;tix++) births.insert(births.end(), per_thread_births[tix].begin(), per_thread_births[tix].end());
for (const auto& b : births){
  const int pid = b.parent;
  const int cid = alloc_agent_id();
  Agent& P = agents[pid];          // parent (mutable: we’ll adjust its karyotype)
  Agent& C = agents[cid];          // child
  // clone parent state into child
  C = P;
  C.x = b.cell % W;
  C.y = b.cell / W;
  C.alive = 1;
  moved[cid] = 0;
  intents[cid] = Intent{0,0,0,0,0};
  grid_next[b.cell] = cid;
  // ----- missegregation (implementation stage) -----
  // total chromosome copies across autosomes in the *parent pre-division* snapshot
  int N = 0; for (int j = 0; j < 22; ++j) N += (int)P.karyotype[j];
  // draw number of events: X ~ Binomial(N, P.g.p_mis)
  const float p_mis = P.g.p_mis;
  const int X = small_binomial(N, p_mis, rng, /*agent_id*/pid, /*step*/t, /*stream_base*/500u);
  // allocate X events among N copies, moving ±1 between P and C
  if (X > 0) missegregate_between(P, C, X, /*agent_id*/pid, /*step*/t);
}

grid_t.swap(grid_next);

//build_rd_masks();
//if (rd) rd->update_dense(cons_mask, rd_consume_frac, prod_mask, rd_producer_value, /*ticks=*/rd_ticks_per_step);
build_rd_vectors();
if (rd) rd->update_sparse_mm_until(cons_idx, cons_rate, cons_Km, prod_mask,
    rd_producer_value, /*tol_rel*/ rd_tol, /*max_iter*/ rd_max_iter);
if (rd) { rd_field_host.resize((size_t)C); rd->download(rd_field_host); }

//if (rd) rd->update_sparse_mm(cons_idx, cons_rate, prod_mask, rd_producer_value, rd_mm_Km, rd_ticks_per_step);
//if (rd) rd->update_sparse(cons_idx, cons_rate, prod_mask, rd_producer_value, rd_ticks_per_step);

if (snapshot_every > 0 && ((t % snapshot_every) == 0)){
  io::ensure_dir(out_dir);
  std::vector<uint8_t> img_types, img_rd;
  render_types_rgb(img_types);
  render_rd_rgba(img_rd);
  if (snapshot_types){ char p1[512]; std::snprintf(p1, sizeof(p1), "%s/types_t%04d.ppm", out_dir.c_str(), t); io::write_ppm(p1, (unsigned)W, (unsigned)H, img_types); }
  if (snapshot_rd){    char p2[512]; std::snprintf(p2, sizeof(p2), "%s/rd_t%04d.ppm",    out_dir.c_str(), t); io::write_ppm(p2, (unsigned)W, (unsigned)H, img_rd); }
  if (snapshot_rd_csv){
    char p3[512];
    std::snprintf(p3, sizeof(p3), "%s/rd_t%04d.csv", out_dir.c_str(), t);
    io::write_csv_rd(p3, W, H, rd_field_host);
  }
  if (snapshot_cells_csv){
    char p4[512];
    std::snprintf(p4, sizeof(p4), "%s/cells_t%04d.csv", out_dir.c_str(), t);
    io::write_csv_cells(p4, agents);
  }

}
  }

  uint64_t checksum_grid() const {
    const unsigned long long FNV_OFFSET = 1469598103934665603ull;
    const unsigned long long FNV_PRIME  = 1099511628211ull;
    unsigned long long h = FNV_OFFSET;
    for (int c=0;c<C;c++){
      uint32_t v = (uint32_t)(grid_t[c] + 1);
      h ^= (unsigned char)(v & 0xFF); h *= FNV_PRIME;
      h ^= (unsigned char)((v>>8) & 0xFF);   h *= FNV_PRIME;
      h ^= (unsigned char)((v>>16)& 0xFF);   h *= FNV_PRIME;
      h ^= (unsigned char)((v>>24)& 0xFF);   h *= FNV_PRIME;
    }
    return h;
  }
};
