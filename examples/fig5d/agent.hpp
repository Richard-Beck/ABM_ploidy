#pragma once
#include <cstdint>
#include <cstddef>
#include <array>

// ---------------- RNG (deterministic, thread-safe by construction) ----------------
struct DeterministicRNG {
  uint64_t seed = 0x12345678abcdef00ull;
  static inline uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
  }
  inline uint64_t u64(uint64_t agent, uint64_t step, uint64_t stream=0) const {
    return splitmix64(seed ^ (agent<<32) ^ step ^ (stream * 0x9e3779b97f4a7c15ull));
  }
  inline double uniform(uint64_t agent, uint64_t step, uint64_t stream=0) const {
    return (u64(agent,step,stream) >> 11) * (1.0/9007199254740992.0); // [0,1)
  }
  inline uint32_t priority_bits(uint64_t agent, uint64_t step, uint64_t stream=0) const {
    return (uint32_t)u64(agent, step, stream);
  }
};

// ---------------- Agent model ----------------
enum class Type : uint8_t { Producer=0, Consumer=1, Neutral=2 };

struct Genome {
  // Rates are specified per DAY (scaled to per-step elsewhere)
  float p_die    = 0.01f;      // day^-1 (max death rate)
  float p_move   = 0.30f;      // probability per ABM step (dimensionless)
  float p_divide = 0.02f;      // day^-1 (max growth rate, α)
  float p_mis    = 0.00f;      // per chromosome copy (q)
  float consume_rate = 0.10f;  // mM/day (Vmax)
  float mm_Km    = 0.00625f;   // mM (consumption/birth/death Michaelis–Menten Km)
  float mm_Km_die    = 0.003125f;
};


struct Agent {
  int x=0, y=0;
  Type type = Type::Neutral;
  uint16_t subtype = 0;                   // arbitrary user-defined subtype for visualization/logic
  Genome g;
  uint8_t alive = 1;
  uint32_t rng_salt = 0; // reserved
  std::array<uint8_t,22> karyotype{};     // 22 autosomes, 0..15 valid; copy-on-birth is trivial
};

struct Intent {
  uint8_t die:1; uint8_t move:1; uint8_t divide:1; uint8_t _pad:5;
  uint8_t dir; // 0..3
};