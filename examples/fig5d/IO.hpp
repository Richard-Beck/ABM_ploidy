#pragma once
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <cstdio>
#include <array>
#include "rd_gpu.hpp"
#include "agent.hpp"
#include "json.hpp"           // nlohmann single-header JSON (put json.hpp next to sources)
#include <unordered_map>

namespace io {

// -------- filesystem helpers --------
static inline bool file_exists(const std::string& p){ return std::filesystem::exists(p); }
static inline void ensure_dir(const std::string& d){ std::error_code ec; std::filesystem::create_directories(d, ec); }

// -------- PPM writers --------
static inline void write_ppm(const std::string& path, unsigned W, unsigned H,
                                   const std::vector<uint8_t>& img){
  std::ofstream file(path, std::ios::binary);
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file << "P6\n" << W << " " << H << "\n255\n";
  for (size_t i = 0; i < img.size(); i += 4)
    file.write(reinterpret_cast<const char*>(img.data() + i), 3);
  file.close();
}

//csv writers
// CSV: oxygen field as (x,y,conc)
static inline void write_csv_rd(const std::string& path, int W, int H,
                                const std::vector<float>& field){
  std::ofstream f(path);
  if (!f.good()){ std::fprintf(stderr, "CSV write failed %s\n", path.c_str()); return; }
  f << "x,y,conc\n";
  for (int y=0; y<H; ++y){
    for (int x=0; x<W; ++x){
      size_t c = (size_t)y*W + (size_t)x;
      float v = (c < field.size() ? field[c] : 0.f);
      f << x << "," << y << "," << v << "\n";
    }
  }
}

// helper to stringify Agent::Type
static inline const char* type_name(Type t){
  switch(t){
  case Type::Producer: return "Producer";
  case Type::Consumer: return "Consumer";
  case Type::Neutral:  return "Neutral";
  default:             return "Unknown";
  }
}

// CSV: alive cells as (x,y,type,subtype)
static inline void write_csv_cells(const std::string& path,
                                   const std::vector<Agent>& agents){
  std::ofstream f(path);
  if (!f.good()){ std::fprintf(stderr, "CSV write failed %s\n", path.c_str()); return; }
  f << "x,y,type,subtype\n";
  for (const auto& A : agents){
    if (!A.alive) continue;
    f << A.x << "," << A.y << "," << type_name(A.type) << "," << (int)A.subtype << "\n";
  }
}


// -------- Boundary helpers --------
static inline rd::Boundary boundary_from_string(const std::string& s){
  if (s=="wrap" || s=="periodic") return rd::Boundary::Wrap;
  if (s=="clamp" || s=="dirichlet") return rd::Boundary::Clamp;
  return rd::Boundary::Reflect;
}
static inline std::string boundary_name(rd::Boundary b){
  switch (b){ case rd::Boundary::Wrap: return "wrap"; case rd::Boundary::Clamp: return "clamp"; default: return "reflect"; }
}

// -------- color parsing --------
// hash 22-length karyotype into a stable 32-bit value
static inline uint32_t hash_karyotype(const Agent& A){
  uint32_t h = 2166136261u; // FNV-1a
  for (int j=0;j<22;++j){
    h ^= (uint32_t)A.karyotype[j];
    h *= 16777619u;
  }
  return h;
}

// pick palette color based on karyotype hash
static inline std::array<uint8_t,3> pick_karyotype_color(const Agent& A,
                                                         const std::vector<std::array<uint8_t,3>>& pal)
{
  if (pal.empty()) return {200,200,200};
  uint32_t h = hash_karyotype(A);
  return pal[h % pal.size()];
}


static inline std::array<uint8_t,3> parse_rgb(const nlohmann::json& v, const std::array<uint8_t,3>& def){
  try{
    if (v.is_string()){
      std::string s = v.get<std::string>();
      if (s.size()==7 && s[0]=='#'){
        auto hex = [&](char c)->int{ if(c>='0'&&c<='9') return c-'0'; c|=32; if(c>='a'&&c<='f') return 10+(c-'a'); return 0; };
        int r = (hex(s[1])<<4) | hex(s[2]);
        int g = (hex(s[3])<<4) | hex(s[4]);
        int b = (hex(s[5])<<4) | hex(s[6]);
        return { (uint8_t)r,(uint8_t)g,(uint8_t)b };
      }
    } else if (v.is_array() && v.size()>=3){
      int r=v[0].get<int>(), g=v[1].get<int>(), b=v[2].get<int>();
      r = std::max(0,std::min(255,r)); g = std::max(0,std::min(255,g)); b = std::max(0,std::min(255,b));
      return { (uint8_t)r,(uint8_t)g,(uint8_t)b };
    }
  } catch(...){}
  return def;
}

// -------- Params --------
struct SimParams {
  // grid & steps
  int W=1000, H=1000, steps=200, N0=300000; uint64_t seed=42;
  // genomes
  Genome producerGenome{0.f,0.f,0.f};
  Genome consumerGenome{0.01f,0.30f,0.02f};
  std::unordered_map<uint16_t, Genome> consumer_genome_by_subtype;
  // random init fallbacks
  float producer_frac=0.01f; int consumer_radius=20;
  // RD
  float sigma=1.5f; int substeps=1; rd::Boundary bc=rd::Boundary::Reflect; int device=0;
  float consume_frac=0.10f; float producer_value=0.056f; float rd_init=0.0f; int rd_ticks_per_step=100;
  float mm_Km = 0.00625f;         // mM (global fallback if per-genome not set)
  float mm_Km_die = 0.003125f;         // mM (global fallback if per-genome not set)
  // Physical units & scheduling
  float D_mm2_per_day = 86.4f;    // Oxygen diffusion coefficient (mm^2/day)
  float dx_mm = 0.02f;            // Grid cell size (mm) [20 μm]
  float abm_hours_per_step = 12.0f; // ABM step length (hours)

  float rd_tol = 1e-3f;      // NEW
  int   rd_max_iter = 1000;  // NEW
  float p_swap = 0.5f;
  // output
  std::string out_dir = "out"; bool snapshot_types=true; bool snapshot_rd=true; int snapshot_every=1;
  bool rd_csv=false, cells_csv=false;   // NEW
  // optional inputs in JSON
  std::string input_producers_file=""; std::string input_consumers_file=""; std::string input_tensor_file="";
  std::string input_neutrals_file=""; // NEW: path to neutral/barrier cells (points)
  struct ConsumerGroup{ std::string file; int subtype=0; };
  std::vector<ConsumerGroup> consumer_groups; // optional fine-grained seeding
  // visuals
  std::vector<std::array<uint8_t,3>> consumer_palette = { {50,50,255}, {255,50,255} };
  std::vector<std::array<uint8_t,3>> karyotype_palette = {
    // NEW: 10 visually distinct colors (Tableau-10–like)
    {31,119,180},{255,127,14},{44,160,44},{214,39,40},{148,103,189},
    {140,86,75},{227,119,194},{127,127,127},{188,189,34},{23,190,207}
  };

};

static inline double get_number_default(const nlohmann::json& j, const char* key, double def){
  if (j.contains(key) && j[key].is_number()) return j[key].get<double>();
  return def;
}

static inline int get_int_default(const nlohmann::json& j, const char* key, int def){
  if (j.contains(key) && j[key].is_number_integer()) return j[key].get<int>();
  if (j.contains(key) && j[key].is_number()) return (int)j[key].get<double>();
  return def;
}

static inline bool get_bool_default(const nlohmann::json& j, const char* key, bool def){
  if (j.contains(key) && j[key].is_boolean()) return j[key].get<bool>();
  return def;
}

static inline std::string get_str_default(const nlohmann::json& j, const char* key, const std::string& def){
  if (j.contains(key) && j[key].is_string()) return j[key].get<std::string>();
  return def;
}

// -------- genome parsing --------
static inline void parse_genome(const nlohmann::json& j, Genome& g){
  if (!j.is_object()) return;
  // base fields
  if (j.contains("p_die"))        g.p_die        = (float)j["p_die"].get<double>();
  if (j.contains("p_move"))       g.p_move       = (float)j["p_move"].get<double>();
  if (j.contains("p_divide"))     g.p_divide     = (float)j["p_divide"].get<double>();
  if (j.contains("consume_rate")) g.consume_rate = (float)j["consume_rate"].get<double>();
  if (j.contains("p_mis"))        g.p_mis        = (float)j["p_mis"].get<double>();
  // aliases for “proper” parameters
  if (j.contains("alpha"))        g.p_divide     = (float)j["alpha"].get<double>();   // day^-1
  if (j.contains("Vmax"))         g.consume_rate = (float)j["Vmax"].get<double>();    // mM/day
  if (j.contains("q"))            g.p_mis        = (float)j["q"].get<double>();       // per copy
  if (j.contains("mm_Km"))        g.mm_Km        = (float)j["mm_Km"].get<double>();   // mM
  if (j.contains("Km"))           g.mm_Km        = (float)j["Km"].get<double>();      // mM
  if (j.contains("mm_Km_die"))        g.mm_Km_die        = (float)j["mm_Km_die"].get<double>();   // mM
}



static inline SimParams load_params(const std::string& path){
  SimParams P; if (!file_exists(path)) { std::fprintf(stderr, "params file not found: %s", path.c_str()); return P; }
  std::ifstream f(path); nlohmann::json j; f >> j; f.close();

  if (j.contains("grid")){
    const auto& g = j["grid"]; P.W = get_int_default(g, "W", P.W); P.H = get_int_default(g, "H", P.H);
  }
  if (j.contains("steps")) P.steps = get_int_default(j, "steps", P.steps);
  if (j.contains("seed"))  P.seed  = (uint64_t) get_number_default(j, "seed", (double)P.seed);
  if (j.contains("initial")){
    const auto& I = j["initial"]; P.N0 = get_int_default(I, "N0", P.N0); P.producer_frac = (float)get_number_default(I, "producer_frac", P.producer_frac);
    P.consumer_radius = get_int_default(I, "consumer_radius", P.consumer_radius);
  }
  if (j.contains("genomes")){
    const auto& G = j["genomes"];
    if (G.contains("producer")) parse_genome(G["producer"], P.producerGenome);
    if (G.contains("consumer")) parse_genome(G["consumer"], P.consumerGenome);

    // subtype overrides (inherit base consumer, then apply any provided fields)
    if (G.contains("consumer_subtypes") && G["consumer_subtypes"].is_array()){
      for (const auto& e : G["consumer_subtypes"]){
        if (!e.is_object()) continue;
        int st = get_int_default(e, "subtype", -1);
        if (st < 0 || st > 65535) continue;
        Genome gx = P.consumerGenome;   // inherit all defaults inc. consume_rate, p_mis
        parse_genome(e, gx);            // apply any overrides present in this subtype JSON
        P.consumer_genome_by_subtype[(uint16_t)st] = gx;
      }
    }

  }

  if (j.contains("rd")){
    const auto& R = j["rd"]; P.sigma = (float)get_number_default(R, "sigma", P.sigma); P.substeps = get_int_default(R, "substeps", P.substeps);
    P.bc = boundary_from_string(get_str_default(R, "bc", boundary_name(P.bc))); P.device = get_int_default(R, "device", P.device);
    P.consume_frac = (float)get_number_default(R, "consume_frac", P.consume_frac); P.producer_value = (float)get_number_default(R, "producer_value", P.producer_value);
    P.rd_init = (float)get_number_default(R, "init", P.rd_init); P.rd_ticks_per_step = get_int_default(R, "ticks_per_step", P.rd_ticks_per_step);
    P.mm_Km = (float)get_number_default(R, "Km", P.mm_Km);
    P.mm_Km_die = (float)get_number_default(R, "mm_Km_die", P.mm_Km_die);
    P.rd_tol      = (float)get_number_default(R, "tol", P.rd_tol);
    P.rd_max_iter = get_int_default(R, "max_iter", P.rd_max_iter);
  }
  if (j.contains("move")){ const auto& M = j["move"]; P.p_swap = (float)get_number_default(M, "p_swap", P.p_swap); }
  if (j.contains("abm_hours_per_step")) P.abm_hours_per_step = (float)get_number_default(j, "abm_hours_per_step", P.abm_hours_per_step);
  if (j.contains("rd")){ const auto& R = j["rd"];
    P.D_mm2_per_day = (float)get_number_default(R, "D",     P.D_mm2_per_day);
    P.dx_mm         = (float)get_number_default(R, "dx_mm", P.dx_mm);
  }
  if (j.contains("output")){
    const auto& O = j["output"]; P.out_dir = get_str_default(O, "out_dir", P.out_dir); P.snapshot_types = get_bool_default(O, "types_ppm", P.snapshot_types);
    P.snapshot_rd = get_bool_default(O, "rd_ppm", P.snapshot_rd); P.snapshot_every = get_int_default(O, "every", P.snapshot_every);
    P.rd_csv         = get_bool_default(O, "rd_csv",    P.rd_csv);     // NEW
    P.cells_csv      = get_bool_default(O, "cells_csv", P.cells_csv);
  }
  if (j.contains("input")){
    const auto& I = j["input"]; P.input_producers_file = get_str_default(I, "producers_file", ""); P.input_tensor_file = get_str_default(I, "tensor_file", "");
    P.input_consumers_file = get_str_default(I, "consumers_file", ""); P.input_neutrals_file = get_str_default(I, "neutrals_file", ""); // NEW
    if (I.contains("consumer_groups") && I["consumer_groups"].is_array()){
      for (const auto& g : I["consumer_groups"]) if (g.contains("file")){
        SimParams::ConsumerGroup cg; cg.file = g["file"].get<std::string>(); cg.subtype = get_int_default(g, "subtype", 0); if(!cg.file.empty()) P.consumer_groups.push_back(cg);
      }
    }
    // Back-compat: if consumer_groups empty and a single file provided, add it as subtype 0
    if (P.consumer_groups.empty() && !P.input_consumers_file.empty()){
      P.consumer_groups.push_back({P.input_consumers_file, 0});
    }
  }
  if (j.contains("visual")){
    const auto& V = j["visual"];
    if (V.contains("consumer_palette") && V["consumer_palette"].is_array()){
      std::vector<std::array<uint8_t,3>> tmp; for (const auto& c : V["consumer_palette"]) tmp.push_back(parse_rgb(c, {50,50,255}));
      if (!tmp.empty()) P.consumer_palette = std::move(tmp);
    }
    if (V.contains("karyotype_palette") && V["karyotype_palette"].is_array()){
      std::vector<std::array<uint8_t,3>> tmp;
      for (const auto& c : V["karyotype_palette"])
        tmp.push_back(parse_rgb(c, {200,200,200}));
      if (!tmp.empty()) P.karyotype_palette = std::move(tmp);
    }
  }
  return P;
}

// -------- load points (json or csv) -> linear cell indices --------
// JSON: { "points": [ {"x":0,"y":1}, ... ] }
// CSV:  x,y  (with or without header)
static inline std::vector<int> load_points_as_cells(const std::string& path, int W, int H){
  std::vector<int> out; if (!file_exists(path)) return out;
  auto ext = std::filesystem::path(path).extension().string();
  for (auto &c : ext) c = (char)tolower(c);
  try{
    if (ext == ".json"){
      std::ifstream f(path); nlohmann::json j; f >> j; f.close();
      if (j.contains("points") && j["points"].is_array()){
        for (const auto& p : j["points"]) if (p.contains("x") && p.contains("y")){
          int x = p["x"].get<int>(), y = p["y"].get<int>();
          if ((unsigned)x < (unsigned)W && (unsigned)y < (unsigned)H) out.push_back(y*W + x);
        }
      }
    } else { // CSV or other text
      std::ifstream f(path); std::string line; bool first=true; while (std::getline(f, line)){
        if (line.empty()) continue; if (first && (line.find('x')!=std::string::npos || line.find('X')!=std::string::npos)) { first=false; continue; }
        first=false; std::stringstream ss(line); std::string sx, sy; if (!std::getline(ss, sx, ',')) continue; if (!std::getline(ss, sy, ',')) continue;
        int x = std::stoi(sx), y = std::stoi(sy); if ((unsigned)x < (unsigned)W && (unsigned)y < (unsigned)H) out.push_back(y*W + x);
      }
    }
  } catch(...) { std::fprintf(stderr, "Failed to parse points file: %s", path.c_str()); }
  return out;
}

// -------- load bias tensor (json or csv) into dense per-cell vx,vy --------
// JSON: { "vectors": [ {"x":0,"y":1,"vx":0.7,"vy":0.0}, ... ] }
// CSV header (recommended): x,y,vx,vy
static inline bool load_tensor_field(const std::string& path, int W, int H,
                                     std::vector<float>& bx, std::vector<float>& by){
  if (!file_exists(path)) return false;
  bx.assign((size_t)W*H, 0.0f);
  by.assign((size_t)W*H, 0.0f);
  auto ext = std::filesystem::path(path).extension().string();
  for (auto &c : ext) c = (char)tolower(c);
  try{
    if (ext == ".json"){
      std::ifstream f(path); nlohmann::json j; f >> j; f.close();
      if (j.contains("vectors") && j["vectors"].is_array()){
        for (const auto& p : j["vectors"]) if (p.contains("x") && p.contains("y")){
          int x = p["x"].get<int>(), y = p["y"].get<int>();
          if ((unsigned)x < (unsigned)W && (unsigned)y < (unsigned)H){
            float vx = p.contains("vx") ? (float)p["vx"].get<double>() : 0.f;
            float vy = p.contains("vy") ? (float)p["vy"].get<double>() : 0.f;
            bx[(size_t)y*W + (size_t)x] = vx;
            by[(size_t)y*W + (size_t)x] = vy;
          }
        }
      }
    } else { // CSV
      std::ifstream f(path); std::string line; bool first=true;
      while (std::getline(f, line)){
        if (line.empty()) continue;
        if (first && (line.find("vx")!=std::string::npos || line.find("VX")!=std::string::npos)){ first=false; continue; }
        first=false; std::stringstream ss(line); std::string sx, sy, svx, svy;
        if (!std::getline(ss, sx, ',')) continue;
        if (!std::getline(ss, sy, ',')) continue;
        if (!std::getline(ss, svx, ',')) continue;
        if (!std::getline(ss, svy, ',')) continue;
        int x = std::stoi(sx), y = std::stoi(sy);
        if ((unsigned)x < (unsigned)W && (unsigned)y < (unsigned)H){
          float vx = std::stof(svx), vy = std::stof(svy);
          bx[(size_t)y*W + (size_t)x] = vx;
          by[(size_t)y*W + (size_t)x] = vy;
        }
      }
    }
  } catch(...){ std::fprintf(stderr, "Failed to parse tensor file: %s\n", path.c_str()); return false; }
  return true;
}

} // namespace io