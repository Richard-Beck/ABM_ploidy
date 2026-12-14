#include <cstdio>
#include <cstdlib>
#include <string>
#include <filesystem>
#include <chrono>
#include <vector>
#include "agent.hpp"
#include "ABM.hpp"
#include "IO.hpp"
#include "rd_gpu.hpp"   // your existing GPU diffusion module

int main(int argc, char** argv){
  if (argc < 2){ std::fprintf(stderr, "Usage: %s <params.json> [producers.(json|csv)] [consumers.(json|csv)]", argv[0]); return 1; }

  const std::string params_path = argv[1];
  std::string producers_path = (argc >= 3 ? argv[2] : "");
  std::string consumers_path = (argc >= 4 ? argv[3] : "");

  io::SimParams P = io::load_params(params_path);
  if (producers_path.empty() && !P.input_producers_file.empty()) producers_path = P.input_producers_file;
  if (consumers_path.empty() && !P.input_consumers_file.empty()) consumers_path = P.input_consumers_file;

  std::printf("Config: W=%d H=%d steps=%d seed=%llu  p_die=%.4f p_move=%.4f p_div=%.4f",
                 P.W, P.H, P.steps, (unsigned long long)P.seed,
                 P.consumerGenome.p_die, P.consumerGenome.p_move, P.consumerGenome.p_divide);
  std::printf("Init: N0=%d producer_frac=%.4f consumer_radius=%d  explicit producers=%s  consumers=%s",
                 P.N0, P.producer_frac, P.consumer_radius,
                 producers_path.empty()?"no":"yes", consumers_path.empty()?"no":"yes");
  std::printf("RD: sigma=%.3f substeps=%d consume_frac=%.3f producer_value=%.3f bc=%s init=%.3f ticks_per_step=%d device=%d",
                 P.sigma, P.substeps, P.consume_frac, P.producer_value, io::boundary_name(P.bc).c_str(), P.rd_init, P.rd_ticks_per_step, P.device);

  ABM sim(P.W, P.H);
  sim.rng.seed = P.seed;
  sim.rd_consume_frac = P.consume_frac;
  sim.rd_producer_value = P.producer_value;
  sim.set_mm_Km(P.mm_Km); //pass Km into ABM
  sim.set_mm_Km_die(P.mm_Km_die);

  sim.rd_tol      = P.rd_tol;
  sim.rd_max_iter = P.rd_max_iter;
  sim.p_swap      = P.p_swap;
  sim.rd_ticks_per_step = P.rd_ticks_per_step;

  // Physical time mapping
  sim.abm_dt_days = P.abm_hours_per_step / 24.0f;
  const float sigma_mm = P.sigma * P.dx_mm;
  sim.diff_dt_days = (sigma_mm * sigma_mm) / (2.0f * P.D_mm2_per_day);
  sim.consume_scale = sim.diff_dt_days; // Vmax (mM/day) → per diffusion tick (mM)

  sim.snapshot_every = P.snapshot_every;
  sim.snapshot_types = P.snapshot_types;
  sim.snapshot_rd    = P.snapshot_rd;
  sim.out_dir        = P.out_dir;
  sim.consumer_palette = P.consumer_palette;
  sim.karyotype_palette = P.karyotype_palette;
  sim.snapshot_rd_csv     = P.rd_csv;      // NEW
  sim.snapshot_cells_csv  = P.cells_csv;   // NEW
  // NEW: optional neutral/barrier cells
  if (!P.input_neutrals_file.empty()){
    auto neu_cells = io::load_points_as_cells(P.input_neutrals_file, P.W, P.H);
    if (neu_cells.empty()) std::fprintf(stderr, "Warning: neutrals file empty or unreadable: %s\n", P.input_neutrals_file.c_str());
    else { sim.seed_neutrals(neu_cells); std::printf("Seeded %zu neutral cells from %s\n", neu_cells.size(), P.input_neutrals_file.c_str()); }
  }
  if (!P.input_tensor_file.empty()){
    if (!io::load_tensor_field(P.input_tensor_file, P.W, P.H, sim.bias_x, sim.bias_y))
      std::fprintf(stderr, "Warning: could not load tensor_file: %s\n", P.input_tensor_file.c_str());
    else
      std::printf("Loaded tensor_file: %s (bias field)\n", P.input_tensor_file.c_str());
  }
  // RD setup
  rd::Params rp; rp.nx=P.W; rp.ny=P.H; rp.sigma=P.sigma; rp.substeps=P.substeps; rp.bc=P.bc; rp.device=P.device; rp.init_value=P.rd_init;
  rd::RDGPU rd(rp); sim.rd = &rd;

  // Seed population
  if (!producers_path.empty()){
    auto cellsP = io::load_points_as_cells(producers_path, P.W, P.H);
    sim.seed_producers(cellsP, P.producerGenome);
  }
  if (!P.consumer_groups.empty()){
    for (const auto& cg : P.consumer_groups){
      auto cells = io::load_points_as_cells(cg.file, P.W, P.H);
      Genome g_for = P.consumerGenome;
      auto it = P.consumer_genome_by_subtype.find((uint16_t)cg.subtype);
      if (it != P.consumer_genome_by_subtype.end()) g_for = it->second;
      sim.seed_consumers(cells, g_for, (uint16_t)cg.subtype);
    }
  } else if (!consumers_path.empty()) {
    auto cellsC = io::load_points_as_cells(consumers_path, P.W, P.H);
    sim.seed_consumers(cellsC, P.consumerGenome, /*subtype*/0);
  } else {
    // spheroid default: pick genomes per subtype (0=normal,1=cancer)
    Genome gNorm   = P.consumerGenome;
    if (auto it = P.consumer_genome_by_subtype.find(0); it != P.consumer_genome_by_subtype.end()) gNorm = it->second;
    Genome gCancer = P.consumerGenome;
    if (auto it = P.consumer_genome_by_subtype.find(1); it != P.consumer_genome_by_subtype.end()) gCancer = it->second;

    sim.init_population_spheroid(/*normal_occ*/ 0.60f,
                                 /*tumor_radius_frac*/ 0.06f,
                                 /*tumor_density*/ 0.95f,
                                 (unsigned)P.seed,
                                 P.producerGenome,
                                 gNorm,      // normal genome
                                 gCancer,    // cancer genome
                                 P.producer_frac,
                                 /*normal_subtype*/ 0,
                                 /*cancer_subtype*/ 1);
  }


  sim.moved.resize(sim.agents.size(), 0);
  sim.intents.resize(sim.agents.size());

  io::ensure_dir(P.out_dir);

  auto t0 = std::chrono::high_resolution_clock::now();
  for (int t=0; t<P.steps; ++t) sim.step(t);
  auto t1 = std::chrono::high_resolution_clock::now();


  double sec = std::chrono::duration<double>(t1-t0).count();
  int alive_cnt=0, prod_cnt=0, cons_cnt=0, neut_cnt=0;
  for (const auto& A : sim.agents){ if (!A.alive) continue; ++alive_cnt; if (A.type==Type::Producer) ++prod_cnt; else if (A.type==Type::Consumer) ++cons_cnt; else ++neut_cnt; }
  uint64_t chk = sim.checksum_grid();

  std::printf("Ran %d steps on %dx%d (%d cells). Alive=%d (P:%d C:%d N:%d)",P.steps, P.W, P.H, P.W*P.H, alive_cnt, prod_cnt, cons_cnt, neut_cnt);
  std::printf("Total: %.3f s  |  %.3f steps/s  |  %.3f ms/step", sec, P.steps/sec, 1000.0*sec/P.steps);
  std::printf("Grid checksum: 0x%016llx", (unsigned long long)chk);
  return 0;
}
