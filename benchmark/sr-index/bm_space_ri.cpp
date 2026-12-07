//
// Space breakdown of the r-index, loaded from the cache files of a built index.
//

#include <iostream>

#include <benchmark/benchmark.h>
#include <gflags/gflags.h>

#include "sr-index/config.h"
#include "sr-index/r_index.h"

#include "../bm_base.h"
#include "../bm_space.h"

DEFINE_string(data_dir, "./", "Data directory.");
DEFINE_string(data_name, "data", "Data file basename.");
DEFINE_int32(data_width, 8, "Data width in bits: 8, 16, 32 or 64");

int main(int argc, char* argv[]) {
  gflags::AllowCommandLineReparsing();
  gflags::ParseCommandLineFlags(&argc, &argv, false);

  sri::Config config(FLAGS_data_name, FLAGS_data_dir, sri::SDSL_LIBDIVSUFSORT, true, FLAGS_data_width);
  std::size_t n = 0;
  {
    using namespace sri::conf;
    sdsl::int_vector_buffer<> buf(sdsl::cache_file_name(config.keys[kBWT][kBase], config));
    n = buf.size();
  }

  sri::GenericStorage storage;
  auto index = std::make_shared<sri::RIndex<ExternalGenericStorage>>(std::ref(storage));
  index->load(config);

  benchmark::RegisterBenchmark("R-Index/space", [index, n](benchmark::State& t_state) {
    ReportSpace(t_state, *index, n);
  })->Iterations(1);

  benchmark::Initialize(&argc, argv);
  benchmark::RunSpecifiedBenchmarks();

  return 0;
}
