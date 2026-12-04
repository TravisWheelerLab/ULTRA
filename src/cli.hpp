//
// Created by Daniel Olson on 4/14/23.
//

#ifndef ULTRA_CLI_HPP
#define ULTRA_CLI_HPP

#define ULTRA_VERSION_STRING "1.4.1"

// The default --matrix_buffer (the matrix columns a SequenceStream keeps):
// STREAM_DEFAULT_BUFFER_MINIMUMS times the smallest buffer -p, -i and -d
// allow (StreamMinBuffer), and at least STREAM_DEFAULT_MIN_BUFFER columns.
// - It changes results only through forced commits. With cuts inside
//   indels (SequenceStream case 2) the smallest buffer left none on 383 Mb
//   of human chromosomes at -p 100, chrX at -p 500 and two centromeric
//   arrays at -p 1000; only synthetic runs where more than MAX_CANDIDATES
//   alignments stay alive (a 16 kb poly-A) still force commits.
// - Each commit has a fixed cost: at the smallest buffer runs took 2.5%
//   (-p 100) to 6% (-p 1000) longer than at 4 times it, at twice it 0.5%.
// - Below about -p 400 a column costs little (under 64 MB per thread for
//   STREAM_DEFAULT_MIN_BUFFER of them): the floor gives such runs more room
//   (at -p 100 the poly-A above forces no commit with it). More columns did
//   not make small -p faster (-p 10: 131072 columns as fast as 20000).
const unsigned long long STREAM_DEFAULT_BUFFER_MINIMUMS = 2;
const long long STREAM_DEFAULT_MIN_BUFFER = 20000;

// With threads (see StreamScheduler): the reader's windows are at most
// STREAM_READ_WINDOW symbols (at least STREAM_MIN_READ_WINDOW), and a chunk
// is about STREAM_WINDOWS_PER_CHUNK of them, so that chunk lengths can be
// chosen finely, and at least STREAM_MIN_CHUNK_WINDOWS; without a plan, a
// chunk is about STREAM_CHUNK_CELLS model cells of work (2.2 Mb at -p 100)
// at most.
const unsigned long STREAM_READ_WINDOW = 32768;
const unsigned long STREAM_MIN_READ_WINDOW = 8192;
const unsigned long long STREAM_WINDOWS_PER_CHUNK = 8;
const unsigned long long STREAM_MIN_CHUNK_WINDOWS = 2;
const double STREAM_CHUNK_CELLS = 4.4e9;

#define DEBUG_STRING ""
#ifdef DEBUG_PRAGMA
#undef DEBUG_STRING
#define DEBUG_STRING                                                           \
  " **WARNING** BUILT WITHOUT RELEASE OPTIMIZATION **WARNING** \n"
#endif

#include "CLI11.hpp"
#include <string>
#include <vector>

class UModel;

struct Settings {
  std::string args = "";

  bool cite = false;

  // Input settings
  std::string in_file = "";
  // Use every thread asked for, even when fewer would be as fast (see
  // plan_threads)
  bool force_threads = false;
  int threads_requested = 1; // --threads as given (plan_threads may lower it)
  // Symbols per chunk of a sequence with threads, from plan_threads (0: not
  // planned, see stream_chunk_windows)
  unsigned long long stream_chunk = 0;

  // Output settings
  std::string out_file = "";
  bool pval = false;
  bool disable_summary = false;
  bool disable_streaming_out = false;
  float p_value_loc = 4.27294921875;
  float p_value_scale = 1.8913602828979492;
  float p_value_freq = 0.000330256;
  bool estimate_fdr = false;

  int max_consensus_period = 1000000;
  bool ultra_out = false;
  bool bed_out = false;
  bool json_out = false;

  bool show_counts = false;
  bool show_seq = false;
  bool show_deltas = false;
  bool show_trace = false;
  bool show_logo_nums = false;
  bool hide_settings = false;
  bool suppress_out = false;

  // Masking settings
  bool produce_mask = false;
  std::string mask_file = "";
  bool mask_with_n = false;

  // System settings
  int threads = 1;
  // The columns a SequenceStream keeps (--matrix_buffer; -1 until set)
  long long matrix_buffer = -1;
  bool deprecated_read_all = false; // -r/--read_all: ignored since 1.4
  // Print what the streams did to stderr
  bool stream_stats = false;
  bool show_memory = false;

  // Filter settings
  float min_score = -100.0;
  unsigned long long min_length = 10;
  unsigned long long min_units = 2;

  // Tuning parameters
  double tune_fdr = 0.05;
  bool tune = false;
  bool tune_medium = false;
  bool tune_large = false;
  bool tune_only = false;
  bool tune_indels = false;
  std::string tune_param_path;

  // Model parameters
  unsigned long long max_period = 100;
  unsigned long long max_insert = 10;
  unsigned long long max_delete = 10;

  // Probability parameters
  float a_freq = 0.25;
  float c_freq = 0.25;
  float g_freq = 0.25;
  float t_freq = 0.25;
  std::vector<float> acgt;
  float at = 0.5;
  float match_probability = 0.7;

  float period_decay = 0.85;
  float transition_nr = 0.01;
  float transition_rn = 0.05;
  float transition_ri = 0.02;
  float transition_rd = 0.02;
  float transition_ii = 0.02;
  float transition_dd = 0.02;

  // Split and naming parameters
  bool no_split = false;
  int max_split = 10;
  float split_threshold = 3.5;
  unsigned long long split_depth = 5;
  unsigned long long min_split_window = 15;
  // TODO: not used yet
  unsigned long long max_namable_period = 50;
  unsigned long long max_highfi_naming = 20;

  bool run_without_reader = false;

  CLI::App app{"\n"
               "=================================================\n"
               "(U)ltra (L)ocates (T)andemly (R)epetitive (A)reas\n"
               "     Daniel R. Olson and Travis J. Wheeler\n"
               "                 Version " ULTRA_VERSION_STRING
               "\n" DEBUG_STRING "     Use '--cite' for citation instructions\n"
               "=================================================\n"};

  void prepare_settings();
  void set_multi_option();
  bool parse_input(int argc, const char **argv);
  bool parse_multi_input(int argc, const char **argv, std::string arg_str);
  // The smallest --matrix_buffer these -p, -i and -d allow (StreamMinBuffer)
  unsigned long long stream_min_buffer() const;
  // Bytes of the matrix per kept column (see UMatrix: the score and
  // traceback of every order, and the blocked kernel's emission arrays).
  double matrix_bytes_per_column() const;
  // Which limit set the default --matrix_buffer: a multiple of the
  // smallest, the floor, or the largest these settings allow (Scores)
  enum class BufferLimit { Minimum, Floor, Scores };
  long long default_matrix_buffer(BufferLimit *why) const;
  // The largest --matrix_buffer whose scores stay in range with these
  // settings (see UModel::MaxExactColumns)
  long long max_matrix_buffer() const;
  // Sets mod's probabilities from these settings and computes its scores
  void configure_model(UModel *mod) const;
  // Lowers threads to the fewest that analyse the input within PLAN_MIN_GAIN
  // (cli.cpp) of the predicted time of all of them (from the sequence
  // lengths in the input), unless force_threads, and sets stream_chunk. Only
  // for a regular file (a pipe cannot be read twice). Returns whether it
  // lowered threads. Not used by --tune, which runs many settings.
  bool plan_threads();
  double model_cells() const; // model cells per column
  // The reader's window length, windows per chunk (with threads), and
  // windows in the reader's pool (see StreamScheduler)
  unsigned long stream_read_window() const;
  unsigned long long stream_chunk_windows() const;
  long long stream_pool_windows() const;
  // Chunks StreamScheduler reads ahead of the first one a stream reads
  static size_t stream_horizon_chunks(size_t threads);
  void assign_settings();
  // main passes stdout with --mem, else stderr (to keep it out of output on
  // stdout)
  void print_memory_usage(FILE *out);
  std::string json_string();
};

std::vector<std::string> small_tune_settings();
std::vector<std::string> medium_tune_settings();
std::vector<std::string> large_tune_settings();
std::vector<std::string> tune_settings_for_path(std::string path);

void string_to_args(const std::string &str, int &argc, char **&argv);
std::pair<int, char **> combine_args(int argc1, const char **argv1, int argc2,
                                     char **argv2);

// `s` as the contents of a JSON string ('"', '\\' and control characters
// escaped)
std::string json_escape(const std::string &s);

#endif // ULTRA_CLI_HPP
