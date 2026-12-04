//
// Created by Daniel Olson on 4/14/23.
//

#include "UltraError.hpp"
#include "cli.hpp"
#include "SequenceStream.hpp"
#include "umodel.hpp"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <functional>
#include <iostream>
#include <queue>
#include <sys/stat.h>
#include <vector>

namespace {

// Planning (Settings::plan_threads): the input is big enough for every
// thread once it has this many work units per thread; a thread is worth
// using if it makes the predicted time at least PLAN_MIN_GAIN shorter;
// stream chunk lengths tried shrink by PLAN_CHUNK_STEP; predicted times
// closer than PLAN_TIE (relative) are a tie.
const double PLAN_UNITS_PER_THREAD = 50;
const double PLAN_MIN_GAIN = 0.01;
const double PLAN_CHUNK_STEP = 0.85;
const double PLAN_TIE = 1e-9;
// Thread counts tried: every one up to PLAN_EVERY_THREADS, then 10% apart.
const size_t PLAN_EVERY_THREADS = 64;
const double PLAN_THREAD_STEP = 1.1;

// PLAN_MIN_GAIN in percent, for messages
std::string PlanGainPercent() {
  return std::to_string((int)std::lround(PLAN_MIN_GAIN * 100));
}

} // namespace

void Settings::prepare_settings() {

  app.footer("For additional information see README\n"
             "Supported by: NIH NIGMS P20GM103546 and NIH NHGRI U24HG010136\n");

  // *************
  // Input options
  // *************
  app.add_option("input_file", this->in_file, "DNA FASTA input file")
      ->required(false)
      ->group("Input");

  // *************
  // Output options
  // *************

  app.add_option("-o,--out", this->out_file, "Output file path")
      ->group("Output");
  app.add_flag("--disable_streaming_out", this->disable_streaming_out,
               "Disables streaming output; no output will be created until all "
               "analysis has been completed")
      ->group("Output");

  app.add_flag("-c, --show_counts", this->show_counts,
               "Output #copies, #substitutions, #insertions, #deletions")
      ->group("Output");

  app.add_flag("--pval", this->pval,
               "Add p-values to TSV and JSON output")
      ->group("Output");

  app.add_option(
         "--pval_loc", this->p_value_loc,
         "The exponential location used for converting scores to p-values.")
      ->group("Output");

  app.add_option("--pval_scale", this->p_value_scale,
               "The exponential scale used for converting scores to p-values")
      ->group("Output");

  app.add_flag("--tsv", this->ultra_out, "Use TSV output format")
      ->group("Output");

  app.add_flag("--json", this->json_out, "Use JSON output format")
      ->group("Output");

  app.add_flag("--bed", this->bed_out, "Use BED output format")
      ->group("Output");

  app.add_option("--max_consensus", this->max_consensus_period,
                 "The maximum length of consensus pattern to include in output")
      ->default_val(this->max_consensus_period)
      ->group("Output");

  app.add_flag("--show_seq", this->show_seq, "Output repetitive region")
      ->group("Output");

  app.add_flag("--show_delta", this->show_deltas,
               "Show positional score deltas in JSON output")
      ->group("Output");
  app.add_flag("--showdelta", this->show_deltas,
               "Show positional score deltas in JSON output")
      ->group("");

  app.add_flag("--show_trace", this->show_trace,
               "Show Viterbi trace in JSON output")
      ->group("Output");
  app.add_flag("--showtrace", this->show_trace,
               "Show Viterbi trace in JSON output")
      ->group("");

  app.add_flag("--show_logo", this->show_logo_nums,
               "Show logo numbers in JSON output")
      ->group("Output");
  app.add_flag("--showlogo", this->show_logo_nums,
               "Show logo numbers in JSON output")
      ->group("");

  app.add_flag("--hs, --hide_settings", this->hide_settings,
               "Do not output settings")
      ->group("Output");
  app.add_flag("--hidesettings", this->hide_settings, "Do not output settings")
      ->group("");

  app.add_flag("--suppress", this->suppress_out,
               "Do not output BED or JSON annotation")
      ->group("Output");

  app.add_flag("--disable_summary", this->disable_summary,
               "Disable summary statistics")
      ->group("Output");

  app.add_flag(
         "--fdr", this->estimate_fdr,
         "Estimate the False Discovery rate (runtime will be twice as long)")
      ->group("Output");

  // *************
  // Mask options
  // *************

  app.add_option("--mask", this->mask_file, "File path to save a masked FASTA")
      ->group("Masking");

  app.add_flag("--nmask", mask_with_n, "Use n masking instead of case masking")
      ->group("Masking");

  app.set_version_flag("--version", ULTRA_VERSION_STRING);

  // *************
  // System options
  // *************
  app.add_option("-t,--threads", this->threads,
                 "Number of threads to use. Each sequence is cut into "
                 "windows that the threads analyze in parallel and join "
                 "where their paths meet (see --stream_stats). Lowered when "
                 "fewer threads are predicted to be as fast for the input; "
                 "see --force_threads")
      ->default_str("1")
      ->group("System");

  app.add_flag("--force_threads", this->force_threads,
               "Use all --threads even when fewer would be as fast for this "
               "input (by default the count is lowered to the fewest within " +
                   PlanGainPercent() + "% of the speed of all of them)")
      ->group("System");

  app.add_option("--matrix_buffer", this->matrix_buffer,
                 "Columns of the model matrix (sequence positions) each "
                 "thread keeps in memory while the best path is still "
                 "unsettled; inside repeats longer than that, ULTRA keeps "
                 "the alignments still possible apart from the matrix, and "
                 "commits to the best path so far (a forced commit) only if "
                 "they outgrow the memory for them. A memory "
                 "setting, not the length of the windows threads split a "
                 "sequence into. Default: " +
                     std::to_string(STREAM_DEFAULT_BUFFER_MINIMUMS) +
                     " x the smallest buffer the model allows (it grows "
                     "with -p, -i and -d), at least " +
                     std::to_string(STREAM_DEFAULT_MIN_BUFFER) +
                     " columns, and at most what the range of the scores "
                     "allows with these settings (--mem shows the value and "
                     "the memory). Memory grows with it, speed does not. It "
                     "can change results only at forced commits (see "
                     "--stream_stats)")
      ->group("System");

  // Deprecated, ignored (parse_input warns)
  app.add_flag("-r,--read_all,--readall", this->deprecated_read_all)
      ->group("");

  app.add_flag("--stream_stats", this->stream_stats,
               "Print diagnostics to stderr: forced commits (where "
               "--matrix_buffer or -t may change results) and, with threads, "
               "the length of the windows and how their boundaries were "
               "joined")
      ->group("System");

  app.add_flag("--mem", this->show_memory,
               "Print the estimated memory use of these settings and exit "
               "(give the input file too, so that --threads is planned as "
               "in the real run). Every run prints the same estimate to "
               "stderr")
      ->group("System");

  // *************
  // Filter options
  // *************
  app.add_option("-s, --score", this->min_score,
                 "Minimum reportable repeat score")
      ->default_str("-100.0")
      ->group("Filter");

  app.add_option("--min_length", this->min_length,
                 "Minimum reportable repeat length")
      ->default_val(this->min_length)
      ->group("Filter");
  app.add_option("--minlen", this->min_length,
                 "Minimum reportable repeat length")
      ->default_val(this->min_length)
      ->group("");

  app.add_option("--min_unit", this->min_units,
                 "Minimum reportable number of repeat units")
      ->default_val(this->min_units)
      ->group("Filter");
  app.add_option("--minunit", this->min_units,
                 "Minimum reportable number of repeat units")
      ->default_val(this->min_units)
      ->group("");

  // *************
  // Tune options
  // *************

  app.add_flag("--tune", this->tune,
               "Tune parameters using a small search grid before running (see "
               "README)")
      ->group("Parameter Tuning");

  app.add_flag("--tune_medium", this->tune_medium,
               "Tune parameters before running (see README)")
      ->group("Parameter Tuning");

  app.add_flag("--tune_large", this->tune_large,
               "Tune parameters using a larger search grid before running (see "
               "README)")
      ->group("Parameter Tuning");

  app.add_option("--tune_file", this->tune_param_path,
                 "Use custom parameter search during tuning (see README)")
      ->default_val("")
      ->group("Parameter Tuning");

  app.add_flag("--tune_indel", this->tune_indels, "Enable indels while tuning")
      ->group("Parameter Tuning");
  app.add_flag("--tune_indels", this->tune_indels, "Enable indels while tuning")
      ->group("");

  app.add_option("--tune_fdr", this->tune_fdr,
                 "FDR to be tuned against (see README)")
      ->default_val(this->tune_fdr)
      ->group("Parameter Tuning");

  app.add_flag("--tune_only", this->tune_only,
               "Tune parameters and don't run (see README)")
      ->group("Parameter Tuning");

  // *************
  // Model options
  // *************
  app.add_option("-p, --period", this->max_period,
                 "Maximum detectable repeat period")
      ->default_val(this->max_period)
      ->group("Model");

  app.add_option("-i, --inserts", this->max_insert,
                 "Maximum number of insertion states")
      ->default_val(this->max_insert)
      ->group("Model");

  app.add_option("-d, --deletes", this->max_delete,
                 "Maximum number of deletion states")
      ->default_val(this->max_delete)
      ->group("Model");

  // *************
  // Probability options
  // *************
  app.add_option("--at", this->at, "Expected AT content")
      ->default_val(this->at)
      ->group("Probabilities");

  app.add_option("--acgt", this->acgt, "Expected frequency of A C G T")
      ->expected(4)
      ->group("Probabilities");

  app.add_option("-m,--match", this->match_probability,
                 "Expected conservation in repeats")
      ->default_val(this->match_probability)
      ->group("Probabilities");

  app.add_option("--decay", this->period_decay,
                 "Decay penalty applied to repetitive states")
      ->default_val(this->period_decay)
      ->group("Probabilities");

  app.add_option("--nr", this->transition_nr,
                 "Probability of a repeat starting")
      ->default_val(this->transition_nr)
      ->group("Probabilities");

  app.add_option("--rn", this->transition_rn,
                 "Probability of a repeat stopping")
      ->default_val(this->transition_rn)
      ->group("Probabilities");

  app.add_option("--ri", this->transition_ri,
                 "Probability of an insertion occurring")
      ->default_val(this->transition_ri)
      ->group("Probabilities");

  app.add_option("--rd", this->transition_rd,
                 "Probability of a deletion occurring")
      ->default_val(this->transition_rd)
      ->group("Probabilities");

  app.add_option("--ii", this->transition_ii,
                 "Probability of consecutive insertions occurring")
      ->default_val(this->transition_ii)
      ->group("Probabilities");

  app.add_option("--dd", this->transition_dd,
                 "Probability of consecutive deletions occurring")
      ->default_val(this->transition_dd)
      ->group("Probabilities");

  // *************
  // Split options
  // *************

  app.add_flag("--no_split", this->no_split, "Do not perform repeat splitting")
      ->group("Splitting and Naming");
  app.add_flag("--nosplit", this->no_split, "Do not perform repeat splitting")
      ->group("");

  app.add_option("--max_split", this->max_split,
                 "The maximum repeat period to perform repeat splitting")
      ->default_val(this->max_split)
      ->group("Splitting and Naming");
  app.add_option("--maxsplit", this->max_split,
                 "The maximum repeat period to perform repeat splitting")
      ->default_val(this->max_split)
      ->group("");

  app.add_option("--split_threshold", this->split_threshold,
                 "Split threshold value")
      ->default_val(this->split_threshold)
      ->group("Splitting and Naming");
  app.add_option("--splitval", this->split_threshold, "Split threshold value")
      ->default_val(this->split_threshold)
      ->group("");

  app.add_option("--split_depth", this->split_depth,
                 "Number of repeat units to use in repeat splitting")
      ->default_val(this->split_depth)
      ->group("Splitting and Naming");
  app.add_option("--splitdepth", this->split_depth,
                 "Number of repeat units to use in repeat splitting")
      ->default_val(this->split_depth)
      ->group("");

  app.add_option("--min_split_window", this->min_split_window,
                 "Minimum repeat split window size")
      ->default_val(this->min_split_window)
      ->group("Splitting and Naming");
  app.add_option("--minsplitwin", this->min_split_window,
                 "Minimum repeat split window size")
      ->default_val(this->min_split_window)
      ->group("");

  app.add_flag("--cite", this->cite)->group("");
}

void Settings::set_multi_option() {
  for (auto &opt : app.get_options()) {
    opt->multi_option_policy(CLI::MultiOptionPolicy::TakeLast);
  }
}

bool Settings::parse_input(int argc, const char **argv) {

  for (int i = 0; i < argc; ++i) {
    if (i > 0) {
      this->args += " ";
    }
    this->args += argv[i];

    // Options of the overlapping windows, removed in 1.4 (otherwise the
    // value of one would be taken for the input file)
    {
      static const char *const removed[] = {"--overlap", "--windows",
                                            "--show_wid", "--showwid"};
      std::string name(argv[i]);
      name = name.substr(0, name.find('='));
      for (const char *r : removed) {
        if (name == r) {
          fprintf(stderr,
                  "%s was removed in ULTRA 1.4: each sequence is now "
                  "analyzed as one continuous stream instead of overlapping "
                  "windows. Remove %s from the command line.\n",
                  r, r);
          return false;
        }
      }
      // Deprecated in 1.4: it changed only how the input was read, never
      // the results, so it is ignored (see the hidden flags in
      // prepare_settings)
      if (name == "-r" || name == "--read_all" || name == "--readall")
        fprintf(stderr,
                "Warning: %s is deprecated and ignored: ULTRA 1.4 reads every "
                "sequence as one continuous stream.\n",
                name.c_str());
      // Renamed in 1.4: its meaning changed, so an old value is not taken
      if (name == "--win_size" || name == "--winsize") {
        fprintf(stderr,
                "%s is no longer supported: in ULTRA 1.3 it set the length of "
                "the overlapping windows a sequence was cut into, which no "
                "longer exist.\n",
                name.c_str());
        return false;
      }
    }

    // Reject single-dash long options (-foo)
    if (strlen(argv[i]) >= 3) {
      if (argv[i][0] == '-') {
        if (isalpha(argv[i][1])) {
          fprintf(stderr,
                  "Argument '%s' is not allowed (long arguments begin with --, "
                  "filenames may not begin with -)\n",
                  argv[i]);
          return false;
        }
      }
    }
  }

  try {
    this->app.parse(argc, argv);
  } catch (const CLI::CallForHelp &e) {
    std::cout << this->app.help();
    exit(0);
  } catch (const CLI::CallForVersion &e) {
    std::cout << e.what() << std::endl;
    exit(0);
  } catch (const CLI::ExtrasError &e) {
    std::cerr << "Unrecognized flag or argument: " << e.what() << std::endl;
    exit(1);
  } catch (const CLI::ParseError &e) {
    std::cerr << e.what() << std::endl;
    exit(1);
  }

  if (this->cite) {
    printf("BibTeX: \n"
           "@article{10.1093/bioadv/vbae149,\n"
           "    author = {Olson, Daniel R and Wheeler, Travis J},\n"
           "    title = {ULTRA-effective labeling of tandem repeats in genomic "
           "sequence},\n"
           "    journal = {Bioinformatics Advances},\n"
           "    volume = {4},\n"
           "    number = {1},\n"
           "    pages = {vbae149},\n"
           "    year = {2024},\n"
           "    month = {10},\n"
           "    issn = {2635-0041},\n"
           "    doi = {10.1093/bioadv/vbae149},\n"
           "    url = {https://doi.org/10.1093/bioadv/vbae149},\n"
           "    eprint = "
           "{https://academic.oup.com/bioinformaticsadvances/article-pdf/4/1/"
           "vbae149/60779841/vbae149.pdf},\n"
           "}\n");
    exit(0);
  }

  bool passed = true;
  if (this->in_file.empty() && !this->show_memory &&
      !this->run_without_reader) {
    fprintf(stderr, "Input file required. Run 'ultra --help' for usage.\n");
    passed = false;
  }

  if (!this->json_out) {

    if (this->show_deltas) {
      fprintf(stderr, "--show_delta is only available with --json\n");
      passed = false;
    }

    if (this->show_trace) {
      fprintf(stderr, "--show_trace is only available with --json\n");
      passed = false;
    }

    if (this->show_logo_nums) {
      fprintf(stderr, "--show_logo is only available with --json\n");
      passed = false;
    }
  }

  if ((this->ultra_out || this->json_out || this->bed_out) &&
      this->suppress_out) {
    fprintf(stderr,
            "--suppress is incompatible with --tsv, --json, and --bed\n");
    passed = false;
  }

  if (this->mask_file.empty() && this->mask_with_n) {
    fprintf(stderr,
            "--nmask requires an output file path provided to --mask\n");
    passed = false;
  }

  if (this->threads < 1) {
    fprintf(stderr, "--threads must be at least 1.\n");
    passed = false;
  }

  if (this->max_period < 1) {
    fprintf(stderr, "--period must be at least 1\n");
    passed = false;
  }

  // The model takes these as 32-bit ints.
  if (this->max_insert > INT_MAX) {
    fprintf(stderr, "--inserts must be at most 2147483647\n");
    passed = false;
  }

  if (this->max_delete > INT_MAX) {
    fprintf(stderr, "--deletes must be at most 2147483647\n");
    passed = false;
  }

  // The model is built with -p + 1 orders, the matrix with --matrix_buffer +
  // 3 columns, both counted in ints.
  if (this->max_period > (unsigned long long)INT_MAX - 1) {
    fprintf(stderr, "--period must be at most %d\n", INT_MAX - 1);
    passed = false;
  }

  if (this->matrix_buffer > (long long)INT_MAX - 3) {
    fprintf(stderr, "--matrix_buffer must be at most %d\n", INT_MAX - 3);
    passed = false;
  }

  // Every comparison with NaN is false, so the range checks below would let
  // it through and the model would be built from NaN probabilities.
  const std::pair<const char *, double> numbers[] = {
      {"--score", this->min_score},
      {"--tune_fdr", this->tune_fdr},
      {"--at", this->at},
      {"--match", this->match_probability},
      {"--decay", this->period_decay},
      {"--nr", this->transition_nr},
      {"--rn", this->transition_rn},
      {"--ri", this->transition_ri},
      {"--rd", this->transition_rd},
      {"--ii", this->transition_ii},
      {"--dd", this->transition_dd},
      {"--split_threshold", this->split_threshold},
      {"--pval_loc", this->p_value_loc},
      {"--pval_scale", this->p_value_scale},
  };
  for (const auto &n : numbers) {
    if (std::isnan(n.second)) {
      fprintf(stderr, "%s must be a number\n", n.first);
      passed = false;
    }
  }
  for (float v : this->acgt) {
    if (std::isnan(v)) {
      fprintf(stderr, "--acgt arguments must be numbers\n");
      passed = false;
      break;
    }
  }

  if (this->at < 0.0 || this->at > 1.0) {
    fprintf(stderr, "--at must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->acgt.size() == 4) {
    float sum = 0.0;
    for (int i = 0; i < 4; ++i) {
      sum += this->acgt[i];
      if (this->acgt[i] < 0 || this->acgt[i] > 1.0) {
        fprintf(stderr, "--acgt argument [%i] must be >= 0.0 and <= 1.0\n", i);
        passed = false;
      }
    }

    if (std::fabs(1.0 - sum) > 0.001) {
      fprintf(stderr, "--acgt arguments must sum to 1.0 +/- 0.001\n");
      passed = false;
    }
  }

  if (this->match_probability <= 0.0 || this->match_probability > 1.0) {
    fprintf(stderr, "--match must be > 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->period_decay <= 0.0 || this->period_decay > 1.0) {
    fprintf(stderr, "--decay must be > 0.0 and <= 1.0\n");
    passed = false;
  }

  // At 1 the background could never continue: no path is possible.
  if (this->transition_nr < 0.0 || this->transition_nr >= 1.0) {
    fprintf(stderr, "--nr must be >= 0.0 and < 1.0\n");
    passed = false;
  }

  if (this->transition_rn < 0.0 || this->transition_rn > 1.0) {
    fprintf(stderr, "--rn must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->transition_ri < 0.0 || this->transition_ri > 1.0) {
    fprintf(stderr, "--ri must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->transition_rd < 0.0 || this->transition_rd > 1.0) {
    fprintf(stderr, "--rd must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->transition_ii < 0.0 || this->transition_ii > 1.0) {
    fprintf(stderr, "--ii must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->transition_dd < 0.0 || this->transition_dd > 1.0) {
    fprintf(stderr, "--dd must be >= 0.0 and <= 1.0\n");
    passed = false;
  }

  if (this->split_threshold <= 0) {
    fprintf(stderr, "--split_threshold must be > 0.0\n");
    passed = false;
  }

  if (tune_fdr < 0.0 || tune_fdr > 1.0) {
    fprintf(stderr, "--tune_fdr must be >= 0 and <= 1.0\n");
    passed = false;
  }

  // --tune_file is a tuning grid, so it tunes on its own
  if (this->tune_only || this->tune_medium || this->tune_large ||
      this->tune_indels || !this->tune_param_path.empty()) {
    this->tune = true;
  }

  if (this->tune_medium && this->tune_large) {
    fprintf(stderr, "Cannot use both --tune_medium and --tune_large\n");
    passed = false;
  }

  if (!this->tune_param_path.empty() &&
      (this->tune_medium || this->tune_large)) {
    fprintf(
        stderr,
        "Cannot use both --tune_file and (--tune_medium or --tune_large).\n");
    passed = false;
  }

  int c = 0;
  if (this->ultra_out)
    c++;
  if (this->json_out)
    c++;
  if (this->bed_out)
    c++;

  if (c > 1) {
    if (this->out_file.empty()) {
      fprintf(stderr, "Output file path must be provided when using multiple "
                      "output formats .\n");
      passed = false;
    }
  }

  if (!(this->ultra_out || this->json_out || this->bed_out)) {
    this->ultra_out = true;
  }

  return passed;
}

bool Settings::parse_multi_input(int argc, const char **argv,
                                 std::string arg_str) {
  int new_argc;
  char **new_argv;
  string_to_args(arg_str, new_argc, new_argv);
  auto pair = combine_args(argc, argv, new_argc, new_argv);
  auto combined_argc = pair.first;
  auto combined_argv = pair.second;
  bool result = parse_input(combined_argc, (const char **)combined_argv);

  for (int i = 0; i < new_argc; ++i) {
    delete[] new_argv[i];
  }
  delete[] new_argv;

  for (int i = 0; i < combined_argc; ++i) {
    delete[] combined_argv[i];
  }
  delete[] combined_argv;

  return result;
}

unsigned long long Settings::stream_min_buffer() const {
  return StreamMinBuffer((long long)this->max_period,
                         (long long)this->max_insert,
                         (long long)this->max_delete);
}

// STREAM_DEFAULT_BUFFER_MINIMUMS times the smallest buffer these -p, -i
// and -d allow, or STREAM_DEFAULT_MIN_BUFFER columns if that is more; `why`
// (if given) says which.
long long Settings::default_matrix_buffer(BufferLimit *why) const {
  long long buffer =
      (long long)(STREAM_DEFAULT_BUFFER_MINIMUMS * this->stream_min_buffer());
  BufferLimit reason = BufferLimit::Minimum;
  if (buffer < STREAM_DEFAULT_MIN_BUFFER) {
    buffer = STREAM_DEFAULT_MIN_BUFFER;
    reason = BufferLimit::Floor;
  }
  // (A buffer past INT_MAX is an error, see assign_settings: the scores of
  // such a -p are not worth computing.)
  const long long most =
      buffer <= (long long)INT_MAX ? this->max_matrix_buffer() : buffer;
  if (buffer > most && most >= (long long)this->stream_min_buffer()) {
    buffer = most;
    reason = BufferLimit::Scores;
  }
  if (why)
    *why = reason;
  return buffer;
}

long long Settings::max_matrix_buffer() const {
  UModel probe((int)this->max_period + 1, (int)this->max_insert,
               (int)this->max_delete);
  this->configure_model(&probe);
  const unsigned long long most = probe.MaxExactColumns();
  // SequenceStream's matrix has 3 more columns than the buffer
  return most > 3 ? (long long)std::min<unsigned long long>(most - 3, LLONG_MAX)
                  : 0;
}

double Settings::matrix_bytes_per_column() const {
  double bytes =
      (double)(this->max_period + 1) * (sizeof(score_t) + sizeof(int));
  if (UsesBlockedKernel(this->max_insert, this->max_delete))
    bytes += (double)POSITION_EMISSION_ARRAYS * sizeof(score_t);
  return bytes;
}

namespace {

// The number of symbols of each sequence of a FASTA file, counted as
// SequenceWindow::ReadLine counts them (alphanumeric characters, '>' and ';'
// lines skipped), up to about limit symbols in all (truncated is then set).
// Empty when the file cannot be read.
std::vector<unsigned long long> SequenceLengths(const std::string &path,
                                                double limit, bool &truncated) {
  std::vector<unsigned long long> lengths;
  truncated = false;
  FILE *f = fopen(path.c_str(), "rb");
  if (f == nullptr)
    return lengths;
  // /dev/stdin (or /dev/fd/N) redirected from a file passes the S_ISREG
  // check but shares its offset with the descriptor the reader uses later:
  // put it back where it was.
  const off_t start = ftello(f);
  std::vector<char> buf(1 << 20);
  bool lineStart = true, skipLine = false;
  double total = 0;
  size_t got;
  while ((got = fread(buf.data(), 1, buf.size(), f)) > 0) {
    for (size_t i = 0; i < got; ++i) {
      char c = buf[i];
      if (c == '\n') {
        lineStart = true;
        skipLine = false;
        continue;
      }
      if (lineStart) {
        lineStart = false;
        if (c == '>') {
          lengths.push_back(0);
          skipLine = true;
          continue;
        }
        if (c == ';') {
          skipLine = true;
          continue;
        }
      }
      if (!skipLine && isalnum((unsigned char)c)) {
        if (lengths.empty())
          lengths.push_back(0);
        ++lengths.back();
        ++total;
      }
    }
    if (total >= limit) {
      truncated = true;
      break;
    }
  }
  if (start >= 0)
    fseeko(f, start, SEEK_SET);
  fclose(f);
  return lengths;
}

// The time (in model cells) for workers to take the units, in order, each
// to the first free one, as StreamScheduler hands out chunks.
double Makespan(const std::vector<double> &units, size_t workers) {
  std::priority_queue<double, std::vector<double>, std::greater<double>> free;
  for (size_t w = 0; w < workers; ++w)
    free.push(0.0);
  double end = 0;
  for (double u : units) {
    double t = free.top() + u;
    free.pop();
    free.push(t);
    end = std::max(end, t);
  }
  return end;
}

// What plan_threads models of a run.
struct RunModel {
  std::vector<unsigned long long> lengths;
  double cells = 0;       // per column
  double extension = 0;   // columns a chunk boundary costs twice
  double mostChunk = 0;   // longest chunk
  double fewestChunk = 0; // shortest chunk

  // The work units (in cells) with t threads and chunks of chunk symbols.
  void Units(size_t t, double chunk, std::vector<double> &out) const {
    out.clear();
    for (unsigned long long len : lengths) {
      if (len == 0)
        continue;
      double l = (double)len;
      if (t == 1) {
        out.push_back(l * cells);
      } else {
        for (double at = 0; at < l; at += chunk)
          out.push_back(
              (std::min(chunk, l - at) + (at + chunk < l ? extension : 0)) *
              cells);
      }
    }
  }

  // The predicted time with t threads, and in chunk the stream chunk
  // length that gives it: the fastest from mostChunk down (the longest on a
  // tie), trading the extensions of short chunks against the threads left
  // idle at the end by long ones.
  double Time(size_t t, double &chunk, std::vector<double> &scratch) const {
    chunk = mostChunk;
    if (t == 1) {
      Units(t, chunk, scratch);
      return Makespan(scratch, t);
    }
    double best = -1;
    for (double c = mostChunk; c >= fewestChunk; c *= PLAN_CHUNK_STEP) {
      Units(t, c, scratch);
      double time = Makespan(scratch, t);
      if (best < 0 || time < best * (1 - PLAN_TIE)) {
        best = time;
        chunk = c;
      }
      if ((double)scratch.size() >= PLAN_UNITS_PER_THREAD * (double)t)
        break; // shorter chunks only add extensions
    }
    return best;
  }
};

} // namespace

double Settings::model_cells() const {
  // As UMatrix::CreateMatrix counts them: the background row (order 0) and,
  // for each order 1..max_period, its match cell and min(order - 1, -i)
  // insertion and min(order - 1, -d) deletion cells
  double cells = 0;
  for (unsigned long long i = 0; i <= this->max_period; ++i) {
    cells += 1;
    cells += i <= this->max_insert ? (i > 1 ? i - 1 : 0) : this->max_insert;
    cells += i <= this->max_delete ? (i > 1 ? i - 1 : 0) : this->max_delete;
  }
  return cells;
}

unsigned long Settings::stream_read_window() const {
  unsigned long buffer = (unsigned long)this->matrix_buffer;
  if (this->threads <= 1)
    return buffer;
  unsigned long fine = STREAM_READ_WINDOW;
  if (this->stream_chunk > 0)
    fine = std::max<unsigned long>(
        STREAM_MIN_READ_WINDOW,
        (unsigned long)(this->stream_chunk / STREAM_WINDOWS_PER_CHUNK));
  return std::min(buffer, std::min(fine, STREAM_READ_WINDOW));
}

unsigned long long Settings::stream_chunk_windows() const {
  double read = (double)this->stream_read_window();
  double chunk = (double)this->stream_chunk;
  if (chunk <= 0) // not planned: about STREAM_CHUNK_CELLS of work
    chunk = std::floor(STREAM_CHUNK_CELLS / this->model_cells() / read) * read;
  return std::max(STREAM_MIN_CHUNK_WINDOWS,
                  (unsigned long long)std::ceil(chunk / read));
}

size_t Settings::stream_horizon_chunks(size_t threads) {
  // Each stream's own chunk and the next one, which it goes on into to
  // stitch, and the chunk being read
  return 2 * threads + 1;
}

long long Settings::stream_pool_windows() const {
  // One stream: the window it is fed and the one read meanwhile. With
  // threads: the chunks of the read horizon past the first one a stream
  // reads, that one, and a free chunk's worth so that a stream going on into
  // the next chunk always gets its windows (see StreamScheduler::Plan).
  if (this->threads <= 1)
    return 2;
  long long chunk = (long long)stream_chunk_windows();
  return (long long)(stream_horizon_chunks((size_t)this->threads) + 2) *
         chunk;
}

bool Settings::plan_threads() {
  this->threads_requested = this->threads;
  if (this->threads <= 1 || this->in_file.empty())
    return false;
  // Only a file can be read twice: a pipe would be used up here.
  struct stat st;
  if (stat(this->in_file.c_str(), &st) != 0 || !S_ISREG(st.st_mode))
    return false;

  RunModel model;
  model.cells = this->model_cells();
  const long long p = (long long)this->max_period;
  // A boundary costs at least the next chunk's warm-up and one check step
  // (see StreamScheduler); inside long repeats more, depending on the
  // sequence.
  model.extension =
      (double)StreamColdStart(p, (long long)this->max_insert,
                              (long long)this->max_delete) +
      (double)StreamKeepColumns(p, (long long)this->max_insert,
                                (long long)this->max_delete);
  // At most about STREAM_CHUNK_CELLS (2.2 Mb at -p 100), so that a repeat
  // across a boundary costs a few seconds at most; at least
  // STREAM_MIN_CHUNK_WINDOWS of the smallest read windows.
  model.fewestChunk =
      (double)STREAM_MIN_CHUNK_WINDOWS * (double)STREAM_MIN_READ_WINDOW;
  model.mostChunk =
      std::max(model.fewestChunk, STREAM_CHUNK_CELLS / model.cells);

  // A longer input keeps every thread busy anyway; it is not read further.
  const size_t asked = (size_t)this->threads;
  const double unit = model.mostChunk;
  bool truncated = false;
  model.lengths = SequenceLengths(
      this->in_file, PLAN_UNITS_PER_THREAD * (double)asked * unit, truncated);
  if (model.lengths.empty() || truncated)
    return false;
  // Every chunk length up to the longest sequence is considered: with the
  // input known (it is short enough to have been read), one chunk per
  // thread may be best.
  double longest = 0;
  for (unsigned long long len : model.lengths) {
    model.mostChunk = std::max(model.mostChunk, (double)len);
    longest = std::max(longest, (double)len);
  }

  // Every thread count up to PLAN_EVERY_THREADS, then counts PLAN_THREAD_STEP
  // apart, and the one asked for: each costs time in proportion to the
  // input read, which grows with -t.
  std::vector<size_t> counts;
  for (size_t t = 1; t <= asked;) {
    counts.push_back(t);
    if (t < PLAN_EVERY_THREADS)
      ++t;
    else
      t = std::max(t + 1, (size_t)std::ceil((double)t * PLAN_THREAD_STEP));
  }
  if (counts.back() != asked)
    counts.push_back(asked);
  std::vector<double> scratch;
  std::vector<double> time(counts.size()), chunk(counts.size());
  double best = -1;
  for (size_t i = 0; i < counts.size(); ++i) {
    time[i] = model.Time(counts[i], chunk[i], scratch);
    if (best < 0 || time[i] < best)
      best = time[i];
  }
  // The fewest threads within PLAN_MIN_GAIN of the fastest.
  size_t pick = counts.size() - 1;
  for (size_t i = 0; i < counts.size(); ++i) {
    if (time[i] <= (1 + PLAN_MIN_GAIN) * best) {
      pick = i;
      break;
    }
  }
  const size_t use = counts[pick];
  // A chunk longer than the longest sequence splits nothing (the same
  // units), but the reader keeps several chunks of windows: at a small -p
  // the longest chunk tried is gigabases.
  this->stream_chunk = (unsigned long long)std::min(
      chunk[this->force_threads ? counts.size() - 1 : pick],
      std::max(longest, model.fewestChunk));
  if (use >= asked || this->force_threads)
    return false;
  fprintf(stderr,
          "Warning: -t %zu lowered to %zu: from the sequence lengths, more "
          "threads are predicted to make this run less than %s%% faster. "
          "Use --force_threads to keep %zu.\n",
          asked, use, PlanGainPercent().c_str(), asked);
  this->threads = (int)use;
  return true;
}

void Settings::assign_settings() {
  if (!this->mask_file.empty()) {
    this->produce_mask = true;
  }

  this->a_freq = this->at / 2.0;
  this->t_freq = this->at / 2.0;
  this->c_freq = (1.0 - this->at) / 2.0;
  this->g_freq = (1.0 - this->at) / 2.0;

  if (this->acgt.size() == 4) {
    float sum = 0.0;
    for (int i = 0; i < 4; ++i) {
      sum += this->acgt[i];
    }

    this->a_freq = this->acgt[0] / sum;
    this->c_freq = this->acgt[1] / sum;
    this->g_freq = this->acgt[2] / sum;
    this->t_freq = this->acgt[3] / sum;
  }

  // (The default buffer and its limit depend on the model's scores, which
  // the frequencies above are part of.)
  const bool default_buffer = this->matrix_buffer == -1;
  if (default_buffer)
    this->matrix_buffer = this->default_matrix_buffer(nullptr);
  {
    unsigned long long need = this->stream_min_buffer();
    if (this->matrix_buffer < (long long)need) {
      if (!default_buffer)
        fprintf(stderr,
                "Warning: --matrix_buffer %lld raised to %llu, the smallest "
                "these -p, -i and -d allow\n",
                this->matrix_buffer, need);
      this->matrix_buffer = (long long)need;
    }
    if (this->matrix_buffer > (long long)INT_MAX - 3) {
      ThrowError("Error: --period %llu needs a matrix buffer of %lld columns, "
                 "more than the at most %d supported",
                 this->max_period, this->matrix_buffer, INT_MAX - 3);
    }
    // The scores are 32-bit integers (see score_t): how far they can move
    // over the matrix depends on the probabilities and -p.
    const long long most = this->max_matrix_buffer();
    if (this->matrix_buffer > most) {
      if (most < (long long)need)
        ThrowError("Error: -p %llu needs a matrix buffer of at least %llu "
                   "columns, more than the %lld these settings allow",
                   this->max_period, need, most);
      ThrowError("Error: --matrix_buffer %lld is more than the %lld columns "
                 "these settings allow",
                 this->matrix_buffer, most);
    }
  }

  if (this->no_split) {
    this->max_split = 0;
  }
}

void Settings::configure_model(UModel *mod) const {
  mod->periodDecay = this->period_decay;

  mod->SetMatchProbabilities(this->match_probability);
  mod->SetATCGProbabilities(this->a_freq, this->t_freq, this->c_freq,
                            this->g_freq);

  mod->tp_zeroToMatch = this->transition_nr;
  mod->tp_matchToZero = this->transition_rn;

  mod->tp_matchToInsertion = this->transition_ri;
  mod->tp_matchToDeletion = this->transition_rd;

  mod->tp_consecutiveInsertion = this->transition_ii;
  mod->tp_consecutiveDeletion = this->transition_dd;

  mod->CalculateScores();
}

namespace {
std::string SizeText(double bytes) {
  char buf[32];
  if (bytes >= 1024.0 * 1024 * 1024)
    snprintf(buf, sizeof(buf), "%.2f GB", bytes / (1024.0 * 1024 * 1024));
  else if (bytes < 1024.0 * 1024)
    snprintf(buf, sizeof(buf), "%.0f KB", bytes / 1024.0);
  else
    snprintf(buf, sizeof(buf), "%.1f MB", bytes / (1024.0 * 1024));
  return buf;
}
} // namespace

void Settings::print_memory_usage(FILE *out) {
  const double threads = (double)this->threads;
  const double columns = (double)this->matrix_buffer;
  const double perColumn = this->matrix_bytes_per_column();
  // The kept columns, and every state of the previous and current column
  const double matrix =
      columns * perColumn + 2.0 * this->model_cells() * sizeof(score_t);
  // The reader's windows
  const double input =
      (double)this->stream_read_window() *
      (double)std::max<long long>(1, this->stream_pool_windows());
  const double estimate = matrix * threads + input;
  // The paths kept inside long arrays with little variation
  const double kept = StreamSegmentBudget((double)(this->max_period + 1) *
                                          columns *
                                          (sizeof(score_t) + sizeof(int)));

  BufferLimit why;
  std::string reason = "set with --matrix_buffer";
  if (this->default_matrix_buffer(&why) == this->matrix_buffer) {
    switch (why) {
    case BufferLimit::Minimum:
      reason = "default: " + std::to_string(STREAM_DEFAULT_BUFFER_MINIMUMS) +
               " x the smallest the model allows, " +
               std::to_string(this->stream_min_buffer());
      break;
    case BufferLimit::Floor:
      reason = "default: at least " +
               std::to_string(STREAM_DEFAULT_MIN_BUFFER) + " columns";
      break;
    case BufferLimit::Scores:
      reason = "default: the most these settings allow";
      break;
    }
  }

  fprintf(out, "----------------------------\n");
  fprintf(out, "Model: periods up to %llu, %.0f states\n", this->max_period,
          this->model_cells());
  fprintf(out, "Threads: %i\n", this->threads);
  fprintf(out, "Matrix buffer: %lld columns (%s)\n", this->matrix_buffer,
          reason.c_str());
  fprintf(out, "Matrix per thread: %s (%.0f bytes per column)\n",
          SizeText(matrix).c_str(), perColumn);
  fprintf(out, "Paths kept per thread inside satellite arrays: up to %s\n",
          SizeText(kept).c_str());
  fprintf(out, "Estimated memory: %s to %s\n", SizeText(estimate).c_str(),
          SizeText(estimate + kept * threads).c_str());
  fprintf(out, "----------------------------\n");
  fprintf(out, "*Most sequence needs about the low end (plus some MB for the "
               "program); long satellite arrays can take up to the high "
               "end\n");
  fprintf(out, "*Results can depend on the matrix buffer and threads only "
               "inside repeats whose paths outgrow the memory kept for them "
               "(forced commits, counted by --stream_stats); a larger buffer "
               "uses more memory, not more time\n");
  if (this->in_file.empty() && this->threads > 1)
    fprintf(out, "*Give the input file too, so that --threads is planned as "
                 "in the real run\n");
  fprintf(out, "============================\n");
}

// `s` as the contents of a JSON string: '"', '\\' and control characters
// are escaped, so that paths and names with them still give valid JSON
std::string json_escape(const std::string &s) {
  std::string out;
  out.reserve(s.size() + 8);
  for (unsigned char c : s) {
    switch (c) {
    case '"':
      out += "\\\"";
      break;
    case '\\':
      out += "\\\\";
      break;
    case '\n':
      out += "\\n";
      break;
    case '\r':
      out += "\\r";
      break;
    case '\t':
      out += "\\t";
      break;
    default:
      if (c < 0x20) {
        char buf[8];
        snprintf(buf, sizeof(buf), "\\u%04x", c);
        out += buf;
      } else {
        out += (char)c;
      }
    }
  }
  return out;
}

std::string json_var(std::string name, std::string value) {
  return "\"" + name + "\": " + "\"" + json_escape(value) + "\",\n";
}

std::string json_var(std::string name, bool value) {
  if (value)
    return "\"" + name + "\": " + "true" + ",\n";
  else
    return "\"" + name + "\": " + "false" + ",\n";
}

std::string json_var(std::string name, int value) {
  return "\"" + name + "\": " + std::to_string(value) + ",\n";
}

std::string json_var(std::string name, float value) {
  return "\"" + name + "\": " + std::to_string(value) + ",\n";
}

std::string json_var(std::string name, unsigned long long value) {
  return "\"" + name + "\": " + std::to_string(value) + ",\n";
}

std::string json_var(std::string name, long long value) {
  return "\"" + name + "\": " + std::to_string(value) + ",\n";
}

#define JSONMACRO(NAME) json_string += json_var(#NAME, NAME)

// TODO: Update json_string to include correct tuning info
std::string Settings::json_string() {
  std::string json_string = "";
  JSONMACRO(args);

  JSONMACRO(in_file);

  JSONMACRO(out_file);
  JSONMACRO(pval);
  JSONMACRO(p_value_loc);
  JSONMACRO(p_value_scale);
  JSONMACRO(p_value_freq);

  JSONMACRO(ultra_out);
  JSONMACRO(json_out);
  JSONMACRO(bed_out);
  JSONMACRO(max_consensus_period);
  JSONMACRO(show_seq);
  JSONMACRO(show_deltas);
  JSONMACRO(show_trace);
  JSONMACRO(show_logo_nums);
  JSONMACRO(suppress_out);

  JSONMACRO(produce_mask);
  JSONMACRO(mask_file);
  JSONMACRO(mask_with_n);

  JSONMACRO(threads);
  JSONMACRO(force_threads);
  JSONMACRO(threads_requested);
  JSONMACRO(matrix_buffer);
  JSONMACRO(stream_stats);

  JSONMACRO(min_score);
  JSONMACRO(min_length);
  JSONMACRO(min_units);

  JSONMACRO(max_period);
  JSONMACRO(max_insert);
  JSONMACRO(max_delete);

  JSONMACRO(a_freq);
  JSONMACRO(c_freq);
  JSONMACRO(g_freq);
  JSONMACRO(t_freq);
  JSONMACRO(match_probability);

  JSONMACRO(period_decay);
  JSONMACRO(transition_nr);
  JSONMACRO(transition_rn);
  JSONMACRO(transition_ri);
  JSONMACRO(transition_rd);
  JSONMACRO(transition_ii);
  JSONMACRO(transition_dd);

  JSONMACRO(no_split);
  JSONMACRO(max_split);
  JSONMACRO(split_threshold);
  JSONMACRO(split_depth);
  JSONMACRO(min_split_window);
  json_string.pop_back();
  json_string.pop_back();
  json_string += "\n";

  return json_string;
}
#undef JSONMACRO

std::vector<std::string> small_tune_settings() {

  std::vector<std::string> settings;

  std::vector<float> match_settings = std::vector<float>{0.6, 0.75, 0.9};
  std::vector<float> at_settings = std::vector<float>{0.4, 0.5, 0.6};
  std::vector<float> repeat_start = std::vector<float>{0.001, 0.01};
  std::vector<float> repeat_stop = std::vector<float>{0.005, 0.05};

  for (auto match : match_settings) {
    for (auto at : at_settings) {
      for (int i = 0; i < 2; ++i) {
        std::string param_name = "-m " + std::to_string(match) + " ";
        param_name += "--at " + std::to_string(at) + " ";
        param_name += "--rn " + std::to_string(repeat_start[i]) + " ";
        param_name += "--nr " + std::to_string(repeat_stop[i]);
        settings.push_back(param_name);
      }
    }
  }

  return settings;
}

std::vector<std::string> medium_tune_settings() {

  std::vector<std::string> settings;

  std::vector<float> match_settings = std::vector<float>{0.6, 0.7, 0.8, 0.9};
  std::vector<float> at_settings = std::vector<float>{0.3, 0.4, 0.5, 0.6, 0.7};
  std::vector<float> repeat_start = std::vector<float>{0.001, 0.01};
  std::vector<float> repeat_stop = std::vector<float>{0.005, 0.05};

  for (auto match : match_settings) {
    for (auto at : at_settings) {
      for (int i = 0; i < 2; ++i) {

        std::string param_name = "-m " + std::to_string(match) + " ";
        param_name += "--at " + std::to_string(at) + " ";
        param_name += "--rn " + std::to_string(repeat_start[i]) + " ";
        param_name += "--nr " + std::to_string(repeat_stop[i]);
        settings.push_back(param_name);
      }
    }
  }

  return settings;
}

std::vector<std::string> large_tune_settings() {

  std::vector<std::string> settings;

  std::vector<float> match_settings = std::vector<float>{0.6, 0.7, 0.8, 0.9};
  std::vector<float> at_settings =
      std::vector<float>{0.3, 0.35, 0.4, 0.5, 0.6, 0.65, 0.7};
  std::vector<float> repeat_start = std::vector<float>{0.001, 0.005, 0.01};
  std::vector<float> repeat_stop = std::vector<float>{0.005, 0.01, 0.05};

  for (auto match : match_settings) {
    for (auto at : at_settings) {
      for (auto rep_start : repeat_start) {
        for (auto rep_stop : repeat_stop) {
          std::string param_name = "-m " + std::to_string(match) + " ";
          param_name += "--at " + std::to_string(at) + " ";
          param_name += "--rn " + std::to_string(rep_start) + " ";
          param_name += "--nr " + std::to_string(rep_stop);
          settings.push_back(param_name);
        }
      }
    }
  }

  return settings;
}

std::vector<std::string> tune_settings_for_path(std::string path) {
  std::vector<std::string> settings;
  std::ifstream file(path);

  if (!file.is_open()) {
    ThrowError("Failed to open settings file: %s", path.c_str());
  }

  std::string line;
  int line_num = 0;
  while (std::getline(file, line)) {
    ++line_num; // 1-based, for messages
    if (!line.empty()) {
      int argc;
      char **argv;
      string_to_args(line, argc, argv);
      Settings *test_settings = new Settings();
      test_settings->prepare_settings();
      if (!test_settings->parse_input(argc, (const char **)argv)) {
        ThrowError("Invalid arguments on line %d in tune file. \"%s\"",
                   line_num, line.c_str());
      }

      for (int i = 0; i < argc; ++i) {
        delete[] argv[i];
      }
      delete[] argv;
      delete test_settings;

      settings.push_back(line);
    }
  }

  file.close();
  return settings;
}

void string_to_args(const std::string &str, int &argc, char **&argv) {
  std::istringstream iss(str);
  std::vector<std::string> tokens;
  std::string token;

  while (iss >> token) {
    tokens.push_back(token);
  }

  argc = tokens.size();

  argv = new char *[argc + 1];

  for (int i = 0; i < argc; ++i) {
    argv[i] = new char[tokens[i].length() + 1];
    std::strcpy(argv[i], tokens[i].c_str());
  }

  argv[argc] = nullptr;
}

std::pair<int, char **> combine_args(int argc1, const char **argv1, int argc2,
                                     char **argv2) {
  int combinedArgc = argc1 + argc2;
  char **combinedArgv = new char *[combinedArgc + 1];

  for (int i = 0; i < argc1; ++i) {
    combinedArgv[i] = new char[std::strlen(argv1[i]) + 1];
    std::strcpy(combinedArgv[i], argv1[i]);
  }

  for (int i = 0; i < argc2; ++i) {
    combinedArgv[argc1 + i] = new char[std::strlen(argv2[i]) + 1];
    std::strcpy(combinedArgv[argc1 + i], argv2[i]);
  }

  combinedArgv[combinedArgc] = nullptr;
  return std::make_pair(combinedArgc, combinedArgv);
}