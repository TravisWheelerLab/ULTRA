#include "cli.hpp"
#include "mask.hpp"
#include "ultra.hpp"
#include "UltraError.hpp"
#include <new> // for std::bad_alloc
#include <string>
#include <sys/stat.h>
#include <unistd.h>

int main_wrapper(int argc, const char *argv[]) {
  Settings *settings = new Settings();
  settings->prepare_settings();
  if (!settings->parse_input(argc, argv)) {
    exit(1);
  }

  settings->assign_settings();
  // Before anything is printed or written (access does not open it, which
  // could upset a pipe's writer)
  if (!settings->show_memory && !settings->in_file.empty()) {
    struct stat st;
    if (access(settings->in_file.c_str(), R_OK) != 0 ||
        (stat(settings->in_file.c_str(), &st) == 0 && S_ISDIR(st.st_mode))) {
      fprintf(stderr, "Unable to open file: %s\n", settings->in_file.c_str());
      exit(1);
    }
  }
  // Opened before the analysis, so that a bad mask path fails at once
  FILE *maskOut = nullptr;
  if (!settings->show_memory && settings->produce_mask) {
    maskOut = fopen(settings->mask_file.c_str(), "w");
    if (maskOut == nullptr) {
      fprintf(stderr, "Unable to open mask file %s\n",
              settings->mask_file.c_str());
      exit(1);
    }
  }
  if (!settings->tune)
    settings->plan_threads();
  settings->print_memory_usage(settings->show_memory ? stdout : stderr);
  if (settings->show_memory) {
    exit(0);
  }

  // Tuning
  std::vector<unsigned long long> coverage;
  std::vector<unsigned long long> shuffled_coverage;
  std::vector<std::string> param_strings;
  unsigned long long seq_length = 0;
  if (settings->tune) {

    if (settings->tune_param_path.empty()) {
      if (settings->tune_medium)
        param_strings = medium_tune_settings();
      else if (settings->tune_large)
        param_strings = large_tune_settings();
      else
        param_strings = small_tune_settings();
    } else {
      param_strings = tune_settings_for_path(settings->tune_param_path);
    }

    // Run ULTRA on each parameter set
    printf("Performing parameter search...\n");
    printf("Coverage, False Discovery Rate, Parameters\n");

    int best_coverage_index = -1;
    double best_coverage = 0.0;
    for (auto arg_string : param_strings) {
      unsigned long cvg_tmp;
      double real_coverage = 0;
      double false_coverage = 0;

      Settings search_setting;
      search_setting.prepare_settings();
      search_setting.set_multi_option();
      if (!search_setting.parse_multi_input(argc, argv, arg_string)) {
        exit(1);
      }
      search_setting.assign_settings();

      if (!search_setting.tune_indels) {
        search_setting.max_insert = 0;
        search_setting.max_delete = 0;
      }
      search_setting.suppress_out = true;
      search_setting.hide_settings = true;
      search_setting.produce_mask = true;
      search_setting.no_split = true;
      search_setting.max_split = 0;
      search_setting.ultra_out = false;
      search_setting.json_out = false;
      search_setting.bed_out = false;
      // The search runs write nothing, so they must not open (and so empty)
      // the -o file
      search_setting.out_file.clear();

      // We first get the normal coverage
      auto ultra = new Ultra(&search_setting);
      ultra->AnalyzeFile();
      ultra->OutputRepeats(true);
      seq_length = ultra->reader->fastaReader->total_seq_length;
      cvg_tmp = ultra->Coverage();
      real_coverage = (double)cvg_tmp / (double)seq_length;
      coverage.push_back(cvg_tmp);
      delete ultra;

      // Next we get our shuffled coverage
      ultra = new Ultra(&search_setting);
      ultra->shuffleSequence = true;
      ultra->AnalyzeFile();
      ultra->OutputRepeats(true);
      cvg_tmp = ultra->Coverage();
      false_coverage = (double)cvg_tmp / (double)seq_length;
      shuffled_coverage.push_back(cvg_tmp);
      delete ultra;

      double fdr = 1.0;
      if (real_coverage > 0.0) {
        fdr = false_coverage / real_coverage;
      }

      if (fdr <= settings->tune_fdr) {
        if (real_coverage > best_coverage) {
          best_coverage = real_coverage;
          best_coverage_index = coverage.size() - 1;
        }
      }

      printf("(%zu/%zu): %.5f, %.5f, %s\n", (coverage.size()),
             param_strings.size(), real_coverage, fdr, arg_string.c_str());
    }

    printf("----------------------------\n");
    if (best_coverage_index >= 0) {
      double real_coverage =
          (double)coverage[best_coverage_index] / (double)seq_length;
      double false_coverage =
          (double)shuffled_coverage[best_coverage_index] / (double)seq_length;
      double fdr = false_coverage / real_coverage;

      printf("Best coverage within FDR limit (%.3f): %.5f, %.5f, %s\n", settings->tune_fdr, real_coverage,
             fdr, param_strings[best_coverage_index].c_str());

      delete settings;
      settings = new Settings();
      settings->prepare_settings();
      settings->set_multi_option();
      if (!settings->parse_multi_input(argc, argv,
                                       param_strings[best_coverage_index])) {
        exit(1);
      }
      settings->assign_settings();
    } else {
      printf("No parameters found within FDR limit (%.3f).\n", settings->tune_fdr);
      exit(0);
    }

    if (settings->tune_only) {
      exit(0);
    }
  }

  auto ultra = new Ultra(settings);
  ultra->AnalyzeFile();
  ultra->OutputRepeats(true);
  unsigned long long true_coverage = ultra->Coverage();
  unsigned long long shuff_coverage = 0;
  if (maskOut != nullptr) {
    OutputMaskedFASTA(settings->in_file, maskOut, ultra->masks_for_seq,
                      settings->mask_with_n);
    fclose(maskOut);
  }
  if (ultra->reader->fastaReader->total_seq_length == 0)
    fprintf(stderr, "Warning: no sequence found in %s\n",
            settings->in_file.c_str());
  if (!settings->disable_summary) {
    seq_length = ultra->reader->fastaReader->total_seq_length;
    // (0, not nan, for an input without sequence)
    double coverage_ratio =
        seq_length > 0 ? (double)true_coverage / (double)seq_length : 0.0;
    printf("----------------------------\n");
    printf("Annotation Coverage: %.4f (%llu / %llu)\n", coverage_ratio, true_coverage, seq_length);
  }

  delete ultra;
  if (settings->estimate_fdr) {
    settings->suppress_out = true;
    settings->hide_settings = true;
    settings->produce_mask = true;
    settings->no_split = true;
    settings->max_split = 0;
    settings->ultra_out = false;
    settings->json_out = false;
    settings->bed_out = false;
    settings->out_file = "";
    ultra = new Ultra(settings);
    ultra->shuffleSequence = true;
    ultra->AnalyzeFile();
    ultra->OutputRepeats(true);
    shuff_coverage = ultra->Coverage();
    if (true_coverage == 0) {
      printf("Estimated false discovery rate: undefined (no repeats "
             "found)\n");
    } else {
      float fdr = (float)shuff_coverage / (float)true_coverage;
      printf("Estimated false discovery rate: %g\n", fdr);
    }
  }

  return 0;
}

int main(int argc, const char *argv[]) {
  char *reserve_memory = (char *)malloc(65536);
  try {
    int r = main_wrapper(argc, argv);
    return r;
  } catch (const std::bad_alloc &e) {
    free(reserve_memory); // room to print the messages below
    std::cerr << "Memory allocation failed: " << e.what() << std::endl;
    std::cerr << "Your model may be too large to fit in memory" << std::endl;
    std::cerr << "Try running: ultra --mem <your arguments> to see expected "
                 "memory usage"
              << std::endl;
  } catch (const UltraError &e) {
    std::cerr << e.what() << std::endl;
  } catch (const std::exception &e) {
    std::cerr << "Standard exception caught: " << e.what() << std::endl;
  } catch (...) {
    std::cerr << "Unknown exception caught!" << std::endl;
  }
  return 1;
}
