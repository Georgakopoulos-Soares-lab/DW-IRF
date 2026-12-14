/***************************************************************/
/*                                                             */
/*       Inverted Repeats Finder                               */
/*       written by Gary Benson                                */
/*                                                             */
/*       started 02-08-01                                      */
/*                                                             */
/*                                                             */
/***************************************************************/

/* Modified for DW-IRF, introduced June 2026. Source snapshot: 2026-11-26.
 * Derived from IRF 3.09 (GNU AGPL v3 or later). See docs/licensing.md.
 * Archit Patil's original DW-IRF contributions: AGPL-3.0-or-later.
 */

#include <stdio.h>
#include <stddef.h> /* has size_t definition */
#include <stdlib.h> /* has calloc definition */
#include <ctype.h>  /* includes toupper(c) */
#include <string.h> /* includes strncat() */
#include <math.h>   /* for ceil function */
#include <sys/time.h>
#include <stdint.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <sys/file.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <signal.h>
#include <unistd.h>

//#define EASY_LIFE_DEBUG

#include "easylife.h"
#include "memorycheck.h"
#include "test.interval.sums.h"  /* added by Gary Benson 12/04/02 for testing */
#include "irf.h"
#include "centerlist.h" /* routines for the centerlists */
#include "krunsums2Anewt.h"
#include "intervals.h"  /* routines for intervals */
#include "centerlist.11.03.h" /* routines for match element linked lists 
                                 Gary Benson 11/05/03 */
#include "centertag.h"  /* routines for tags */
#include "new.centerlists.h"
#include "irfrun.h"
#include "print.interval.sums.h"  /* added by Gary Benson 12/04/02 for testing */
#include "profiler.h"
#include "align.h"

/*******************************************************************/
/******************** DW-IRF distance window ***********************/
/*******************************************************************/
/*
   Distance-Windowed IRF (DW-IRF)

   Self-contained local DW-IRF source. Edit this file directly; this build does
   not patch or call the original IRF checkout.

   Core change relative to BL-IRF:

       keep an active tuple history containing only previous tuple positions j
       whose displacement from the current scan position i satisfies

           DW_IRF_D - DW_IRF_W <= i - j <= DW_IRF_D + DW_IRF_W

   This is a lagged distance-window history: memory scales with O(2W), not
   O(D+W). Accepted tuple matches are still passed into IRF's original center
   accumulation, interval tests, narrowband elongation, reporting, and
   redundancy filtering.

   Tuple stream mapping:
       0 = all tuple streams
       1 = t4 only
       2 = t5 only
       3 = t7 only (default)

   Runtime overrides:
       DW_IRF_D
       DW_IRF_W
       DW_IRF_INTERVAL_SIZE
       DW_IRF_TUPLE_INDEX
       DW_IRF_DEBUG_HISTORY=1
*/

#define DW_IRF_D_DEFAULT 1000
#define DW_IRF_W_DEFAULT 1200
#define DW_IRF_INTERVAL_SIZE_DEFAULT 1200
#define DW_IRF_TUPLE_INDEX_DEFAULT 3

static int DWIRF_loaded = 0;
static int DWIRF_D = DW_IRF_D_DEFAULT;
static int DWIRF_W = DW_IRF_W_DEFAULT;
static int DWIRF_interval_size = DW_IRF_INTERVAL_SIZE_DEFAULT;
static int DWIRF_tuple_index = DW_IRF_TUPLE_INDEX_DEFAULT;
static int DWIRF_debug_history = 0;
static int DWIRF_center_only = 0;
static double DWIRF_runtime_limit_seconds = 0.0;
static int DWIRF_runtime_limit_reached = 0;
static int DWIRF_cap_inward_alignment = 0;
static int DWIRF_alignment_cap_extra = 100;
static int DWIRF_cap_outward_alignment = 0;
static int DWIRF_outward_alignment_cap_extra = 100;
static int DWIRF_outward_alignment_cap_rows = 0;
static int DWIRF_selective_refinement = 0;
static int DWIRF_refine_inward_on_cap = 0;
static int DWIRF_refine_outward_on_cap = 0;
static int DWIRF_refinement_cap_rows = 0;
static int DWIRF_refine_require_final_score_positive = 1;
static int DWIRF_refine_require_capped_success = 0;
static int DWIRF_c2_preserve_capped_gate = 0;
static int DWIRF_refine_min_terminal_rowscore = 1;
static int DWIRF_suppress_nearby_alignout = 0;
static int DWIRF_center_cluster_bp = 50;
static int DWIRF_right_cluster_bp = 600;
static int DWIRF_compare_capped_vs_full_alignin = 0;
static int DWIRF_compare_alignin_sample_rate = 1000;
static int DWIRF_compare_alignin_max_cases = 200;
static const char *DWIRF_compare_alignin_tsv_path = NULL;
static FILE *DWIRF_compare_alignin_tsv_fp = NULL;
static int DWIRF_cache_rejected_spread_centers = 0;
static int DWIRF_reject_center_cluster_bp = 50;
static int DWIRF_reject_right_cluster_bp = 600;
static int DWIRF_reject_cache_ttl_bp = 2400;
static int DWIRF_min_report_arm = 0;
static double DWIRF_center_threshold_multiplier = 1.0;
static int DWIRF_cache_post_alignout_dup_rejections = 0;
static int DWIRF_post_alignout_dup_cache_radius = 1200;
static int DWIRF_adaptive_prealign_chain_filter = 0;
static int DWIRF_duplicate_criteria_mode = 0; /* 0=default center+right-scan, 1=contained left/right scan */
#define DWIRF_CHAIN_SIDE_PROBE_MODE_SCAN 1
#define DWIRF_CHAIN_SIDE_PROBE_MODE_FRONTIER 2
#define DWIRF_CHAIN_FILTER_MODE_LEGACY 0
#define DWIRF_CHAIN_FILTER_MODE_RELAXED 1
#define DWIRF_CHAIN_FILTER_MODE_AGGRESSIVE 2
static int DWIRF_chain_filter_mode = DWIRF_CHAIN_FILTER_MODE_LEGACY;
static int DWIRF_chain_side_throttle_enabled = 0;
static int DWIRF_chain_side_probe_mode = DWIRF_CHAIN_SIDE_PROBE_MODE_SCAN;
static int DWIRF_chain_side_failure_activate_count = 100;
static int DWIRF_chain_side_probe_min_bp = 20000;
static int DWIRF_chain_side_probe_max_bp = 50000;
static int DWIRF_chain_side_frontier_bin_bp = 25000;
static int DWIRF_chain_side_frontier_probes_per_bin = 3;
static int DWIRF_chain_side_probe_failure_weight = 20;
static int DWIRF_chain_side_failure_max_score = 1000;
static int DWIRF_chain_side_extension_min_arm = 1000;
static int DWIRF_chain_side_extension_min_bp = 1000;
static int DWIRF_chain_side_extension_credit = 200;
static int DWIRF_shared_ir_cache_mode = 0; /* 0=none, 1=local, 2=shared-in-process */
static const char *DWIRF_shared_ir_cache_skips_tsv_path = NULL;
static FILE *DWIRF_shared_ir_cache_skips_tsv_fp = NULL;
static const char *DWIRF_shared_ir_cache_publications_tsv_path = NULL;
static FILE *DWIRF_shared_ir_cache_publications_tsv_fp = NULL;
static const char *DWIRF_shared_ir_cache_stats_tsv_path = NULL;
static const char *DWIRF_shared_ir_cache_mmap_path = NULL;
static long long DWIRF_shared_ir_cache_mmap_capacity = 2000000;
static int DWIRF_shared_ir_cache_mmap_center_bin_size = 8192;
static int DWIRF_stage_metrics_enabled = 0;
int DWIRF_frontend_metrics_enabled = 0;
int DWIRF_struct_metrics_enabled = 0;
int DWIRF_criteria_audit_metrics_enabled = 0;
static int DWIRF_simcode_metrics_enabled = 0;
static const char *DWIRF_stage_diagnostic_out_dir = NULL;
static long long DWIRF_stage_sample_limit = 0;
static double DWIRF_stage_sample_rate = 0.0;
static int DWIRF_stage_sample_reasons = 1;
static FILE *DWIRF_stage_sample_tsv_fp = NULL;
static const char *DWIRF_adaptive_prealign_skip_tsv_path = NULL;
static FILE *DWIRF_adaptive_prealign_skip_tsv_fp = NULL;
static const char *DWIRF_adaptive_chain_stats_tsv_path = NULL;
static const char *DWIRF_alignout_tsv_path = NULL;
static FILE *DWIRF_alignout_tsv_fp = NULL;
static const char *DWIRF_alignin_candidate_tsv_path = NULL;
static FILE *DWIRF_alignin_candidate_tsv_fp = NULL;
static const char *DWIRF_centerseen_debug_tsv_path = NULL;
static FILE *DWIRF_centerseen_debug_tsv_fp = NULL;
static long long DWIRF_alignin_candidate_id = 0;
static const char *DWIRF_current_chrom_name = "";
static const char *DWIRF_center_csv_path = NULL;
static FILE *DWIRF_center_csv_fp = NULL;
static long DWIRF_centers_passing_interval = 0;
static long DWIRF_active_positions[MAXTUPLESIZES+1];
static long DWIRF_max_active_positions[MAXTUPLESIZES+1];
static long DWIRF_inserted_positions[MAXTUPLESIZES+1];
static long DWIRF_removed_positions[MAXTUPLESIZES+1];
static long DWIRF_rejected_debug_matches[MAXTUPLESIZES+1];
static int DWIRF_history_width = 0;
static int DWIRF_effective_lower_distance = 1;
static int DWIRF_use_full_history_map = 0;
static const char *DWIRF_full_history_map_dir = NULL;
static int DWIRF_full_history_scan_pos[MAXTUPLESIZES+1];
static void *DWIRF_full_history_mmap_base[MAXTUPLESIZES+1];
static size_t DWIRF_full_history_mmap_size[MAXTUPLESIZES+1];
#define DWIRF_FULL_HISTORY_MAGIC 0x4457495246484d31ULL
#define DWIRF_FULL_HISTORY_VERSION 1
int DWIRF_alignment_row_limit = 0;

long long DWIRF_prof_tuple_matches_visited = 0;
long long DWIRF_prof_tuple_matches_accepted = 0;
long long DWIRF_prof_add_tuple_match_to_center3_calls = 0;
long long DWIRF_prof_intervalmatches3_calls = 0;
long long DWIRF_prof_test_interval_criteria_calls = 0;
long long DWIRF_prof_test_interval_criteria_passes = 0;
static long long DWIRF_criteria_audit_checked_calls = 0;
static long long DWIRF_criteria_audit_pass_matches = 0;
static long long DWIRF_criteria_audit_pass_mismatches = 0;
static long long DWIRF_criteria_audit_legacy_interval_passes = 0;
static long long DWIRF_criteria_audit_interval_passes = 0;
static long long DWIRF_criteria_audit_mismatch_rows_written = 0;
static double DWIRF_criteria_audit_max_abs_sum_difference = 0.0;
static double DWIRF_criteria_audit_max_abs_tmatch_difference = 0.0;
static int DWIRF_criteria_audit_first_mismatch_scan_i = -1;
static int DWIRF_criteria_audit_first_mismatch_t = -1;
static int DWIRF_criteria_audit_first_mismatch_c = -1;
static int DWIRF_criteria_audit_first_mismatch_delta = -1;
static int DWIRF_criteria_audit_first_mismatch_legacy_pass = -1;
static int DWIRF_criteria_audit_first_mismatch_audit_pass = -1;
static double DWIRF_criteria_audit_first_mismatch_legacy_t_matches = 0.0;
static double DWIRF_criteria_audit_first_mismatch_audit_t_matches = 0.0;
static double DWIRF_criteria_audit_first_mismatch_legacy_sum = 0.0;
static double DWIRF_criteria_audit_first_mismatch_audit_sum = 0.0;
static double DWIRF_criteria_audit_first_mismatch_range_max = 0.0;
#define DWIRF_CRITERIA_AUDIT_HIST_BINS 16
static long long DWIRF_criteria_audit_occupied_hist[DWIRF_CRITERIA_AUDIT_HIST_BINS];
static long long DWIRF_criteria_audit_window_slots_hist[DWIRF_CRITERIA_AUDIT_HIST_BINS];
static long long DWIRF_criteria_audit_occupied_sum = 0;
static long long DWIRF_criteria_audit_occupied_max = 0;
static long long DWIRF_criteria_audit_window_slots_sum = 0;
static long long DWIRF_criteria_audit_window_slots_max = 0;
#define DWIRF_SIMCODE_PROFILE_CODE_COUNT 16384
#define DWIRF_SIMCODE_PROFILE_TOP_N 50
static unsigned long long DWIRF_simcode_nodes_visited[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_nodes_in_window[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_nodes_rejected_too_close[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_nodes_rejected_too_far[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_breaks_after_old_window[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_add_tuple_match_calls[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_interval_passes[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_alignin_calls[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_alignout_calls[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_final_reports[DWIRF_SIMCODE_PROFILE_CODE_COUNT];
static unsigned long long DWIRF_simcode_nodes_visited_total = 0;
static unsigned long long DWIRF_simcode_nodes_in_D_window = 0;
static unsigned long long DWIRF_simcode_nodes_rejected_too_close_total = 0;
static unsigned long long DWIRF_simcode_nodes_rejected_too_far_total = 0;
static unsigned long long DWIRF_simcode_breaks_after_old_window_total = 0;
static double DWIRF_simcode_profile_tuple_processing_seconds = 0.0;
static double DWIRF_simcode_profile_simcode_walk_seconds = 0.0;
long long DWIRF_prof_centerseen_hits = 0;
long long DWIRF_prof_centerseen_misses = 0;
long long DWIRF_prof_alignin_calls = 0;
long long DWIRF_prof_alignout_calls = 0;
long long DWIRF_prof_alignin_successes = 0;
long long DWIRF_prof_alignout_successes = 0;
long long DWIRF_prof_capped_alignin_score_passes = 0;
long long DWIRF_prof_capped_alignin_rowlimit_score_passes = 0;
long long DWIRF_prof_success_gated_refinement_eligible = 0;
long long DWIRF_prof_c2_preserved_capped_gate_centers = 0;
long long DWIRF_prof_alignin_refinements_attempted = 0;
long long DWIRF_prof_alignin_refinements_successful = 0;
long long DWIRF_prof_alignout_refinements_attempted = 0;
long long DWIRF_prof_alignout_refinements_successful = 0;
long long DWIRF_prof_alignin_classlength_total_before = 0;
long long DWIRF_prof_alignin_classlength_total_after = 0;
long long DWIRF_prof_alignout_classlength_total_before = 0;
long long DWIRF_prof_alignout_classlength_total_after = 0;
int DWIRF_prof_alignin_classlength_max_before = 0;
int DWIRF_prof_alignin_classlength_max_after = 0;
int DWIRF_prof_alignout_classlength_max_before = 0;
int DWIRF_prof_alignout_classlength_max_after = 0;
long long DWIRF_alignout_candidates_before_suppression[MAXTUPLESIZES+1];
long long DWIRF_alignout_calls_after_suppression[MAXTUPLESIZES+1];
long long DWIRF_alignout_suppressed_nearby[MAXTUPLESIZES+1];
long long DWIRF_outputs_after_suppression[MAXTUPLESIZES+1];
long long DWIRF_rejected_center_cache_skips = 0;
long long DWIRF_raw_outputs_before_min_report_arm = 0;
long long DWIRF_final_outputs_after_min_report_arm = 0;
long long DWIRF_outputs_suppressed_min_report_arm = 0;
long long DWIRF_post_alignout_dup_cache_entries_added = 0;
long long DWIRF_post_alignout_dup_cache_pre_alignin_checks = 0;
long long DWIRF_post_alignout_dup_cache_pre_alignin_hits = 0;
long long DWIRF_prealign_skip_normal_radius = 0;
long long DWIRF_prealign_skip_dup_cache = 0;
long long DWIRF_prealign_skip_adaptive_radius_total = 0;
long long DWIRF_prealign_skip_adaptive_radius_only = 0;
long long DWIRF_shared_ir_strict_queries = 0;
long long DWIRF_shared_ir_strict_comparisons = 0;
long long DWIRF_prealign_skip_shared_ir_strict_total = 0;
long long DWIRF_prealign_skip_shared_ir_strict_level1 = 0;
long long DWIRF_prealign_skip_shared_ir_strict_chain_member = 0;
long long DWIRF_shared_chain_queries = 0;
long long DWIRF_shared_chain_comparisons = 0;
long long DWIRF_prealign_skip_shared_chain_total = 0;
long long DWIRF_prealign_skip_shared_chain_union_total = 0;
long long DWIRF_prealign_skip_shared_chain_raw_union_total = 0;
long long DWIRF_chain_side_throttle_queries = 0;
long long DWIRF_chain_side_throttle_probe_runs = 0;
long long DWIRF_chain_side_throttle_failures = 0;
long long DWIRF_chain_side_throttle_extension_credits = 0;
long long DWIRF_prealign_skip_chain_side_throttle = 0;
long long DWIRF_boundary_failure_cache_entries = 0;
long long DWIRF_boundary_failure_cache_evidence_added = 0;
long long DWIRF_boundary_failure_cache_probe_runs = 0;
long long DWIRF_boundary_failure_cache_cleared_by_output = 0;
long long DWIRF_prealign_skip_boundary_failure_cache = 0;
long long DWIRF_shared_ir_publish_attempts = 0;
long long DWIRF_shared_ir_inserted_level1 = 0;
long long DWIRF_shared_ir_duplicate_not_inserted = 0;
long long DWIRF_shared_ir_attached_to_existing_chain = 0;
long long DWIRF_shared_ir_promoted_to_new_chain = 0;
long long DWIRF_shared_ir_promoted_members_removed_from_level1 = 0;
long long DWIRF_shared_chains_created = 0;
long long DWIRF_shared_chains_updated = 0;
long long DWIRF_shared_chains_active = 0;
long long DWIRF_shared_chains_merged = 0;
long long DWIRF_shared_chain_members_merged = 0;
int DWIRF_shared_chain_span_margin_base = 5000;
int DWIRF_shared_chain_span_margin_step = 1000;
int DWIRF_shared_chain_span_margin_max = 50000;
long long DWIRF_shared_cache_snapshot_version = 0;
long long DWIRF_shared_cache_snapshot_refreshes = 0;
long long DWIRF_shared_cache_snapshot_records_strict = 0;
long long DWIRF_shared_cache_snapshot_records_chain = 0;
long long DWIRF_shared_filter_alignin_before = 0;
long long DWIRF_shared_filter_alignin_after = 0;
long long DWIRF_dup_cache_add_suppressed_by_latest_shared_strict_hit = 0;
long long DWIRF_shared_mmap_attached = 0;
long long DWIRF_shared_mmap_publish_attempts = 0;
long long DWIRF_shared_mmap_publish_success = 0;
long long DWIRF_shared_mmap_publish_overflow = 0;
long long DWIRF_shared_mmap_records_evicted = 0;
long long DWIRF_shared_mmap_records_active_after_evict = 0;
long long DWIRF_shared_mmap_eviction_passes = 0;
long long DWIRF_shared_mmap_records_seen = 0;
long long DWIRF_shared_mmap_strict_queries = 0;
long long DWIRF_shared_mmap_strict_comparisons = 0;
long long DWIRF_shared_mmap_chain_queries = 0;
long long DWIRF_shared_mmap_chain_comparisons = 0;
long long DWIRF_prealign_skip_shared_mmap_strict = 0;
long long DWIRF_prealign_skip_shared_mmap_chain = 0;
int DWIRF_shared_largest_strict_radius = 0;
double DWIRF_shared_cache_query_seconds = 0.0;
double DWIRF_shared_cache_publish_lock_wait_seconds = 0.0;
double DWIRF_shared_cache_publish_lock_hold_seconds = 0.0;
double DWIRF_shared_cache_index_build_seconds = 0.0;
double DWIRF_shared_mmap_eviction_seconds = 0.0;
double DWIRF_shared_mmap_lock_wait_seconds = 0.0;
long long DWIRF_stage_alignout_duplicate_or_contained = 0;
long long DWIRF_stage_alignout_nonduplicate = 0;
long long DWIRF_stage_alignout_sub_min_arm_strict_anchor = 0;
long long DWIRF_stage_published_strict_anchors_total = 0;
long long DWIRF_stage_published_strict_anchors_sub_min_arm = 0;
long long DWIRF_stage_published_chain_eligible_reports = 0;
double DWIRF_stage_total_runtime_seconds = 0.0;
double DWIRF_stage_prealign_strict_lookup_seconds = 0.0;
double DWIRF_stage_prealign_dup_cache_lookup_seconds = 0.0;
double DWIRF_stage_prealign_chain_lookup_seconds = 0.0;
double DWIRF_stage_post_alignout_duplicate_seconds = 0.0;
double DWIRF_stage_shared_publish_seconds = 0.0;
double DWIRF_stage_diagnostic_logging_seconds = 0.0;
long long DWIRF_adaptive_chains_created = 0;
long long DWIRF_adaptive_chains_active = 0;
long long DWIRF_adaptive_largest_chain_count = 0;
int DWIRF_adaptive_largest_learned_radius = 0;
int DWIRF_adaptive_largest_cap = 0;
int DWIRF_adaptive_largest_current_radius = 0;
int DWIRF_adaptive_largest_scan_margin = 0;
long long DWIRF_alignout_call_id = 0;
long long DWIRF_compare_alignin_seen_candidates = 0;
long long DWIRF_compare_alignin_samples = 0;
long long DWIRF_compare_alignin_full_passes = 0;
long long DWIRF_compare_alignin_capped_passes = 0;
double DWIRF_prof_seed_scan_seconds = 0.0;
double DWIRF_prof_interval_tests_seconds = 0.0;
double DWIRF_prof_centerseen_seconds = 0.0;
double DWIRF_prof_rejected_cache_lookup_seconds = 0.0;
double DWIRF_prof_support_filter_seconds = 0.0;
double DWIRF_prof_alignin_seconds = 0.0;
double DWIRF_prof_alignin_refinement_seconds = 0.0;
double DWIRF_prof_alignout_seconds = 0.0;
double DWIRF_prof_alignout_refinement_seconds = 0.0;
double DWIRF_prof_output_seconds = 0.0;
double DWIRF_prof_intervalmatches3_seconds = 0.0;
double DWIRF_prof_test_interval_criteria_seconds = 0.0;
long long DWIRF_prof_update_running_minmax_calls = 0;
long long DWIRF_prof_update_running_minmax_cleared_centers = 0;
long long DWIRF_prof_add_tuple_match_continuations = 0;
long long DWIRF_prof_add_tuple_match_new_entries = 0;
long long DWIRF_prof_shift_interval_pointer_calls = 0;
long long DWIRF_prof_history_update_calls = 0;
long long DWIRF_prof_history_insert_calls = 0;
long long DWIRF_prof_history_remove_calls = 0;
long long DWIRF_prof_history_unlink_calls = 0;
long long DWIRF_prof_tuple_processing_calls = 0;
long long DWIRF_prof_simcode_walk_calls = 0;
double DWIRF_prof_update_running_minmax_seconds = 0.0;
double DWIRF_prof_add_tuple_match_seconds = 0.0;
double DWIRF_prof_add_tuple_match_alloc_seconds = 0.0;
double DWIRF_prof_shift_interval_pointer_seconds = 0.0;
double DWIRF_prof_history_update_seconds = 0.0;
double DWIRF_prof_history_insert_seconds = 0.0;
double DWIRF_prof_history_remove_seconds = 0.0;
double DWIRF_prof_history_unlink_seconds = 0.0;
double DWIRF_prof_tuple_code_update_seconds = 0.0;
double DWIRF_prof_tuple_processing_seconds = 0.0;
double DWIRF_prof_simcode_walk_seconds = 0.0;

#define DWIRF_STRUCT_TUPLE_CODE_COUNT 16384
#define DWIRF_STRUCT_HIST_BINS 13
#define DWIRF_STRUCT_TOP_TUPLES 50
static const char *DWIRF_struct_hist_labels[DWIRF_STRUCT_HIST_BINS] = {
    "0", "1", "2", "3-4", "5-8", "9-16", "17-32", "33-64",
    "65-128", "129-256", "257-512", "513-1024", "1025+"
};
static int DWIRF_struct_active_center_count[MAXTUPLESIZES+1];
static long long DWIRF_struct_active_center_samples = 0;
static long long DWIRF_struct_active_center_sum = 0;
static int DWIRF_struct_active_center_max = 0;
static long long DWIRF_struct_center_list_samples = 0;
static long long DWIRF_struct_center_list_sum = 0;
static int DWIRF_struct_center_list_max = 0;
static long long DWIRF_struct_active_center_hist[DWIRF_STRUCT_HIST_BINS];
static long long DWIRF_struct_center_list_hist[DWIRF_STRUCT_HIST_BINS];
static long long DWIRF_struct_new_entries_per_scan_hist[DWIRF_STRUCT_HIST_BINS];
static long long DWIRF_struct_testcriteria_per_scan_hist[DWIRF_STRUCT_HIST_BINS];
static long long DWIRF_struct_intervalmatches_per_scan_hist[DWIRF_STRUCT_HIST_BINS];
static long long DWIRF_struct_center_new_entry_count = 0;
static long long DWIRF_struct_center_existing_entry_count = 0;
static long long DWIRF_struct_center_continuation_count = 0;
static long long DWIRF_struct_same_scan_center_repeat_count = 0;
static long long DWIRF_struct_same_scan_center_total_count = 0;
static long long DWIRF_struct_same_scan_interval_center_repeat_count = 0;
static long long DWIRF_struct_same_scan_interval_center_total_count = 0;
static long long DWIRF_struct_shift_calls = 0;
static long long DWIRF_struct_shift_iterations = 0;
static long long DWIRF_struct_shift_discarded_matches = 0;
static long long DWIRF_struct_shift_discarded_centers = 0;
static long long DWIRF_struct_clear_center_calls = 0;
static long long DWIRF_struct_clear_center_entries_cleared = 0;
static long long DWIRF_struct_node_alloc_count = 0;
static long long DWIRF_struct_node_free_count = 0;
static long long DWIRF_struct_tuple_add_calls[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_new_entries[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_existing_entries[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_continuations[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_intervalmatches[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_testcriteria[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_alignin[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_alignout[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static long long DWIRF_struct_tuple_final_reports[DWIRF_STRUCT_TUPLE_CODE_COUNT];
static int DWIRF_struct_scan_i = -1;
static long long DWIRF_struct_scan_new_entries = 0;
static long long DWIRF_struct_scan_testcriteria = 0;
static long long DWIRF_struct_scan_intervalmatches = 0;
static int DWIRF_struct_last_test_scan_i = -1;
static int DWIRF_struct_last_test_center2 = -2147483647;
static int DWIRF_struct_last_test_interval = -1;

static int DWIRF_tuple_is_enabled(int g);

#define DWIRF_ALIGNOUT_CLUSTER_HASH_SIZE 1048583
struct DWIRF_alignout_cluster_entry {
    int g;
    int center_cluster;
    int right_cluster;
    struct DWIRF_alignout_cluster_entry *next;
};
static struct DWIRF_alignout_cluster_entry *DWIRF_alignout_cluster_hash[DWIRF_ALIGNOUT_CLUSTER_HASH_SIZE];

#define DWIRF_REJECTED_CENTER_HASH_SIZE 1048583
struct DWIRF_rejected_center_entry {
    int g;
    int center_cluster;
    int right_cluster;
    int last_i;
    struct DWIRF_rejected_center_entry *next;
};
static struct DWIRF_rejected_center_entry *DWIRF_rejected_center_hash[DWIRF_REJECTED_CENTER_HASH_SIZE];

#define DWIRF_POST_ALIGNOUT_DUP_CACHE_HASH_SIZE 1048583
struct DWIRF_post_alignout_dup_cache_entry {
    int g;
    int h;
    int center2;
    int scan_i;
    int distance;
    int rightstart;
    int rightend;
    struct DWIRF_post_alignout_dup_cache_entry *next;
};
static struct DWIRF_post_alignout_dup_cache_entry *DWIRF_post_alignout_dup_cache_hash[DWIRF_POST_ALIGNOUT_DUP_CACHE_HASH_SIZE];

struct DWIRF_adaptive_chain {
    int chain_id;
    int count;
    int num_reports_in_chain;
    int active_reported;
    double representative_arm_length;
    double representative_spacer_length;
    int base_radius;
    int current_radius;
    int learned_radius;
    int cap;
    int scan_margin;
    int recent_steps[10];
    int recent_step_count;
    int recent_step_next;
    int center_min;
    int center_max;
    int right_start_min;
    int right_end_max;
    int d_expire_max;
    struct DWIRF_adaptive_chain *next;
};

struct DWIRF_adaptive_report {
    long long report_id;
    int center2;
    int left_start;
    int left_end;
    int right_start;
    int right_end;
    int arm_length;
    int spacer_length;
    struct DWIRF_adaptive_chain *chain;
    struct DWIRF_adaptive_report *next;
};

struct DWIRF_shared_chain;

struct DWIRF_shared_ir {
    long long ir_id;
    int D_found;
    int left_start;
    int left_end;
    int right_start;
    int right_end;
    int center2;
    int arm_length;
    int spacer_length;
    int strict_radius;
    int d_expire;
    int active_level1;
    int chain_eligible;
    int promoted_to_chain;
    long long chain_id;
    struct DWIRF_shared_chain *chain;
    struct DWIRF_shared_ir *next;
    struct DWIRF_shared_ir *chain_next;
    struct DWIRF_shared_ir *level1_center_next;
    struct DWIRF_shared_ir *chain_center_next;
};

struct DWIRF_shared_chain {
    long long chain_id;
    struct DWIRF_shared_ir *members;
    int count;
    int active_reported;
    double representative_arm_length;
    double representative_spacer_length;
    double representative_center2;
    int base_radius;
    int current_radius;
    int learned_radius;
    int cap;
    int scan_margin;
    int recent_steps[10];
    int recent_step_count;
    int recent_step_next;
    int d_expire;
    int union_bin_count;
    unsigned short *left_union_e0;
    unsigned short *right_union_e0;
    unsigned short *left_union_e5;
    unsigned short *right_union_e5;
    unsigned short *left_union_e10;
    unsigned short *right_union_e10;
    long long union_skip_count;
    int left_min;
    int left_max;
    int right_min;
    int right_max;
    int left_missing_failure_score;
    int right_missing_failure_score;
    int left_missing_last_probe_scan_i;
    int right_missing_last_probe_scan_i;
    int frontier_probe_bin_count;
    unsigned short *left_missing_frontier_probe_counts;
    unsigned short *right_missing_frontier_probe_counts;
    struct DWIRF_shared_chain *next;
};

#define DWIRF_CHAIN_SIDE_NONE 0
#define DWIRF_CHAIN_SIDE_LEFT_MISSING 1
#define DWIRF_CHAIN_SIDE_RIGHT_MISSING 2

struct DWIRF_chain_side_throttle_state {
    int active;
    struct DWIRF_shared_chain *chain;
    int side;
    int scan_i;
    int frontier_bin;
    int active_probe;
};

static struct DWIRF_chain_side_throttle_state DWIRF_last_chain_side_throttle_state;

#define DWIRF_BOUNDARY_FAILURE_HASH_SIZE 65537
#define DWIRF_BOUNDARY_FAILURE_BIN_SIZE 1000
#define DWIRF_BOUNDARY_FAILURE_TTL_BP 25000
#define DWIRF_BOUNDARY_FAILURE_ACTIVATE_COUNT 3
#define DWIRF_BOUNDARY_FAILURE_PROBE_EVERY_SKIPS 5

static int DWIRF_boundary_failure_cache_enabled = 0;
static int DWIRF_boundary_failure_activate_count = DWIRF_BOUNDARY_FAILURE_ACTIVATE_COUNT;
static int DWIRF_boundary_failure_probe_every_skips = DWIRF_BOUNDARY_FAILURE_PROBE_EVERY_SKIPS;
static int DWIRF_boundary_failure_ttl_bp = DWIRF_BOUNDARY_FAILURE_TTL_BP;
static int DWIRF_boundary_failure_require_weak_raw_outside = 0;

struct DWIRF_boundary_failure_entry {
    int D;
    int right_chain_id;
    int scan_bin;
    int left_bin;
    int failure_count;
    int last_scan_i;
    int skipped_since_probe;
    long long skip_count;
    long long probe_count;
    struct DWIRF_boundary_failure_entry *next;
};

struct DWIRF_boundary_failure_state {
    int active;
    int right_chain_id;
    int scan_bin;
    int left_bin;
    int scan_i;
    int left_support;
    int right_support;
};

static struct DWIRF_boundary_failure_entry *DWIRF_boundary_failure_hash[DWIRF_BOUNDARY_FAILURE_HASH_SIZE];
static struct DWIRF_boundary_failure_state DWIRF_last_boundary_failure_state;

#define DWIRF_SHARED_MMAP_MAGIC 0x445749524653484dULL
#define DWIRF_SHARED_MMAP_VERSION 2
#define DWIRF_SHARED_MMAP_DEFAULT_HASH_SIZE 1048583
#define DWIRF_SHARED_MMAP_RECORD_STRICT 1
#define DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER 2
#define DWIRF_SHARED_CHAIN_UNION_BIN_SIZE 5000
#define DWIRF_SHARED_MMAP_MAX_WORKERS 128

struct DWIRF_shared_mmap_worker {
    volatile uint32_t active;
    uint32_t pid;
    int32_t D_current;
};

struct DWIRF_shared_mmap_header {
    uint64_t magic;
    uint32_t version;
    uint32_t header_size;
    uint32_t hash_size;
    uint32_t center_bin_size;
    uint32_t capacity;
    volatile uint32_t records_reserved;
    volatile uint32_t records_ready;
    volatile uint32_t overflow_count;
    volatile uint32_t maintenance_lock;
    volatile uint32_t maintenance_epoch;
    volatile uint32_t records_evicted_total;
    volatile int32_t largest_strict_radius;
    volatile int32_t largest_chain_radius;
    struct DWIRF_shared_mmap_worker workers[DWIRF_SHARED_MMAP_MAX_WORKERS];
};

struct DWIRF_shared_mmap_record {
    volatile uint32_t ready;
    uint32_t record_type;
    int32_t next_by_center;
    uint32_t writer_pid;
    int64_t record_id;
    int64_t chain_id;
    int32_t D_found;
    int32_t center2;
    int32_t left_start;
    int32_t left_end;
    int32_t right_start;
    int32_t right_end;
    int32_t arm_length;
    int32_t spacer_length;
    int32_t strict_radius;
    int32_t d_expire;
    int32_t chain_count;
    int32_t chain_radius;
    int32_t scan_margin;
};

static struct DWIRF_adaptive_chain *DWIRF_adaptive_chains = NULL;
static struct DWIRF_adaptive_report *DWIRF_adaptive_reports_head = NULL;
static struct DWIRF_adaptive_report *DWIRF_adaptive_reports_tail = NULL;
static int DWIRF_adaptive_next_chain_id = 0;
static long long DWIRF_adaptive_next_report_id = 0;
static struct DWIRF_shared_ir *DWIRF_shared_irs = NULL;
static struct DWIRF_shared_chain *DWIRF_shared_chains = NULL;
static long long DWIRF_shared_next_ir_id = 0;
static long long DWIRF_shared_next_chain_id = 0;
#define DWIRF_SHARED_CENTER_HASH_SIZE 1048583
static struct DWIRF_shared_ir *DWIRF_shared_level1_center_hash[DWIRF_SHARED_CENTER_HASH_SIZE];
static struct DWIRF_shared_ir *DWIRF_shared_chain_center_hash[DWIRF_SHARED_CENTER_HASH_SIZE];
static int DWIRF_shared_mmap_fd = -1;
static void *DWIRF_shared_mmap_base = NULL;
static size_t DWIRF_shared_mmap_size = 0;
static struct DWIRF_shared_mmap_header *DWIRF_shared_mmap_header_ptr = NULL;
static volatile int32_t *DWIRF_shared_mmap_bucket_heads = NULL;
static struct DWIRF_shared_mmap_record *DWIRF_shared_mmap_records = NULL;

struct DWIRF_double_vector {
    double *values;
    long long n;
    long long cap;
};
struct DWIRF_int_vector {
    int *values;
    long long n;
    long long cap;
};
static struct DWIRF_double_vector DWIRF_alignout_time_values;
static struct DWIRF_int_vector DWIRF_alignout_arm_len_values;
static struct DWIRF_int_vector DWIRF_alignout_spacer_len_values;
static struct DWIRF_int_vector DWIRF_alignout_score_values;

double DWIRF_wall_time(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (double)tv.tv_sec + (double)tv.tv_usec / 1000000.0;
}

static int DWIRF_struct_hist_bin(long long value) {
    if (value <= 0) return 0;
    if (value == 1) return 1;
    if (value == 2) return 2;
    if (value <= 4) return 3;
    if (value <= 8) return 4;
    if (value <= 16) return 5;
    if (value <= 32) return 6;
    if (value <= 64) return 7;
    if (value <= 128) return 8;
    if (value <= 256) return 9;
    if (value <= 512) return 10;
    if (value <= 1024) return 11;
    return 12;
}

static int DWIRF_struct_hist_quantile(long long hist[DWIRF_STRUCT_HIST_BINS], long long total, double q) {
    static int upper[DWIRF_STRUCT_HIST_BINS] = {0,1,2,4,8,16,32,64,128,256,512,1024,1025};
    long long target;
    long long seen = 0;
    int b;
    if (total <= 0) return 0;
    target = (long long)(q * (double)total + 0.999999);
    if (target < 1) target = 1;
    for (b = 0; b < DWIRF_STRUCT_HIST_BINS; b++) {
        seen += hist[b];
        if (seen >= target) return upper[b];
    }
    return upper[DWIRF_STRUCT_HIST_BINS - 1];
}

static void DWIRF_struct_flush_scan_i(void) {
    if (!DWIRF_struct_metrics_enabled || DWIRF_struct_scan_i < 0) return;
    DWIRF_struct_new_entries_per_scan_hist[DWIRF_struct_hist_bin(DWIRF_struct_scan_new_entries)]++;
    DWIRF_struct_testcriteria_per_scan_hist[DWIRF_struct_hist_bin(DWIRF_struct_scan_testcriteria)]++;
    DWIRF_struct_intervalmatches_per_scan_hist[DWIRF_struct_hist_bin(DWIRF_struct_scan_intervalmatches)]++;
    DWIRF_struct_scan_new_entries = 0;
    DWIRF_struct_scan_testcriteria = 0;
    DWIRF_struct_scan_intervalmatches = 0;
}

static void DWIRF_struct_touch_scan_i(int i) {
    if (!DWIRF_struct_metrics_enabled) return;
    if (DWIRF_struct_scan_i != i) {
        DWIRF_struct_flush_scan_i();
        DWIRF_struct_scan_i = i;
    }
}

static void DWIRF_struct_sample_active_centers(int i) {
    int g;
    if (!DWIRF_struct_metrics_enabled) return;
    if ((i & 1023) != 0) return;
    for (g = 1; g <= NTS; g++) {
        if (!DWIRF_tuple_is_enabled(g)) continue;
        DWIRF_struct_active_center_samples++;
        DWIRF_struct_active_center_sum += DWIRF_struct_active_center_count[g];
        if (DWIRF_struct_active_center_count[g] > DWIRF_struct_active_center_max)
            DWIRF_struct_active_center_max = DWIRF_struct_active_center_count[g];
        DWIRF_struct_active_center_hist[DWIRF_struct_hist_bin(DWIRF_struct_active_center_count[g])]++;
    }
}

void DWIRF_struct_record_clear_center(int g, int entries) {
    if (!DWIRF_struct_metrics_enabled) return;
    if (g <= 0) {
        DWIRF_struct_node_free_count++;
        return;
    }
    DWIRF_struct_clear_center_calls++;
    DWIRF_struct_clear_center_entries_cleared += entries;
    if (entries > 0 && g <= MAXTUPLESIZES && DWIRF_struct_active_center_count[g] > 0)
        DWIRF_struct_active_center_count[g]--;
}

void DWIRF_struct_record_add_tuple(int g, int tuple_code, int entries_before, int is_continuation, int is_new_entry, int entries_after) {
    if (!DWIRF_struct_metrics_enabled) return;
    if (tuple_code < 0 || tuple_code >= DWIRF_STRUCT_TUPLE_CODE_COUNT) tuple_code = 0;
    DWIRF_struct_tuple_add_calls[tuple_code]++;
    if (entries_before > 0) {
        DWIRF_struct_center_existing_entry_count++;
        DWIRF_struct_tuple_existing_entries[tuple_code]++;
    }
    if (is_continuation) {
        DWIRF_struct_center_continuation_count++;
        DWIRF_struct_tuple_continuations[tuple_code]++;
    }
    if (is_new_entry) {
        DWIRF_struct_center_new_entry_count++;
        DWIRF_struct_node_alloc_count++;
        DWIRF_struct_scan_new_entries++;
        DWIRF_struct_tuple_new_entries[tuple_code]++;
    }
    if (entries_before == 0 && entries_after > 0 && g >= 1 && g <= MAXTUPLESIZES)
        DWIRF_struct_active_center_count[g]++;
    if ((DWIRF_struct_tuple_add_calls[tuple_code] & 1023) == 0) {
        DWIRF_struct_center_list_samples++;
        DWIRF_struct_center_list_sum += entries_after;
        if (entries_after > DWIRF_struct_center_list_max) DWIRF_struct_center_list_max = entries_after;
        DWIRF_struct_center_list_hist[DWIRF_struct_hist_bin(entries_after)]++;
    }
}

void DWIRF_struct_record_shift_call(void) {
    if (!DWIRF_struct_metrics_enabled) return;
    DWIRF_struct_shift_calls++;
}

void DWIRF_struct_record_shift_iteration(void) {
    if (!DWIRF_struct_metrics_enabled) return;
    DWIRF_struct_shift_iterations++;
}

void DWIRF_struct_record_shift_discard(int g, int center_emptied) {
    if (!DWIRF_struct_metrics_enabled) return;
    if (center_emptied) {
        DWIRF_struct_shift_discarded_centers++;
        if (g >= 1 && g <= MAXTUPLESIZES && DWIRF_struct_active_center_count[g] > 0)
            DWIRF_struct_active_center_count[g]--;
    } else {
        DWIRF_struct_shift_discarded_matches++;
        DWIRF_struct_node_free_count++;
    }
}

void DWIRF_struct_record_intervalmatches(int i, int g) {
    int tuple_code;
    if (!DWIRF_struct_metrics_enabled) return;
    DWIRF_struct_touch_scan_i(i);
    DWIRF_struct_scan_intervalmatches++;
    tuple_code = Tuplecode[g];
    if (tuple_code >= 0 && tuple_code < DWIRF_STRUCT_TUPLE_CODE_COUNT)
        DWIRF_struct_tuple_intervalmatches[tuple_code]++;
}

void DWIRF_struct_record_testcriteria(int i, int g, int center2, int interval_index) {
    int tuple_code;
    if (!DWIRF_struct_metrics_enabled) return;
    DWIRF_struct_touch_scan_i(i);
    DWIRF_struct_scan_testcriteria++;
    DWIRF_struct_same_scan_center_total_count++;
    DWIRF_struct_same_scan_interval_center_total_count++;
    if (DWIRF_struct_last_test_scan_i == i && DWIRF_struct_last_test_center2 == center2) {
        DWIRF_struct_same_scan_center_repeat_count++;
        if (DWIRF_struct_last_test_interval == interval_index)
            DWIRF_struct_same_scan_interval_center_repeat_count++;
    }
    DWIRF_struct_last_test_scan_i = i;
    DWIRF_struct_last_test_center2 = center2;
    DWIRF_struct_last_test_interval = interval_index;
    tuple_code = Tuplecode[g];
    if (tuple_code >= 0 && tuple_code < DWIRF_STRUCT_TUPLE_CODE_COUNT)
        DWIRF_struct_tuple_testcriteria[tuple_code]++;
}

enum DWIRF_stage_terminal_stage {
    DWIRF_STAGE_STRICT_LEVEL1_SKIP = 0,
    DWIRF_STAGE_STRICT_CHAIN_MEMBER_SKIP,
    DWIRF_STAGE_MMAP_STRICT_SKIP,
    DWIRF_STAGE_DUPCACHE_SKIP,
    DWIRF_STAGE_CHAIN_SKIP,
    DWIRF_STAGE_MMAP_CHAIN_SKIP,
    DWIRF_STAGE_ALIGNIN_FAIL,
    DWIRF_STAGE_ALIGNIN_PASS_ALIGNOUT_FAIL,
    DWIRF_STAGE_ALIGNOUT_DUPLICATE_OR_CONTAINED,
    DWIRF_STAGE_ALIGNOUT_SUB_MIN_ARM_ANCHOR,
    DWIRF_STAGE_FINAL_REPORT,
    DWIRF_STAGE_PUBLISHED_CHAIN_MEMBER,
    DWIRF_STAGE_PUBLISHED_LEVEL1,
    DWIRF_STAGE_COUNT
};

static long long DWIRF_stage_samples_written = 0;
static long long DWIRF_stage_samples_seen[DWIRF_STAGE_COUNT];
static long long DWIRF_stage_samples_written_by_stage[DWIRF_STAGE_COUNT];

static const char *DWIRF_stage_name(int stage) {
    switch(stage) {
        case DWIRF_STAGE_STRICT_LEVEL1_SKIP: return "STRICT_LEVEL1_SKIP";
        case DWIRF_STAGE_STRICT_CHAIN_MEMBER_SKIP: return "STRICT_CHAIN_MEMBER_SKIP";
        case DWIRF_STAGE_MMAP_STRICT_SKIP: return "MMAP_STRICT_SKIP";
        case DWIRF_STAGE_DUPCACHE_SKIP: return "DUPCACHE_SKIP";
        case DWIRF_STAGE_CHAIN_SKIP: return "CHAIN_SKIP";
        case DWIRF_STAGE_MMAP_CHAIN_SKIP: return "MMAP_CHAIN_SKIP";
        case DWIRF_STAGE_ALIGNIN_FAIL: return "ALIGNIN_FAIL";
        case DWIRF_STAGE_ALIGNIN_PASS_ALIGNOUT_FAIL: return "ALIGNIN_PASS_ALIGNOUT_FAIL";
        case DWIRF_STAGE_ALIGNOUT_DUPLICATE_OR_CONTAINED: return "ALIGNOUT_DUPLICATE_OR_CONTAINED";
        case DWIRF_STAGE_ALIGNOUT_SUB_MIN_ARM_ANCHOR: return "ALIGNOUT_SUB_MIN_ARM_ANCHOR";
        case DWIRF_STAGE_FINAL_REPORT: return "FINAL_REPORT";
        case DWIRF_STAGE_PUBLISHED_CHAIN_MEMBER: return "PUBLISHED_CHAIN_MEMBER";
        case DWIRF_STAGE_PUBLISHED_LEVEL1: return "PUBLISHED_LEVEL1";
        default: return "UNKNOWN";
    }
}

static void DWIRF_stage_join_path(char *dest, size_t dest_size, const char *name) {
    if (dest_size == 0) return;
    if (DWIRF_stage_diagnostic_out_dir == NULL || DWIRF_stage_diagnostic_out_dir[0] == 0)
        snprintf(dest, dest_size, "%s", name);
    else
        snprintf(dest, dest_size, "%s/%s", DWIRF_stage_diagnostic_out_dir, name);
}

static void DWIRF_stage_open_sample_tsv_if_needed(void) {
    char path[_MAX_PATH];
    if (!DWIRF_stage_metrics_enabled || DWIRF_stage_sample_limit <= 0) return;
    if (DWIRF_stage_sample_tsv_fp != NULL) return;
    DWIRF_stage_join_path(path, sizeof(path), "stage_candidate_samples.tsv");
    DWIRF_stage_sample_tsv_fp = fopen(path, "w");
    if (DWIRF_stage_sample_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open stage candidate sample TSV: %s\n", path);
        exit(2);
    }
    fprintf(DWIRF_stage_sample_tsv_fp,
            "run_id\tchrom\tD\tscan_i\tcandidate_center2\tterminal_stage\t"
            "matched_record_id\tmatched_chain_id\tmatched_center2\tmatched_right_start\tmatched_right_end\t"
            "strict_radius_used\tchain_radius_used\tscan_margin_used\talignin_score\talignout_score\t"
            "left_start\tleft_end\tright_start\tright_end\tleft_arm_length\tright_arm_length\tspacer\t"
            "is_sub_min_arm\twas_published_to_strict_anchor\twas_chain_eligible\n");
}

static int DWIRF_stage_should_sample(int stage) {
    long long per_stage_first;
    long long seen;
    if (!DWIRF_stage_metrics_enabled || DWIRF_stage_sample_limit <= 0) return 0;
    if (stage < 0 || stage >= DWIRF_STAGE_COUNT) return 0;
    if (DWIRF_stage_samples_written >= DWIRF_stage_sample_limit) return 0;
    seen = ++DWIRF_stage_samples_seen[stage];
    per_stage_first = max(1, DWIRF_stage_sample_limit / (DWIRF_STAGE_COUNT * 4));
    if (DWIRF_stage_sample_reasons && DWIRF_stage_samples_written_by_stage[stage] < per_stage_first) return 1;
    if (DWIRF_stage_sample_rate > 0.0) {
        long long stride = (long long)(1.0 / DWIRF_stage_sample_rate);
        if (stride < 1) stride = 1;
        if ((seen % stride) == 0) return 1;
    }
    return 0;
}

static void DWIRF_stage_sample(int stage, int scan_i, int center2,
                               long long matched_record_id, long long matched_chain_id,
                               int matched_center2, int matched_right_start, int matched_right_end,
                               int strict_radius, int chain_radius, int scan_margin,
                               int alignin_score, int alignout_score,
                               int left_start, int left_end, int right_start, int right_end,
                               int left_arm_length, int right_arm_length, int spacer,
                               int is_sub_min_arm, int was_published_to_strict_anchor, int was_chain_eligible) {
    double t0;
    if (!DWIRF_stage_should_sample(stage)) return;
    t0 = DWIRF_wall_time();
    DWIRF_stage_open_sample_tsv_if_needed();
    if (DWIRF_stage_sample_tsv_fp == NULL) return;
    fprintf(DWIRF_stage_sample_tsv_fp,
            "D%d_W%d\t%s\t%d\t%d\t%d\t%s\t%lld\t%lld\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
            DWIRF_D, DWIRF_W, DWIRF_current_chrom_name ? DWIRF_current_chrom_name : "",
            DWIRF_D, scan_i, center2, DWIRF_stage_name(stage),
            matched_record_id, matched_chain_id, matched_center2, matched_right_start, matched_right_end,
            strict_radius, chain_radius, scan_margin, alignin_score, alignout_score,
            left_start, left_end, right_start, right_end, left_arm_length, right_arm_length, spacer,
            is_sub_min_arm, was_published_to_strict_anchor, was_chain_eligible);
    DWIRF_stage_samples_written++;
    DWIRF_stage_samples_written_by_stage[stage]++;
    DWIRF_stage_diagnostic_logging_seconds += DWIRF_wall_time() - t0;
}

static const char *DWIRF_tuple_index_meaning(int tuple_index) {
    switch(tuple_index) {
        case 0: return "all";
        case 1: return "t4";
        case 2: return "t5";
        case 3: return "t7";
        default: return "invalid";
    }
}

static void DWIRF_load_config(void) {
    const char *d_env;
    const char *w_env;
    const char *interval_env;
    const char *tuple_env;
    const char *debug_env;
    const char *center_only_env;
    const char *runtime_limit_env;
    const char *history_source_env;
    const char *full_history_map_dir_env;
    const char *center_csv_env;
    const char *cap_inward_env;
    const char *cap_extra_env;
    const char *cap_outward_env;
    const char *outward_cap_extra_env;
    const char *outward_cap_rows_env;
    const char *selective_refinement_env;
    const char *refine_inward_env;
    const char *refine_outward_env;
    const char *refinement_cap_rows_env;
    const char *refine_require_positive_env;
    const char *refine_require_capped_success_env;
    const char *c2_preserve_capped_gate_env;
    const char *refine_min_terminal_env;
    const char *alignout_tsv_env;
    const char *alignin_candidate_tsv_env;
    const char *centerseen_debug_tsv_env;
    const char *min_report_arm_env;
    const char *post_alignout_containment_env;
    const char *post_alignout_dup_cache_env;
    const char *post_alignout_dup_cache_radius_env;
    const char *duplicate_criteria_mode_env;
    const char *adaptive_chain_env;
    const char *shared_ir_cache_mode_env;
    const char *shared_ir_cache_skips_tsv_env;
    const char *shared_ir_cache_publications_tsv_env;
    const char *shared_ir_cache_stats_tsv_env;
    const char *shared_ir_cache_mmap_path_env;
    const char *shared_ir_cache_mmap_capacity_env;
    const char *shared_ir_cache_mmap_center_bin_size_env;
    const char *boundary_failure_cache_env;
    const char *boundary_failure_activate_env;
    const char *boundary_failure_probe_env;
    const char *boundary_failure_ttl_env;
    const char *boundary_failure_raw_guard_env;
    const char *chain_filter_mode_env;
    const char *chain_side_throttle_env;
    const char *chain_side_probe_mode_env;
    const char *chain_side_activate_env;
    const char *chain_side_probe_min_env;
    const char *chain_side_probe_max_env;
    const char *chain_side_frontier_bin_env;
    const char *chain_side_frontier_probes_env;
    const char *chain_side_probe_weight_env;
    const char *chain_side_failure_max_env;
    const char *chain_side_extension_min_arm_env;
    const char *chain_side_extension_min_bp_env;
    const char *chain_side_extension_credit_env;
    const char *chain_span_margin_base_env;
    const char *chain_span_margin_step_env;
    const char *chain_span_margin_max_env;
    const char *adaptive_skip_tsv_env;
    const char *adaptive_chain_stats_tsv_env;
    if (DWIRF_loaded) return;
    DWIRF_loaded = 1;
    d_env = getenv("DW_IRF_D");
    w_env = getenv("DW_IRF_W");
    interval_env = getenv("DW_IRF_INTERVAL_SIZE");
    tuple_env = getenv("DW_IRF_TUPLE_INDEX");
    debug_env = getenv("DW_IRF_DEBUG_HISTORY");
    center_only_env = getenv("DW_IRF_CENTER_ONLY");
    runtime_limit_env = getenv("DW_IRF_RUNTIME_LIMIT_SECONDS");
    history_source_env = getenv("DW_IRF_HISTORY_SOURCE");
    full_history_map_dir_env = getenv("DW_IRF_FULL_HISTORY_MAP_DIR");
    center_csv_env = getenv("DW_IRF_CENTER_CSV");
    cap_inward_env = getenv("DW_IRF_CAP_INWARD_ALIGNMENT");
    cap_extra_env = getenv("DW_IRF_ALIGNMENT_CAP_EXTRA");
    cap_outward_env = getenv("DW_IRF_CAP_OUTWARD_ALIGNMENT");
    outward_cap_extra_env = getenv("DW_IRF_OUTWARD_ALIGNMENT_CAP_EXTRA");
    outward_cap_rows_env = getenv("DW_IRF_OUTWARD_ALIGNMENT_CAP_ROWS");
    selective_refinement_env = getenv("DW_IRF_SELECTIVE_REFINEMENT");
    refine_inward_env = getenv("DW_IRF_REFINE_INWARD_ON_CAP");
    refine_outward_env = getenv("DW_IRF_REFINE_OUTWARD_ON_CAP");
    refinement_cap_rows_env = getenv("DW_IRF_REFINEMENT_CAP_ROWS");
    refine_require_positive_env = getenv("DW_IRF_REFINE_REQUIRE_FINAL_SCORE_POSITIVE");
    refine_require_capped_success_env = getenv("DW_IRF_REFINE_REQUIRE_CAPPED_SUCCESS");
    c2_preserve_capped_gate_env = getenv("DW_IRF_C2_PRESERVE_CAPPED_GATE");
    refine_min_terminal_env = getenv("DW_IRF_REFINE_MIN_TERMINAL_ROWSCORE");
    alignout_tsv_env = getenv("DW_IRF_ALIGNOUT_TSV");
    alignin_candidate_tsv_env = getenv("DW_IRF_ALIGNIN_CANDIDATE_TSV");
    centerseen_debug_tsv_env = getenv("DW_IRF_CENTERSEEN_DEBUG_TSV");
    min_report_arm_env = getenv("DW_IRF_MIN_REPORT_ARM");
    post_alignout_containment_env = getenv("DW_IRF_POST_ALIGNOUT_CONTAINMENT");
    if (post_alignout_containment_env == NULL || post_alignout_containment_env[0] == 0)
        post_alignout_containment_env = getenv("DW_IRF_POST_ALIGNOUT_CONTAINMENT_SUPPRESSION");
    post_alignout_dup_cache_env = getenv("DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS");
    post_alignout_dup_cache_radius_env = getenv("DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS");
    if (post_alignout_dup_cache_radius_env == NULL || post_alignout_dup_cache_radius_env[0] == 0)
        post_alignout_dup_cache_radius_env = getenv("DW_IRF_DUP_REJECTION_CACHE_RADIUS");
    duplicate_criteria_mode_env = getenv("DW_IRF_DUPLICATE_CRITERIA_MODE");
    adaptive_chain_env = getenv("DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER");
    shared_ir_cache_mode_env = getenv("DW_IRF_SHARED_IR_CACHE_MODE");
    shared_ir_cache_skips_tsv_env = getenv("DW_IRF_SHARED_IR_CACHE_SKIPS_TSV");
    shared_ir_cache_publications_tsv_env = getenv("DW_IRF_SHARED_IR_CACHE_PUBLICATIONS_TSV");
    shared_ir_cache_stats_tsv_env = getenv("DW_IRF_SHARED_IR_CACHE_STATS_TSV");
    shared_ir_cache_mmap_path_env = getenv("DW_IRF_SHARED_IR_CACHE_MMAP_PATH");
    shared_ir_cache_mmap_capacity_env = getenv("DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY");
    shared_ir_cache_mmap_center_bin_size_env = getenv("DW_IRF_SHARED_IR_CACHE_MMAP_CENTER_BIN_SIZE");
    boundary_failure_cache_env = getenv("DW_IRF_BOUNDARY_FAILURE_CACHE");
    boundary_failure_activate_env = getenv("DW_IRF_BOUNDARY_FAILURE_ACTIVATE_COUNT");
    boundary_failure_probe_env = getenv("DW_IRF_BOUNDARY_FAILURE_PROBE_EVERY_SKIPS");
    boundary_failure_ttl_env = getenv("DW_IRF_BOUNDARY_FAILURE_TTL_BP");
    boundary_failure_raw_guard_env = getenv("DW_IRF_BOUNDARY_FAILURE_REQUIRE_WEAK_RAW_OUTSIDE");
    chain_filter_mode_env = getenv("DW_IRF_CHAIN_FILTER_MODE");
    chain_side_throttle_env = getenv("DW_IRF_CHAIN_SIDE_THROTTLE");
    chain_side_probe_mode_env = getenv("DW_IRF_CHAIN_SIDE_PROBE_MODE");
    chain_side_activate_env = getenv("DW_IRF_CHAIN_SIDE_FAILURE_ACTIVATE_COUNT");
    chain_side_probe_min_env = getenv("DW_IRF_CHAIN_SIDE_PROBE_MIN_BP");
    chain_side_probe_max_env = getenv("DW_IRF_CHAIN_SIDE_PROBE_MAX_BP");
    chain_side_frontier_bin_env = getenv("DW_IRF_CHAIN_SIDE_FRONTIER_BIN_BP");
    chain_side_frontier_probes_env = getenv("DW_IRF_CHAIN_SIDE_FRONTIER_PROBES_PER_BIN");
    chain_side_probe_weight_env = getenv("DW_IRF_CHAIN_SIDE_PROBE_FAILURE_WEIGHT");
    chain_side_failure_max_env = getenv("DW_IRF_CHAIN_SIDE_FAILURE_MAX_SCORE");
    chain_side_extension_min_arm_env = getenv("DW_IRF_CHAIN_SIDE_EXTENSION_MIN_ARM");
    chain_side_extension_min_bp_env = getenv("DW_IRF_CHAIN_SIDE_EXTENSION_MIN_BP");
    chain_side_extension_credit_env = getenv("DW_IRF_CHAIN_SIDE_EXTENSION_CREDIT");
    chain_span_margin_base_env = getenv("DW_IRF_CHAIN_SPAN_MARGIN_BASE");
    chain_span_margin_step_env = getenv("DW_IRF_CHAIN_SPAN_MARGIN_STEP");
    chain_span_margin_max_env = getenv("DW_IRF_CHAIN_SPAN_MARGIN_MAX");
    adaptive_skip_tsv_env = getenv("DW_IRF_ADAPTIVE_PREALIGN_SKIP_TSV");
    adaptive_chain_stats_tsv_env = getenv("DW_IRF_ADAPTIVE_CHAIN_STATS_TSV");
    if (d_env != NULL && d_env[0] != 0) DWIRF_D = atoi(d_env);
    if (interval_env != NULL && interval_env[0] != 0) DWIRF_interval_size = atoi(interval_env);
    if (w_env != NULL && w_env[0] != 0) DWIRF_W = atoi(w_env);
    if (tuple_env != NULL && tuple_env[0] != 0) DWIRF_tuple_index = atoi(tuple_env);
    if (debug_env != NULL && debug_env[0] != 0) DWIRF_debug_history = atoi(debug_env);
    if (center_only_env != NULL && center_only_env[0] != 0) DWIRF_center_only = atoi(center_only_env);
    if (runtime_limit_env != NULL && runtime_limit_env[0] != 0) {
        DWIRF_runtime_limit_seconds = atof(runtime_limit_env);
        if (DWIRF_runtime_limit_seconds < 0.0) DWIRF_runtime_limit_seconds = 0.0;
    }
    if (boundary_failure_cache_env != NULL && boundary_failure_cache_env[0] != 0)
        DWIRF_boundary_failure_cache_enabled = atoi(boundary_failure_cache_env) != 0;
    if (boundary_failure_activate_env != NULL && boundary_failure_activate_env[0] != 0)
        DWIRF_boundary_failure_activate_count = atoi(boundary_failure_activate_env);
    if (boundary_failure_probe_env != NULL && boundary_failure_probe_env[0] != 0)
        DWIRF_boundary_failure_probe_every_skips = atoi(boundary_failure_probe_env);
    if (boundary_failure_ttl_env != NULL && boundary_failure_ttl_env[0] != 0)
        DWIRF_boundary_failure_ttl_bp = atoi(boundary_failure_ttl_env);
    if (boundary_failure_raw_guard_env != NULL && boundary_failure_raw_guard_env[0] != 0)
        DWIRF_boundary_failure_require_weak_raw_outside = atoi(boundary_failure_raw_guard_env) != 0;
    if (chain_side_throttle_env != NULL && chain_side_throttle_env[0] != 0)
        DWIRF_chain_side_throttle_enabled = atoi(chain_side_throttle_env) != 0;
    if (chain_filter_mode_env != NULL && chain_filter_mode_env[0] != 0) {
        if (strcmp(chain_filter_mode_env, "relaxed") == 0) {
            DWIRF_chain_filter_mode = DWIRF_CHAIN_FILTER_MODE_RELAXED;
            DWIRF_chain_side_throttle_enabled = 0;
        } else if (strcmp(chain_filter_mode_env, "aggressive") == 0) {
            DWIRF_chain_filter_mode = DWIRF_CHAIN_FILTER_MODE_AGGRESSIVE;
            DWIRF_chain_side_throttle_enabled = 1;
        } else {
            fprintf(stderr,
                    "\nDW-IRF error: invalid DW_IRF_CHAIN_FILTER_MODE=%s; use relaxed or aggressive.\n",
                    chain_filter_mode_env);
            exit(2);
        }
    } else if (DWIRF_chain_side_throttle_enabled) {
        /* Preserve queued runs that only export the former boolean flag. */
        DWIRF_chain_filter_mode = DWIRF_CHAIN_FILTER_MODE_AGGRESSIVE;
    }
    if (chain_side_probe_mode_env != NULL && chain_side_probe_mode_env[0] != 0) {
        if (strcmp(chain_side_probe_mode_env, "scan") == 0 ||
            strcmp(chain_side_probe_mode_env, "1") == 0) {
            DWIRF_chain_side_probe_mode = DWIRF_CHAIN_SIDE_PROBE_MODE_SCAN;
        } else if (strcmp(chain_side_probe_mode_env, "frontier") == 0 ||
                   strcmp(chain_side_probe_mode_env, "2") == 0) {
            DWIRF_chain_side_probe_mode = DWIRF_CHAIN_SIDE_PROBE_MODE_FRONTIER;
        } else {
            fprintf(stderr,
                    "\nDW-IRF error: invalid DW_IRF_CHAIN_SIDE_PROBE_MODE=%s; use scan or frontier.\n",
                    chain_side_probe_mode_env);
            exit(2);
        }
    } else if ((chain_side_frontier_bin_env != NULL && chain_side_frontier_bin_env[0] != 0) ||
               (chain_side_frontier_probes_env != NULL && chain_side_frontier_probes_env[0] != 0)) {
        /* Preserve frontier behavior for already queued jobs that predate the mode switch. */
        DWIRF_chain_side_probe_mode = DWIRF_CHAIN_SIDE_PROBE_MODE_FRONTIER;
    }
    if (chain_side_activate_env != NULL && chain_side_activate_env[0] != 0)
        DWIRF_chain_side_failure_activate_count = atoi(chain_side_activate_env);
    if (chain_side_probe_min_env != NULL && chain_side_probe_min_env[0] != 0)
        DWIRF_chain_side_probe_min_bp = atoi(chain_side_probe_min_env);
    if (chain_side_probe_max_env != NULL && chain_side_probe_max_env[0] != 0)
        DWIRF_chain_side_probe_max_bp = atoi(chain_side_probe_max_env);
    if (chain_side_frontier_bin_env != NULL && chain_side_frontier_bin_env[0] != 0)
        DWIRF_chain_side_frontier_bin_bp = atoi(chain_side_frontier_bin_env);
    if (chain_side_frontier_probes_env != NULL && chain_side_frontier_probes_env[0] != 0)
        DWIRF_chain_side_frontier_probes_per_bin = atoi(chain_side_frontier_probes_env);
    if (chain_side_probe_weight_env != NULL && chain_side_probe_weight_env[0] != 0)
        DWIRF_chain_side_probe_failure_weight = atoi(chain_side_probe_weight_env);
    if (chain_side_failure_max_env != NULL && chain_side_failure_max_env[0] != 0)
        DWIRF_chain_side_failure_max_score = atoi(chain_side_failure_max_env);
    if (chain_side_extension_min_arm_env != NULL && chain_side_extension_min_arm_env[0] != 0)
        DWIRF_chain_side_extension_min_arm = atoi(chain_side_extension_min_arm_env);
    if (chain_side_extension_min_bp_env != NULL && chain_side_extension_min_bp_env[0] != 0)
        DWIRF_chain_side_extension_min_bp = atoi(chain_side_extension_min_bp_env);
    if (chain_side_extension_credit_env != NULL && chain_side_extension_credit_env[0] != 0)
        DWIRF_chain_side_extension_credit = atoi(chain_side_extension_credit_env);
    if (DWIRF_boundary_failure_activate_count < 1) DWIRF_boundary_failure_activate_count = 1;
    if (DWIRF_boundary_failure_probe_every_skips < 0) DWIRF_boundary_failure_probe_every_skips = 0;
    if (DWIRF_boundary_failure_ttl_bp < 0) DWIRF_boundary_failure_ttl_bp = 0;
    if (DWIRF_chain_side_failure_activate_count < 1) DWIRF_chain_side_failure_activate_count = 1;
    if (DWIRF_chain_side_probe_min_bp < 0) DWIRF_chain_side_probe_min_bp = 0;
    if (DWIRF_chain_side_probe_max_bp < DWIRF_chain_side_probe_min_bp)
        DWIRF_chain_side_probe_max_bp = DWIRF_chain_side_probe_min_bp;
    if (DWIRF_chain_side_frontier_bin_bp < 1) DWIRF_chain_side_frontier_bin_bp = 1;
    if (DWIRF_chain_side_frontier_probes_per_bin < 1)
        DWIRF_chain_side_frontier_probes_per_bin = 1;
    if (DWIRF_chain_side_frontier_probes_per_bin > 65535)
        DWIRF_chain_side_frontier_probes_per_bin = 65535;
    if (DWIRF_chain_side_probe_failure_weight < 1) DWIRF_chain_side_probe_failure_weight = 1;
    if (DWIRF_chain_side_failure_max_score < DWIRF_chain_side_failure_activate_count)
        DWIRF_chain_side_failure_max_score = DWIRF_chain_side_failure_activate_count;
    if (DWIRF_chain_side_extension_min_arm < 1) DWIRF_chain_side_extension_min_arm = 1;
    if (DWIRF_chain_side_extension_min_bp < 1) DWIRF_chain_side_extension_min_bp = 1;
    if (DWIRF_chain_side_extension_credit < 1) DWIRF_chain_side_extension_credit = 1;
    if (chain_span_margin_base_env != NULL && chain_span_margin_base_env[0] != 0)
        DWIRF_shared_chain_span_margin_base = atoi(chain_span_margin_base_env);
    if (chain_span_margin_step_env != NULL && chain_span_margin_step_env[0] != 0)
        DWIRF_shared_chain_span_margin_step = atoi(chain_span_margin_step_env);
    if (chain_span_margin_max_env != NULL && chain_span_margin_max_env[0] != 0)
        DWIRF_shared_chain_span_margin_max = atoi(chain_span_margin_max_env);
    if (DWIRF_shared_chain_span_margin_base < 0) DWIRF_shared_chain_span_margin_base = 0;
    if (DWIRF_shared_chain_span_margin_step < 0) DWIRF_shared_chain_span_margin_step = 0;
    if (DWIRF_shared_chain_span_margin_max < 0) DWIRF_shared_chain_span_margin_max = 0;
    if (history_source_env != NULL && history_source_env[0] != 0) {
        if (strcmp(history_source_env, "lagged_window") == 0 || strcmp(history_source_env, "lagged") == 0 || strcmp(history_source_env, "0") == 0) DWIRF_use_full_history_map = 0;
        else if (strcmp(history_source_env, "full_map") == 0 || strcmp(history_source_env, "full_chrom_map") == 0 || strcmp(history_source_env, "1") == 0) DWIRF_use_full_history_map = 1;
        else {
            fprintf(stderr, "\nDW-IRF error: invalid DW_IRF_HISTORY_SOURCE=%s; use lagged_window or full_map.\n", history_source_env);
            exit(2);
        }
    }
    if (full_history_map_dir_env != NULL && full_history_map_dir_env[0] != 0) DWIRF_full_history_map_dir = full_history_map_dir_env;
    if (center_csv_env != NULL && center_csv_env[0] != 0) DWIRF_center_csv_path = center_csv_env;
    if (cap_inward_env != NULL && cap_inward_env[0] != 0) DWIRF_cap_inward_alignment = atoi(cap_inward_env);
    if (cap_extra_env != NULL && cap_extra_env[0] != 0) DWIRF_alignment_cap_extra = atoi(cap_extra_env);
    if (cap_outward_env != NULL && cap_outward_env[0] != 0) DWIRF_cap_outward_alignment = atoi(cap_outward_env);
    if (outward_cap_extra_env != NULL && outward_cap_extra_env[0] != 0) DWIRF_outward_alignment_cap_extra = atoi(outward_cap_extra_env);
    if (outward_cap_rows_env != NULL && outward_cap_rows_env[0] != 0) DWIRF_outward_alignment_cap_rows = atoi(outward_cap_rows_env);
    if (selective_refinement_env != NULL && selective_refinement_env[0] != 0) DWIRF_selective_refinement = atoi(selective_refinement_env);
    if (refine_inward_env != NULL && refine_inward_env[0] != 0) DWIRF_refine_inward_on_cap = atoi(refine_inward_env);
    if (refine_outward_env != NULL && refine_outward_env[0] != 0) DWIRF_refine_outward_on_cap = atoi(refine_outward_env);
    if (refinement_cap_rows_env != NULL && refinement_cap_rows_env[0] != 0) DWIRF_refinement_cap_rows = atoi(refinement_cap_rows_env);
    if (refine_require_positive_env != NULL && refine_require_positive_env[0] != 0) DWIRF_refine_require_final_score_positive = atoi(refine_require_positive_env);
    if (refine_require_capped_success_env != NULL && refine_require_capped_success_env[0] != 0) DWIRF_refine_require_capped_success = atoi(refine_require_capped_success_env);
    if (c2_preserve_capped_gate_env != NULL && c2_preserve_capped_gate_env[0] != 0) DWIRF_c2_preserve_capped_gate = atoi(c2_preserve_capped_gate_env);
    if (refine_min_terminal_env != NULL && refine_min_terminal_env[0] != 0) DWIRF_refine_min_terminal_rowscore = atoi(refine_min_terminal_env);
    if (alignout_tsv_env != NULL && alignout_tsv_env[0] != 0) DWIRF_alignout_tsv_path = alignout_tsv_env;
    if (alignin_candidate_tsv_env != NULL && alignin_candidate_tsv_env[0] != 0) DWIRF_alignin_candidate_tsv_path = alignin_candidate_tsv_env;
    if (centerseen_debug_tsv_env != NULL && centerseen_debug_tsv_env[0] != 0) DWIRF_centerseen_debug_tsv_path = centerseen_debug_tsv_env;
    if (min_report_arm_env != NULL && min_report_arm_env[0] != 0) DWIRF_min_report_arm = atoi(min_report_arm_env);
    if (post_alignout_containment_env != NULL && post_alignout_containment_env[0] != 0) DWIRF_post_alignout_containment_suppression = atoi(post_alignout_containment_env);
    if (post_alignout_dup_cache_env != NULL && post_alignout_dup_cache_env[0] != 0) DWIRF_cache_post_alignout_dup_rejections = atoi(post_alignout_dup_cache_env);
    if (post_alignout_dup_cache_radius_env != NULL && post_alignout_dup_cache_radius_env[0] != 0) DWIRF_post_alignout_dup_cache_radius = atoi(post_alignout_dup_cache_radius_env);
    if (duplicate_criteria_mode_env != NULL && duplicate_criteria_mode_env[0] != 0) {
        if (strcmp(duplicate_criteria_mode_env, "default") == 0 || strcmp(duplicate_criteria_mode_env, "0") == 0) DWIRF_duplicate_criteria_mode = 0;
        else if (strcmp(duplicate_criteria_mode_env, "contained") == 0 || strcmp(duplicate_criteria_mode_env, "1") == 0) DWIRF_duplicate_criteria_mode = 1;
        else {
            fprintf(stderr, "\nDW-IRF error: invalid DW_IRF_DUPLICATE_CRITERIA_MODE=%s; use default or contained.\n", duplicate_criteria_mode_env);
            exit(2);
        }
    }
    if (adaptive_chain_env != NULL && adaptive_chain_env[0] != 0) DWIRF_adaptive_prealign_chain_filter = atoi(adaptive_chain_env);
    if (shared_ir_cache_mode_env != NULL && shared_ir_cache_mode_env[0] != 0) {
        if (strcmp(shared_ir_cache_mode_env, "none") == 0 || strcmp(shared_ir_cache_mode_env, "0") == 0) DWIRF_shared_ir_cache_mode = 0;
        else if (strcmp(shared_ir_cache_mode_env, "local") == 0 || strcmp(shared_ir_cache_mode_env, "1") == 0) DWIRF_shared_ir_cache_mode = 2;
        else if (strcmp(shared_ir_cache_mode_env, "shared") == 0 || strcmp(shared_ir_cache_mode_env, "2") == 0) DWIRF_shared_ir_cache_mode = 2;
        else {
            fprintf(stderr, "\nDW-IRF error: invalid DW_IRF_SHARED_IR_CACHE_MODE=%s; use none or shared.\n", shared_ir_cache_mode_env);
            exit(2);
        }
    }
    if (shared_ir_cache_skips_tsv_env != NULL && shared_ir_cache_skips_tsv_env[0] != 0) DWIRF_shared_ir_cache_skips_tsv_path = shared_ir_cache_skips_tsv_env;
    if (shared_ir_cache_publications_tsv_env != NULL && shared_ir_cache_publications_tsv_env[0] != 0) DWIRF_shared_ir_cache_publications_tsv_path = shared_ir_cache_publications_tsv_env;
    if (shared_ir_cache_stats_tsv_env != NULL && shared_ir_cache_stats_tsv_env[0] != 0) DWIRF_shared_ir_cache_stats_tsv_path = shared_ir_cache_stats_tsv_env;
    if (shared_ir_cache_mmap_path_env != NULL && shared_ir_cache_mmap_path_env[0] != 0) DWIRF_shared_ir_cache_mmap_path = shared_ir_cache_mmap_path_env;
    if (shared_ir_cache_mmap_capacity_env != NULL && shared_ir_cache_mmap_capacity_env[0] != 0) DWIRF_shared_ir_cache_mmap_capacity = atoll(shared_ir_cache_mmap_capacity_env);
    if (shared_ir_cache_mmap_center_bin_size_env != NULL && shared_ir_cache_mmap_center_bin_size_env[0] != 0) DWIRF_shared_ir_cache_mmap_center_bin_size = atoi(shared_ir_cache_mmap_center_bin_size_env);
    if (adaptive_skip_tsv_env != NULL && adaptive_skip_tsv_env[0] != 0) DWIRF_adaptive_prealign_skip_tsv_path = adaptive_skip_tsv_env;
    if (adaptive_chain_stats_tsv_env != NULL && adaptive_chain_stats_tsv_env[0] != 0) DWIRF_adaptive_chain_stats_tsv_path = adaptive_chain_stats_tsv_env;
    if (DWIRF_D < 0 || DWIRF_W < 0 || DWIRF_D > INT_MAX - DWIRF_W ||
        (DWIRF_D == 0 && DWIRF_W == 0) || DWIRF_interval_size <= 0 ||
        DWIRF_tuple_index < 0 || DWIRF_tuple_index > 3) {
        fprintf(stderr, "\nDW-IRF error: invalid D=%d W=%d interval_size=%d tuple_index=%d.\n",
                DWIRF_D, DWIRF_W, DWIRF_interval_size, DWIRF_tuple_index);
        exit(2);
    }
    if (DWIRF_alignment_cap_extra < 0) DWIRF_alignment_cap_extra = 0;
    if (DWIRF_outward_alignment_cap_extra < 0) DWIRF_outward_alignment_cap_extra = 0;
    if (DWIRF_outward_alignment_cap_rows < 0) DWIRF_outward_alignment_cap_rows = 0;
    if (DWIRF_refinement_cap_rows < 0) DWIRF_refinement_cap_rows = 0;
    if (DWIRF_min_report_arm < 0) DWIRF_min_report_arm = 0;
    if (DWIRF_post_alignout_dup_cache_radius < 0) DWIRF_post_alignout_dup_cache_radius = 0;
    if (DWIRF_shared_ir_cache_mmap_capacity < 1) DWIRF_shared_ir_cache_mmap_capacity = 1;
    if (DWIRF_shared_ir_cache_mmap_center_bin_size < 128) DWIRF_shared_ir_cache_mmap_center_bin_size = 128;
    DWIRF_effective_lower_distance = DWIRF_D - DWIRF_W;
    if (DWIRF_effective_lower_distance < 1) DWIRF_effective_lower_distance = 1;
    DWIRF_history_width = (DWIRF_D + DWIRF_W) - DWIRF_effective_lower_distance + 1;
    fprintf(stderr,
            "\nDW-IRF config:\n"
            "  D = %d\n"
            "  W = %d\n"
            "  interval_size = %d\n"
            "  tuple_index = %d (%s)\n"
            "  distance window = [%d,%d]\n"
            "  history mode = lagged_window\n"
            "  history source = %s\n"
            "  full history map dir = %s\n"
            "  center-only diagnostic = %s\n"
            "  cap inward alignment = %s\n"
            "  alignment cap extra = %d\n"
            "  cap outward alignment = %s\n"
            "  outward alignment cap extra = %d\n"
            "  outward alignment cap rows = %d\n"
            "  selective refinement = %s\n"
            "  refine inward on cap = %s\n"
            "  refine outward on cap = %s\n"
            "  refinement cap rows = %d\n"
            "  refine require final score positive = %s\n"
            "  refine require capped ALIGNIN success = %s\n"
            "  C2 preserve capped gate = %s\n"
            "  refine min terminal rowscore = %d\n"
            "  min report arm = %d\n"
            "  cache post-ALIGNOUT duplicate rejections = %s\n"
            "  post-ALIGNOUT duplicate cache radius = %d\n"
            "  shared IR cache mode = %s\n"
            "  shared IR cache skips TSV = %s\n"
            "  shared IR cache publications TSV = %s\n"
            "  shared IR cache stats TSV = %s\n"
            "  shared IR cache mmap path = %s\n"
            "  shared IR cache mmap capacity = %lld\n"
            "  shared IR cache mmap center bin size = %d\n"
            "  boundary failure cache = %s\n"
            "  boundary failure activate count = %d\n"
            "  boundary failure probe every skips = %d\n"
            "  boundary failure TTL bp = %d\n"
            "  boundary failure require weak raw outside = %s\n"
            "  chain filter mode = %s\n"
            "  chain-side throttle = %s\n"
            "  chain-side probe mode = %s\n"
            "  chain-side failure activate count = %d\n"
            "  chain-side probe min bp = %d\n"
            "  chain-side probe max bp = %d\n"
            "  chain-side frontier bin bp = %d\n"
            "  chain-side frontier probes per bin = %d\n"
            "  chain-side probe failure weight = %d\n"
            "  chain-side failure max score = %d\n"
            "  chain-side extension min arm = %d\n"
            "  chain-side extension min bp = %d\n"
            "  chain-side extension credit = %d\n"
            "  chain span margin base = %d\n"
            "  chain span margin step = %d\n"
            "  chain span margin max = %d\n"
            "  adaptive pre-ALIGNIN chain filter = %s\n"
            "  adaptive pre-ALIGNIN skip TSV = %s\n"
            "  adaptive chain stats TSV = %s\n"
            "  active history width ~= %d\n"
            "  old history mode = 0_to_D_plus_W\n",
            DWIRF_D, DWIRF_W, DWIRF_interval_size,
            DWIRF_tuple_index, DWIRF_tuple_index_meaning(DWIRF_tuple_index),
            DWIRF_effective_lower_distance, DWIRF_D + DWIRF_W,
            DWIRF_use_full_history_map ? "full_map" : "per_run_lagged_array",
            DWIRF_full_history_map_dir ? DWIRF_full_history_map_dir : "",
            DWIRF_center_only ? "yes" : "no",
            DWIRF_cap_inward_alignment ? "yes" : "no",
            DWIRF_alignment_cap_extra,
            DWIRF_cap_outward_alignment ? "yes" : "no",
            DWIRF_outward_alignment_cap_extra,
            DWIRF_outward_alignment_cap_rows,
            DWIRF_selective_refinement ? "yes" : "no",
            DWIRF_refine_inward_on_cap ? "yes" : "no",
            DWIRF_refine_outward_on_cap ? "yes" : "no",
            DWIRF_refinement_cap_rows,
            DWIRF_refine_require_final_score_positive ? "yes" : "no",
            DWIRF_refine_require_capped_success ? "yes" : "no",
            DWIRF_c2_preserve_capped_gate ? "yes" : "no",
            DWIRF_refine_min_terminal_rowscore,
            DWIRF_min_report_arm,
            DWIRF_cache_post_alignout_dup_rejections ? "yes" : "no",
            DWIRF_post_alignout_dup_cache_radius,
            DWIRF_shared_ir_cache_mode == 2 ? "shared" : (DWIRF_shared_ir_cache_mode == 1 ? "local" : "none"),
            DWIRF_shared_ir_cache_skips_tsv_path ? DWIRF_shared_ir_cache_skips_tsv_path : "",
            DWIRF_shared_ir_cache_publications_tsv_path ? DWIRF_shared_ir_cache_publications_tsv_path : "",
            DWIRF_shared_ir_cache_stats_tsv_path ? DWIRF_shared_ir_cache_stats_tsv_path : "",
            DWIRF_shared_ir_cache_mmap_path ? DWIRF_shared_ir_cache_mmap_path : "",
            DWIRF_shared_ir_cache_mmap_capacity,
            DWIRF_shared_ir_cache_mmap_center_bin_size,
            DWIRF_boundary_failure_cache_enabled ? "yes" : "no",
            DWIRF_boundary_failure_activate_count,
            DWIRF_boundary_failure_probe_every_skips,
            DWIRF_boundary_failure_ttl_bp,
            DWIRF_boundary_failure_require_weak_raw_outside ? "yes" : "no",
            DWIRF_chain_filter_mode == DWIRF_CHAIN_FILTER_MODE_AGGRESSIVE ? "aggressive" :
                (DWIRF_chain_filter_mode == DWIRF_CHAIN_FILTER_MODE_RELAXED ? "relaxed" : "legacy"),
            DWIRF_chain_side_throttle_enabled ? "yes" : "no",
            DWIRF_chain_side_probe_mode == DWIRF_CHAIN_SIDE_PROBE_MODE_FRONTIER ? "frontier" : "scan",
            DWIRF_chain_side_failure_activate_count,
            DWIRF_chain_side_probe_min_bp,
            DWIRF_chain_side_probe_max_bp,
            DWIRF_chain_side_frontier_bin_bp,
            DWIRF_chain_side_frontier_probes_per_bin,
            DWIRF_chain_side_probe_failure_weight,
            DWIRF_chain_side_failure_max_score,
            DWIRF_chain_side_extension_min_arm,
            DWIRF_chain_side_extension_min_bp,
            DWIRF_chain_side_extension_credit,
            DWIRF_shared_chain_span_margin_base,
            DWIRF_shared_chain_span_margin_step,
            DWIRF_shared_chain_span_margin_max,
            DWIRF_adaptive_prealign_chain_filter ? "yes" : "no",
            DWIRF_adaptive_prealign_skip_tsv_path ? DWIRF_adaptive_prealign_skip_tsv_path : "",
            DWIRF_adaptive_chain_stats_tsv_path ? DWIRF_adaptive_chain_stats_tsv_path : "",
            DWIRF_history_width);
}

static void DWIRF_open_center_csv_if_needed(void) {
    if (!DWIRF_center_only) return;
    if (DWIRF_center_csv_fp != NULL) return;
    if (DWIRF_center_csv_path == NULL) DWIRF_center_csv_path = "dw_irf_passed_centers.csv";
    DWIRF_center_csv_fp = fopen(DWIRF_center_csv_path, "w");
    if (DWIRF_center_csv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open center CSV: %s\n", DWIRF_center_csv_path);
        exit(2);
    }
    fprintf(DWIRF_center_csv_fp,
            "D,W,tuple_index,tuple_size,interval_index,interval_size,rnkp,frequent_center_ratio,"
            "scan_i,previous_tuple_end,distance,center2,center_bp,interval_matches,"
            "suspect_left_start,suspect_left_end,suspect_right_start,suspect_right_end,"
            "seed_left_start,seed_left_end,seed_right_start,seed_right_end\n");
}

static void DWIRF_log_center_pass(int g, int h, int i, int previous_tuple_end, int d,
                                  int center2, int intervalsize, int rnkp,
                                  double frequent_center_ratio, int im3) {
    int seed_left_start;
    int seed_right_start;
    int suspect_left_start;
    int suspect_left_end;
    int suspect_right_start;
    int suspect_right_end;
    DWIRF_centers_passing_interval++;
    if (!DWIRF_center_only) return;
    DWIRF_open_center_csv_if_needed();
    seed_left_start = previous_tuple_end - Tuplesize[g] + 1;
    seed_right_start = i - Tuplesize[g] + 1;
    suspect_left_start = previous_tuple_end - intervalsize + 1;
    suspect_left_end = previous_tuple_end;
    suspect_right_start = i - intervalsize + 1;
    suspect_right_end = i;
    if (suspect_left_start < 1) suspect_left_start = 1;
    if (suspect_right_start < 1) suspect_right_start = 1;
    fprintf(DWIRF_center_csv_fp,
            "%d,%d,%d,%d,%d,%d,%d,%.6f,%d,%d,%d,%d,%.3f,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
            DWIRF_D, DWIRF_W, g, Tuplesize[g], h, intervalsize, rnkp, frequent_center_ratio,
            i, previous_tuple_end, d, center2, center2 / 2.0, im3,
            suspect_left_start, suspect_left_end, suspect_right_start, suspect_right_end,
            seed_left_start, previous_tuple_end, seed_right_start, i);
}

static int DWIRF_inward_alignment_cap(int g) {
    int cap = DWIRF_interval_size + 4 * Delta[g] + DWIRF_alignment_cap_extra;
    if (cap < DWIRF_interval_size) cap = DWIRF_interval_size;
    if (cap < 1) cap = 1;
    return cap;
}

static int DWIRF_cap_classlength_for_alignin(int g) {
    int cap;
    if (!DWIRF_cap_inward_alignment) return Classlength;
    cap = DWIRF_inward_alignment_cap(g);
    if (Classlength > cap) return cap;
    return Classlength;
}

static int DWIRF_outward_alignment_cap(int g) {
    int cap;
    if (DWIRF_outward_alignment_cap_rows > 0) return DWIRF_outward_alignment_cap_rows;
    cap = DWIRF_interval_size + 4 * Delta[g] + DWIRF_outward_alignment_cap_extra;
    if (cap < DWIRF_interval_size) cap = DWIRF_interval_size;
    return cap;
}

static int DWIRF_cap_classlength_for_alignout(int g) {
    int cap;
    if (!DWIRF_cap_outward_alignment) return Classlength;
    cap = DWIRF_outward_alignment_cap(g);
    if (Classlength > cap) return cap;
    return Classlength;
}

static void DWIRF_double_vector_push(struct DWIRF_double_vector *vec, double value) {
    double *new_values;
    if (vec->n >= vec->cap) {
        vec->cap = vec->cap ? vec->cap * 2 : 1024;
        new_values = (double *)realloc(vec->values, vec->cap * sizeof(double));
        if (new_values == NULL) {
            fprintf(stderr, "\nDW-IRF error: cannot allocate double vector.\n");
            exit(2);
        }
        vec->values = new_values;
    }
    vec->values[vec->n++] = value;
}

static void DWIRF_int_vector_push(struct DWIRF_int_vector *vec, int value) {
    int *new_values;
    if (vec->n >= vec->cap) {
        vec->cap = vec->cap ? vec->cap * 2 : 1024;
        new_values = (int *)realloc(vec->values, vec->cap * sizeof(int));
        if (new_values == NULL) {
            fprintf(stderr, "\nDW-IRF error: cannot allocate int vector.\n");
            exit(2);
        }
        vec->values = new_values;
    }
    vec->values[vec->n++] = value;
}

static int DWIRF_compare_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static int DWIRF_compare_int(const void *a, const void *b) {
    int ia = *(const int *)a;
    int ib = *(const int *)b;
    return (ia > ib) - (ia < ib);
}

static double DWIRF_double_percentile(struct DWIRF_double_vector *vec, double p) {
    long long idx;
    if (vec->n <= 0) return 0.0;
    qsort(vec->values, vec->n, sizeof(double), DWIRF_compare_double);
    idx = (long long)ceil((p / 100.0) * vec->n) - 1;
    if (idx < 0) idx = 0;
    if (idx >= vec->n) idx = vec->n - 1;
    return vec->values[idx];
}

static int DWIRF_int_percentile(struct DWIRF_int_vector *vec, double p) {
    long long idx;
    if (vec->n <= 0) return 0;
    qsort(vec->values, vec->n, sizeof(int), DWIRF_compare_int);
    idx = (long long)ceil((p / 100.0) * vec->n) - 1;
    if (idx < 0) idx = 0;
    if (idx >= vec->n) idx = vec->n - 1;
    return vec->values[idx];
}

static void DWIRF_open_alignout_tsv_if_needed(void) {
    if (DWIRF_alignout_tsv_fp != NULL) return;
    if (DWIRF_alignout_tsv_path == NULL) return;
    DWIRF_alignout_tsv_fp = fopen(DWIRF_alignout_tsv_path, "w");
    if (DWIRF_alignout_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open ALIGNOUT TSV: %s\n", DWIRF_alignout_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_alignout_tsv_fp,
            "call_id\tcenter2\ti\tD\tW\talignout_time_sec\tproduced_output\t"
            "left_start\tleft_end\tright_start\tright_end\tarm_length\tspacer_length\t"
            "score\ttuple_index\tinterval_size\tclasslength_alignout_if_available\t"
            "ALIGNOUT_stop_reason\tALIGNOUT_hit_row_limit\tALIGNOUT_final_row_index\t"
            "ALIGNOUT_final_maxrowscore\tALIGNOUT_max_score_seen\n");
}

static void DWIRF_log_alignout_call(long long call_id, int center2, int i, double time_sec,
                                    int produced_output, int left_start, int left_end,
                                    int right_start, int right_end, int arm_length,
                                    int spacer_length, int score, int g, int intervalsize,
                                    int classlength_alignout,
                                    int alignout_stop_reason,
                                    int alignout_hit_row_limit,
                                    int alignout_final_row_index,
                                    int alignout_final_maxrowscore,
                                    int alignout_max_score_seen) {
    DWIRF_open_alignout_tsv_if_needed();
    DWIRF_double_vector_push(&DWIRF_alignout_time_values, time_sec);
    if (produced_output) {
        DWIRF_int_vector_push(&DWIRF_alignout_arm_len_values, arm_length);
        DWIRF_int_vector_push(&DWIRF_alignout_spacer_len_values, spacer_length);
        DWIRF_int_vector_push(&DWIRF_alignout_score_values, score);
    }
    if (DWIRF_alignout_tsv_fp == NULL) return;
    fprintf(DWIRF_alignout_tsv_fp,
            "%lld\t%d\t%d\t%d\t%d\t%.9f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
            call_id, center2, i, DWIRF_D, DWIRF_W, time_sec, produced_output,
            left_start, left_end, right_start, right_end, arm_length, spacer_length,
            score, g, intervalsize, classlength_alignout,
            alignout_stop_reason, alignout_hit_row_limit, alignout_final_row_index,
            alignout_final_maxrowscore, alignout_max_score_seen);
}

struct DWIRF_support_summary {
    int bins_occupied;
    int support_span;
    double support_match_count;
    double bin_counts[4];
};

struct DWIRF_alignment_summary {
    int left_len;
    int right_len;
    int min_arm_len;
    double mean_arm_len;
    int spacer_len;
    double identity;
    double indel_pct;
};

static int DWIRF_support_span_right(int g, int cindex, int h, int i);

static void DWIRF_open_alignin_candidate_tsv_if_needed(void) {
    if (DWIRF_alignin_candidate_tsv_fp != NULL) return;
    if (DWIRF_alignin_candidate_tsv_path == NULL) return;
    DWIRF_alignin_candidate_tsv_fp = fopen(DWIRF_alignin_candidate_tsv_path, "w");
    if (DWIRF_alignin_candidate_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open ALIGNIN candidate TSV: %s\n", DWIRF_alignin_candidate_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_alignin_candidate_tsv_fp,
            "candidate_id\tchrom\tD\tW\tinterval_size\ttuple_size\tscan_i\tprevious_tuple_end\tdistance\t"
            "center2\tcenter_bp\tdelta\tRNKP\tRNKP_exp\tRNKP_var\tRNKP_sd\tfrequent_center_ratio\t"
            "preliminary_interval_matches\taggregate_interval_matches\tcenter_score\tcenter_score_over_RNKP\t"
            "support_bins_occupied\tsupport_span\tsupport_match_count\tsupport_bin_count_1\tsupport_bin_count_2\t"
            "support_bin_count_3\tsupport_bin_count_4\tpassed_original_preliminary_gate\tpassed_TestIntervalCriteria34\t"
            "centerseen_before_alignin\tALIGNIN_classlength_before_cap\tALIGNIN_classlength_after_cap\tALIGNIN_score\t"
            "ALIGNIN_stop_reason\tALIGNIN_hit_row_limit\tALIGNIN_final_row_index\tALIGNIN_final_maxrowscore\tALIGNIN_max_score_seen\t"
            "ALIGNIN_refinement_attempted\tALIGNIN_refinement_success\tALIGNIN_refined_stop_reason\t"
            "ALIGNIN_refined_final_row_index\tALIGNIN_refined_final_maxrowscore\tALIGNIN_refined_score\t"
            "ALIGNIN_refined_classlength\tALIGNIN_rows_added_by_refinement\t"
            "ALIGNIN_success\tALIGNOUT_attempted\tALIGNOUT_success\tALIGNOUT_score\tALIGNOUT_reported\t"
            "ALIGNOUT_stop_reason\tALIGNOUT_hit_row_limit\tALIGNOUT_final_row_index\tALIGNOUT_final_maxrowscore\tALIGNOUT_max_score_seen\t"
            "output_left_start\toutput_left_end\toutput_right_start\toutput_right_end\toutput_left_len\toutput_right_len\t"
            "output_min_arm_len\toutput_mean_arm_len\toutput_spacer_len\toutput_identity\toutput_indel_pct\toutput_score\t"
            "final_arm_length_for_filtering\tuseful_large_arm_1kb\tuseful_large_arm_2kb\tuseful_large_arm_5kb\t"
            "useful_large_arm_10kb\tzero_output\t"
            "ALIGNIN_left_len\tALIGNIN_right_len\tALIGNIN_min_arm_len\tALIGNIN_mean_arm_len\tALIGNIN_spacer_len\t"
            "ALIGNIN_identity\tALIGNIN_indel_pct\tALIGNIN_time_sec\tALIGNOUT_time_sec\n");
}

static void DWIRF_support_summary_for_center(int g, int cindex, int h, int i, struct DWIRF_support_summary *summary) {
    int intervalsize = Intervals[g].size[h];
    int start = i - intervalsize + 1;
    int b;
    struct matchentry3 *entry;
    for (b=0; b<4; b++) summary->bin_counts[b] = 0.0;
    summary->bins_occupied = 0;
    summary->support_span = DWIRF_support_span_right(g, cindex, h, i);
    summary->support_match_count = 0.0;
    if (start < 1) start = 1;
    entry = Center3[g][cindex].interval_lo[h];
    if (entry == NULL) entry = Center3[g][cindex].match;
    while (entry != NULL) {
        if (entry->h_index >= start && entry->l_index <= i) {
            int lo = entry->l_index;
            int hi = entry->h_index;
            int pos;
            if (lo < start) lo = start;
            if (hi > i) hi = i;
            for (pos=lo; pos<=hi; pos++) {
                int bin = ((pos - start) * 4) / intervalsize;
                if (bin < 0) bin = 0;
                if (bin >= 4) bin = 3;
                if (bin < 4) summary->bin_counts[bin] += 1.0;
                summary->support_match_count += 1.0;
            }
        }
        entry = entry->next;
    }
    for (b=0; b<4; b++) if (summary->bin_counts[b] > 0.0) summary->bins_occupied++;
}

static struct DWIRF_alignment_summary DWIRF_compute_alignment_summary(void) {
    struct DWIRF_alignment_summary s;
    int lp, match_count, mismatch_count, indel_count, x;
    s.left_len = 0;
    s.right_len = 0;
    s.min_arm_len = 0;
    s.mean_arm_len = 0.0;
    s.spacer_len = 0;
    s.identity = 0.0;
    s.indel_pct = 0.0;
    match_count = mismatch_count = indel_count = 0;
    for (lp=1; lp<=AlignPair.length; lp++) {
        if (AlignPair.textprime[lp] != '-') s.left_len++;
        if (AlignPair.textsecnd[lp] != '-') s.right_len++;
        if ((AlignPair.textprime[lp] != '-') && (AlignPair.textsecnd[lp] != '-')) {
            if (AlignPair.textprime[lp] == AlignPair.textsecnd[lp]
#ifdef IRF_GT_MATCH_YES
                || (Gtmatchyesno && ((AlignPair.textprime[lp]=='G'&&AlignPair.textsecnd[lp]=='A') || (AlignPair.textprime[lp]=='T'&&AlignPair.textsecnd[lp]=='C')))
#endif
            ) match_count++;
            else mismatch_count++;
        } else if (AlignPair.textprime[lp] != '-' || AlignPair.textsecnd[lp] != '-') {
            indel_count++;
        }
    }
    x = match_count + mismatch_count + indel_count;
    s.min_arm_len = min(s.left_len, s.right_len);
    s.mean_arm_len = (s.left_len + s.right_len) / 2.0;
    if (AlignPair.length > 0) {
        s.spacer_len = ECstart + AlignPair.indexsecnd[AlignPair.length] - AlignPair.indexprime[AlignPair.length] - 1;
    }
    if (x > 0) {
        s.identity = 100.0 * (double)match_count / (double)x;
        s.indel_pct = 100.0 * (double)indel_count / (double)x;
    }
    return s;
}

static int DWIRF_centerseen_debug_target_center(int center2) {
    return center2 == 56999739 || center2 == 58438306 || center2 == 59041015 ||
           center2 == 59030343 || center2 == 58936748;
}

static const char *DWIRF_centerseen_reason_name(int reason) {
    switch (reason) {
        case DWIRF_CENTERSEEN_REASON_FOUND:
            return "found";
        case DWIRF_CENTERSEEN_REASON_CENTER_MATCH_I_OUTSIDE_RIGHT_INTERVAL:
            return "center_match_i_outside_right_interval";
        case DWIRF_CENTERSEEN_REASON_INTCHECK_REJECTED:
            return "intcheck_rejected";
        case DWIRF_CENTERSEEN_REASON_CENTER_MATCH_RIGHT_INTERVAL_MISMATCH:
            return "center_match_right_interval_mismatch";
        case DWIRF_CENTERSEEN_REASON_PASSED_SORT_WINDOW:
            return "passed_sorted_window_no_center_match";
        default:
            return "none";
    }
}

static void DWIRF_open_centerseen_debug_tsv_if_needed(void) {
    if (DWIRF_centerseen_debug_tsv_fp != NULL) return;
    if (DWIRF_centerseen_debug_tsv_path == NULL) return;
    DWIRF_centerseen_debug_tsv_fp = fopen(DWIRF_centerseen_debug_tsv_path, "w");
    if (DWIRF_centerseen_debug_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open centerseen debug TSV: %s\n", DWIRF_centerseen_debug_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_centerseen_debug_tsv_fp,
            "candidate_id\tcenter2\tscan_i\tprevious_tuple_end\tdistance\tg\th\t"
            "pre_found\tpre_reason\tpre_entry_center2\tpre_entry_rightstart\tpre_entry_rightend\tpre_entry_delta\tpre_entry_g\tpre_entry_h\t"
            "ALIGNIN_score\tALIGNOUT_success\tALIGNOUT_score\t"
            "post_query_rightstart\tpost_query_rightend\tpost_found\tpost_reason\t"
            "post_entry_center2\tpost_entry_rightstart\tpost_entry_rightend\tpost_entry_delta\tpost_entry_g\tpost_entry_h\t"
            "ALIGNOUT_reported\treport_left_start\treport_left_end\treport_right_start\treport_right_end\treport_arm_len\treport_spacer_len\n");
}

static void DWIRF_log_centerseen_debug(long long candidate_id, int center2, int scan_i,
                                       int previous_tuple_end, int distance, int g, int h,
                                       int pre_found, int pre_reason, int pre_center,
                                       int pre_rightstart, int pre_rightend, int pre_delta,
                                       int pre_g, int pre_h,
                                       int alignin_score, int alignout_success, int alignout_score,
                                       int post_query_rightstart, int post_query_rightend,
                                       int post_found, int post_reason, int post_center,
                                       int post_rightstart, int post_rightend, int post_delta,
                                       int post_g, int post_h,
                                       int alignout_reported, int report_left_start, int report_left_end,
                                       int report_right_start, int report_right_end,
                                       int report_arm_len, int report_spacer_len) {
    if (DWIRF_centerseen_debug_tsv_path == NULL) return;
    if (!DWIRF_centerseen_debug_target_center(center2)) return;
    DWIRF_open_centerseen_debug_tsv_if_needed();
    if (DWIRF_centerseen_debug_tsv_fp == NULL) return;
    fprintf(DWIRF_centerseen_debug_tsv_fp,
            "%lld\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%d\t"
            "%d\t%d\t%d\t%s\t"
            "%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
            candidate_id, center2, scan_i, previous_tuple_end, distance, g, h,
            pre_found, DWIRF_centerseen_reason_name(pre_reason), pre_center,
            pre_rightstart, pre_rightend, pre_delta, pre_g, pre_h,
            alignin_score, alignout_success, alignout_score,
            post_query_rightstart, post_query_rightend, post_found,
            DWIRF_centerseen_reason_name(post_reason), post_center,
            post_rightstart, post_rightend, post_delta, post_g, post_h,
            alignout_reported, report_left_start, report_left_end,
            report_right_start, report_right_end, report_arm_len, report_spacer_len);
}

static void DWIRF_log_alignin_candidate(long long candidate_id, const char *chrom, int g, int h, int i,
                                        int previous_tuple_end, int distance, int center2,
                                        double preliminary_interval_matches,
                                        double aggregate_interval_matches,
                                        double frequent_center_ratio,
                                        struct DWIRF_support_summary *support,
                                        int centerseen_before_alignin,
                                        int alignin_classlength_before_cap,
                                        int alignin_classlength_after_cap,
                                        int alignin_score,
                                        struct DWIRF_alignment_summary *alignin_summary,
                                        int alignin_stop_reason,
                                        int alignin_hit_row_limit,
                                        int alignin_final_row_index,
                                        int alignin_final_maxrowscore,
                                        int alignin_max_score_seen,
                                        int alignin_refinement_attempted,
                                        int alignin_refinement_success,
                                        int alignin_refined_stop_reason,
                                        int alignin_refined_final_row_index,
                                        int alignin_refined_final_maxrowscore,
                                        int alignin_refined_score,
                                        int alignin_refined_classlength,
                                        int alignin_rows_added_by_refinement,
                                        int alignin_success,
                                        int alignout_attempted,
                                        int alignout_success,
                                        int alignout_score,
                                        int alignout_reported,
                                        int alignout_stop_reason,
                                        int alignout_hit_row_limit,
                                        int alignout_final_row_index,
                                        int alignout_final_maxrowscore,
                                        int alignout_max_score_seen,
                                        int output_left_start,
                                        int output_left_end,
                                        int output_right_start,
                                        int output_right_end,
                                        struct DWIRF_alignment_summary *output_summary,
                                        int output_score,
                                        double alignin_time_sec,
                                        double alignout_time_sec) {
    double rnkp_exp = 0.0, rnkp_var = 0.0, rnkp_sd = 0.0;
    double center_score_over_rnkp = 0.0;
    int rnkp = Intervals[g].RNKP[h];
    int final_arm_length_for_filtering;
    struct distribution_parameters distparam;
    if (DWIRF_alignin_candidate_tsv_path == NULL) return;
    DWIRF_open_alignin_candidate_tsv_if_needed();
    if (DWIRF_alignin_candidate_tsv_fp == NULL) return;
    distparam = distribution_k_run_sums_version4(Pmatch, Intervals[g].size[h], Tuplesize[g]);
    rnkp_exp = distparam.exp;
    rnkp_var = distparam.var;
    rnkp_sd = sqrt(rnkp_var);
    if (rnkp > 0) center_score_over_rnkp = aggregate_interval_matches / (double)rnkp;
    final_arm_length_for_filtering = alignout_reported ? output_summary->min_arm_len : 0;
    fprintf(DWIRF_alignin_candidate_tsv_fp,
            "%lld\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.3f\t%d\t%d\t%.12f\t%.12f\t%.12f\t%.12f\t"
            "%.6f\t%.6f\t%.6f\t%.9f\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.3f\t%d\t%.6f\t%.6f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%d\t%.3f\t%d\t%.6f\t%.6f\t%.9f\t%.9f\n",
            candidate_id, chrom, DWIRF_D, DWIRF_W, Intervals[g].size[h], Tuplesize[g],
            i, previous_tuple_end, distance, center2, center2 / 2.0, Intervals[g].delta[h], rnkp,
            rnkp_exp, rnkp_var, rnkp_sd, frequent_center_ratio,
            preliminary_interval_matches, aggregate_interval_matches, aggregate_interval_matches, center_score_over_rnkp,
            support->bins_occupied, support->support_span, support->support_match_count,
            support->bin_counts[0], support->bin_counts[1], support->bin_counts[2], support->bin_counts[3],
            1, 1,
            centerseen_before_alignin, alignin_classlength_before_cap, alignin_classlength_after_cap,
            alignin_score,
            alignin_stop_reason, alignin_hit_row_limit, alignin_final_row_index, alignin_final_maxrowscore, alignin_max_score_seen,
            alignin_refinement_attempted, alignin_refinement_success, alignin_refined_stop_reason,
            alignin_refined_final_row_index, alignin_refined_final_maxrowscore, alignin_refined_score,
            alignin_refined_classlength, alignin_rows_added_by_refinement,
            alignin_success, alignout_attempted, alignout_success, alignout_score, alignout_reported,
            alignout_stop_reason, alignout_hit_row_limit, alignout_final_row_index, alignout_final_maxrowscore, alignout_max_score_seen,
            output_left_start, output_left_end, output_right_start, output_right_end,
            output_summary->left_len, output_summary->right_len, output_summary->min_arm_len,
            output_summary->mean_arm_len, output_summary->spacer_len, output_summary->identity,
            output_summary->indel_pct, output_score, final_arm_length_for_filtering,
            final_arm_length_for_filtering >= 1000, final_arm_length_for_filtering >= 2000,
            final_arm_length_for_filtering >= 5000, final_arm_length_for_filtering >= 10000,
            final_arm_length_for_filtering == 0,
            alignin_summary->left_len, alignin_summary->right_len, alignin_summary->min_arm_len,
            alignin_summary->mean_arm_len, alignin_summary->spacer_len,
            alignin_summary->identity, alignin_summary->indel_pct,
            alignin_time_sec, alignout_time_sec);
}

static void DWIRF_open_compare_alignin_tsv_if_needed(void) {
    if (!DWIRF_compare_capped_vs_full_alignin) return;
    if (DWIRF_compare_alignin_tsv_fp != NULL) return;
    if (DWIRF_compare_alignin_tsv_path == NULL) return;
    DWIRF_compare_alignin_tsv_fp = fopen(DWIRF_compare_alignin_tsv_path, "w");
    if (DWIRF_compare_alignin_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open ALIGNIN compare TSV: %s\n", DWIRF_compare_alignin_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_compare_alignin_tsv_fp,
            "sample_id\tcenter2\ti\tD\tW\tcapped_classlength\tfull_classlength\t"
            "capped_passed\tfull_passed\tcapped_score_if_available\tfull_score_if_available\t"
            "capped_time_sec\tfull_time_sec\twould_capped_send_to_alignout\twould_full_send_to_alignout\n");
}

static void DWIRF_log_compare_alignin_sample(int center2, int i, int capped_classlength,
                                             int full_classlength, int capped_passed,
                                             int full_passed, int capped_score,
                                             int full_score, double capped_time,
                                             double full_time) {
    DWIRF_compare_alignin_samples++;
    if (capped_passed) DWIRF_compare_alignin_capped_passes++;
    if (full_passed) DWIRF_compare_alignin_full_passes++;
    DWIRF_open_compare_alignin_tsv_if_needed();
    if (DWIRF_compare_alignin_tsv_fp == NULL) return;
    fprintf(DWIRF_compare_alignin_tsv_fp,
            "%lld\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.9f\t%.9f\t%d\t%d\n",
            DWIRF_compare_alignin_samples, center2, i, DWIRF_D, DWIRF_W,
            capped_classlength, full_classlength, capped_passed, full_passed,
            capped_score, full_score, capped_time, full_time,
            capped_passed, full_passed);
}

static int DWIRF_support_span_right(int g, int cindex, int h, int i) {
    int intervalsize = Intervals[g].size[h];
    int start = i - intervalsize + 1;
    int min_pos = i + 1;
    int max_pos = -1;
    struct matchentry3 *entry;
    if (start < 1) start = 1;
    entry = Center3[g][cindex].interval_lo[h];
    if (entry == NULL) entry = Center3[g][cindex].match;
    while (entry != NULL) {
        if (entry->h_index >= start && entry->l_index <= i) {
            int lo = entry->l_index;
            int hi = entry->h_index;
            if (lo < start) lo = start;
            if (hi > i) hi = i;
            if (lo < min_pos) min_pos = lo;
            if (hi > max_pos) max_pos = hi;
        }
        entry = entry->next;
    }
    if (max_pos < min_pos) return 0;
    return max_pos - min_pos + 1;
}

static unsigned int DWIRF_rejected_center_hash_index(int g, int center_cluster, int right_cluster) {
    unsigned long long x;
    x = (unsigned long long)(unsigned int)g;
    x = x * 1000037ULL ^ (unsigned long long)(unsigned int)center_cluster;
    x = x * 1000211ULL ^ (unsigned long long)(unsigned int)right_cluster;
    return (unsigned int)(x % DWIRF_REJECTED_CENTER_HASH_SIZE);
}

static int DWIRF_rejected_center_cache_hit(int g, int center2, int right_i) {
    int center_cluster;
    int right_cluster;
    unsigned int bucket;
    struct DWIRF_rejected_center_entry *entry;
    if (!DWIRF_cache_rejected_spread_centers) return 0;
    center_cluster = center2 / (2 * DWIRF_reject_center_cluster_bp);
    right_cluster = right_i / DWIRF_reject_right_cluster_bp;
    bucket = DWIRF_rejected_center_hash_index(g, center_cluster, right_cluster);
    entry = DWIRF_rejected_center_hash[bucket];
    while (entry != NULL) {
        if (entry->g == g && entry->center_cluster == center_cluster && entry->right_cluster == right_cluster) {
            if (DWIRF_reject_cache_ttl_bp == 0 || abs(right_i - entry->last_i) <= DWIRF_reject_cache_ttl_bp) {
                entry->last_i = right_i;
                return 1;
            }
        }
        entry = entry->next;
    }
    return 0;
}

static void DWIRF_add_rejected_center_cache(int g, int center2, int right_i) {
    int center_cluster;
    int right_cluster;
    unsigned int bucket;
    struct DWIRF_rejected_center_entry *entry;
    if (!DWIRF_cache_rejected_spread_centers) return;
    center_cluster = center2 / (2 * DWIRF_reject_center_cluster_bp);
    right_cluster = right_i / DWIRF_reject_right_cluster_bp;
    bucket = DWIRF_rejected_center_hash_index(g, center_cluster, right_cluster);
    entry = (struct DWIRF_rejected_center_entry *)scalloc(1, sizeof(struct DWIRF_rejected_center_entry));
    entry->g = g;
    entry->center_cluster = center_cluster;
    entry->right_cluster = right_cluster;
    entry->last_i = right_i;
    entry->next = DWIRF_rejected_center_hash[bucket];
    DWIRF_rejected_center_hash[bucket] = entry;
}

static int DWIRF_post_alignout_dup_center_bucket_width(int g) {
    int width = 2 * Delta[g] + 1;
    if (width <= 0) width = 1;
    return width;
}

static unsigned int DWIRF_post_alignout_dup_cache_hash_index(int g, int h, int center_bucket) {
    unsigned long long x;
    x = (unsigned long long)(unsigned int)g;
    x = x * 1000037ULL ^ (unsigned long long)(unsigned int)h;
    x = x * 1000211ULL ^ (unsigned long long)(unsigned int)center_bucket;
    return (unsigned int)(x % DWIRF_POST_ALIGNOUT_DUP_CACHE_HASH_SIZE);
}

static int DWIRF_post_alignout_dup_cache_hit(int g, int h, int center2, int scan_i) {
    int width;
    int center_bucket;
    int neighbor;
    int center_tolerance;
    unsigned int bucket;
    struct DWIRF_post_alignout_dup_cache_entry *entry;
    double t0 = DWIRF_stage_metrics_enabled ? DWIRF_wall_time() : 0.0;
    if (!DWIRF_cache_post_alignout_dup_rejections) return 0;
    DWIRF_post_alignout_dup_cache_pre_alignin_checks++;
    width = DWIRF_post_alignout_dup_center_bucket_width(g);
    center_bucket = center2 / width;
    center_tolerance = 2 * Delta[g];
    for (neighbor = center_bucket - 1; neighbor <= center_bucket + 1; neighbor++) {
        bucket = DWIRF_post_alignout_dup_cache_hash_index(g, h, neighbor);
        entry = DWIRF_post_alignout_dup_cache_hash[bucket];
        while (entry != NULL) {
            if (entry->g == g && entry->h == h &&
                abs(center2 - entry->center2) <= center_tolerance &&
                abs(scan_i - entry->scan_i) <= DWIRF_post_alignout_dup_cache_radius) {
                DWIRF_post_alignout_dup_cache_pre_alignin_hits++;
                if (DWIRF_stage_metrics_enabled)
                    DWIRF_stage_prealign_dup_cache_lookup_seconds += DWIRF_wall_time() - t0;
                return 1;
            }
            entry = entry->next;
        }
    }
    if (DWIRF_stage_metrics_enabled)
        DWIRF_stage_prealign_dup_cache_lookup_seconds += DWIRF_wall_time() - t0;
    return 0;
}

static void DWIRF_add_post_alignout_dup_cache(int g, int h, int center2, int scan_i,
                                              int distance, int rightstart, int rightend) {
    int width;
    int center_bucket;
    unsigned int bucket;
    struct DWIRF_post_alignout_dup_cache_entry *entry;
    if (!DWIRF_cache_post_alignout_dup_rejections) return;
    width = DWIRF_post_alignout_dup_center_bucket_width(g);
    center_bucket = center2 / width;
    bucket = DWIRF_post_alignout_dup_cache_hash_index(g, h, center_bucket);
    entry = (struct DWIRF_post_alignout_dup_cache_entry *)scalloc(1, sizeof(struct DWIRF_post_alignout_dup_cache_entry));
    entry->g = g;
    entry->h = h;
    entry->center2 = center2;
    entry->scan_i = scan_i;
    entry->distance = distance;
    entry->rightstart = rightstart;
    entry->rightend = rightend;
    entry->next = DWIRF_post_alignout_dup_cache_hash[bucket];
    DWIRF_post_alignout_dup_cache_hash[bucket] = entry;
    DWIRF_post_alignout_dup_cache_entries_added++;
}

static int DWIRF_interval_len_inclusive(int start, int end) {
    if (end < start) return 0;
    return end - start + 1;
}

static int DWIRF_overlap_len_inclusive(int a_start, int a_end, int b_start, int b_end) {
    int start = max(a_start, b_start);
    int end = min(a_end, b_end);
    if (end < start) return 0;
    return end - start + 1;
}

static double DWIRF_overlap_over_min_len(int a_start, int a_end, int b_start, int b_end) {
    int overlap = DWIRF_overlap_len_inclusive(a_start, a_end, b_start, b_end);
    int a_len = DWIRF_interval_len_inclusive(a_start, a_end);
    int b_len = DWIRF_interval_len_inclusive(b_start, b_end);
    int denom = min(a_len, b_len);
    if (denom <= 0) return 0.0;
    return (double)overlap / (double)denom;
}

static int DWIRF_int_median_small(int *values, int n) {
    int tmp[10];
    int i, j;
    if (n <= 0) return 0;
    if (n > 10) n = 10;
    for (i=0; i<n; i++) tmp[i] = values[i];
    for (i=1; i<n; i++) {
        int v = tmp[i];
        j = i - 1;
        while (j >= 0 && tmp[j] > v) {
            tmp[j+1] = tmp[j];
            j--;
        }
        tmp[j+1] = v;
    }
    if ((n % 2) == 1) return tmp[n/2];
    return (tmp[n/2 - 1] + tmp[n/2]) / 2;
}

static void DWIRF_adaptive_update_chain_radius(struct DWIRF_adaptive_chain *chain) {
    int steps[10];
    int n = 0;
    int i;
    int median_step = 0;
    int max_step = 0;
    int learned_radius;
    int cap_a;
    int cap_s;
    int cap;
    int base_radius;
    if (chain == NULL) return;
    base_radius = chain->base_radius;
    for (i=0; i<chain->recent_step_count; i++) {
        steps[n++] = chain->recent_steps[i];
        if (chain->recent_steps[i] > max_step) max_step = chain->recent_steps[i];
    }
    median_step = DWIRF_int_median_small(steps, n);
    learned_radius = max(base_radius, max(max_step, (int)(1.5 * (double)median_step)));
    cap_a = (int)(0.25 * chain->representative_arm_length);
    cap_s = (int)(0.50 * chain->representative_spacer_length + 0.10 * chain->representative_arm_length);
    cap = max(base_radius, min(min(cap_a, cap_s), 250000));
    chain->learned_radius = learned_radius;
    chain->cap = cap;
    chain->current_radius = (chain->count >= 3) ? min(learned_radius, cap) : base_radius;
    chain->scan_margin = (chain->count >= 3) ? min(10000, (int)(0.01 * chain->representative_arm_length)) : 0;
    if (chain->count >= 3 && !chain->active_reported) {
        chain->active_reported = 1;
        DWIRF_adaptive_chains_active++;
    }
    if (chain->count > DWIRF_adaptive_largest_chain_count) DWIRF_adaptive_largest_chain_count = chain->count;
    if (chain->learned_radius > DWIRF_adaptive_largest_learned_radius) DWIRF_adaptive_largest_learned_radius = chain->learned_radius;
    if (chain->cap > DWIRF_adaptive_largest_cap) DWIRF_adaptive_largest_cap = chain->cap;
    if (chain->current_radius > DWIRF_adaptive_largest_current_radius) DWIRF_adaptive_largest_current_radius = chain->current_radius;
    if (chain->scan_margin > DWIRF_adaptive_largest_scan_margin) DWIRF_adaptive_largest_scan_margin = chain->scan_margin;
}

static struct DWIRF_adaptive_chain *DWIRF_create_adaptive_chain(int arm_length, int spacer_length, int normal_radius) {
    struct DWIRF_adaptive_chain *chain;
    chain = (struct DWIRF_adaptive_chain *)scalloc(1, sizeof(struct DWIRF_adaptive_chain));
    chain->chain_id = ++DWIRF_adaptive_next_chain_id;
    chain->count = 1;
    chain->num_reports_in_chain = 0;
    chain->representative_arm_length = arm_length;
    chain->representative_spacer_length = spacer_length;
    chain->base_radius = normal_radius;
    chain->current_radius = normal_radius;
    chain->learned_radius = normal_radius;
    chain->cap = normal_radius;
    chain->scan_margin = 0;
    chain->center_min = 0;
    chain->center_max = 0;
    chain->right_start_min = 0;
    chain->right_end_max = 0;
    chain->d_expire_max = 0;
    chain->next = DWIRF_adaptive_chains;
    DWIRF_adaptive_chains = chain;
    DWIRF_adaptive_chains_created++;
    if (chain->count > DWIRF_adaptive_largest_chain_count) DWIRF_adaptive_largest_chain_count = chain->count;
    return chain;
}

static int DWIRF_adaptive_report_matches_chain_seed(struct DWIRF_adaptive_report *old_report,
                                                    int left_start, int left_end,
                                                    int right_start, int right_end,
                                                    int arm_length) {
    int arm_tol;
    double left_overlap;
    double right_overlap;
    if (old_report == NULL) return 0;
    if (arm_length < 50000 || old_report->arm_length < 50000) return 0;
    arm_tol = max(5000, (int)(0.05 * (double)old_report->arm_length));
    if (abs(arm_length - old_report->arm_length) > arm_tol) return 0;
    left_overlap = DWIRF_overlap_over_min_len(left_start, left_end, old_report->left_start, old_report->left_end);
    right_overlap = DWIRF_overlap_over_min_len(right_start, right_end, old_report->right_start, old_report->right_end);
    return max(left_overlap, right_overlap) >= 0.80;
}

static void DWIRF_prune_adaptive_reports(int new_left_start) {
    struct DWIRF_adaptive_report *cur;
    int cutoff = new_left_start - 5000000;
    while (DWIRF_adaptive_reports_head != NULL &&
           DWIRF_adaptive_reports_head->right_end < cutoff) {
        cur = DWIRF_adaptive_reports_head;
        DWIRF_adaptive_reports_head = cur->next;
        if (DWIRF_adaptive_reports_tail == cur) DWIRF_adaptive_reports_tail = NULL;
        sfree(cur);
    }
}

static void DWIRF_update_adaptive_chains_from_report(int center2,
                                                     int left_start, int left_end,
                                                     int right_start, int right_end,
                                                     int arm_length, int spacer_length) {
    struct DWIRF_adaptive_report *old_report;
    struct DWIRF_adaptive_report *new_report;
    struct DWIRF_adaptive_report *matched = NULL;
    struct DWIRF_adaptive_chain *chain;
    int normal_radius;
    int center_step;
    int d_expire;
    if (!DWIRF_adaptive_prealign_chain_filter) return;
    normal_radius = 2 * d_range(arm_length);
    d_expire = spacer_length + 2 * arm_length + max(5000, 2 * DWIRF_W);
    DWIRF_prune_adaptive_reports(left_start);
    old_report = DWIRF_adaptive_reports_head;
    while (old_report != NULL) {
        if (old_report->right_end >= left_start - 5000000 &&
            old_report->left_start <= right_end + 5000000 &&
            DWIRF_adaptive_report_matches_chain_seed(old_report,left_start,left_end,right_start,right_end,arm_length)) {
            matched = old_report;
            break;
        }
        old_report = old_report->next;
    }
    if (matched == NULL) {
        chain = DWIRF_create_adaptive_chain(arm_length, spacer_length, normal_radius);
    } else {
        chain = matched->chain;
        if (normal_radius > chain->base_radius) chain->base_radius = normal_radius;
        chain->count++;
        center_step = abs(center2 - matched->center2);
        chain->recent_steps[chain->recent_step_next] = center_step;
        chain->recent_step_next = (chain->recent_step_next + 1) % 10;
        if (chain->recent_step_count < 10) chain->recent_step_count++;
        chain->representative_arm_length += ((double)arm_length - chain->representative_arm_length) / (double)chain->count;
        chain->representative_spacer_length += ((double)spacer_length - chain->representative_spacer_length) / (double)chain->count;
        DWIRF_adaptive_update_chain_radius(chain);
    }
    chain->num_reports_in_chain++;
    if (chain->num_reports_in_chain == 1) {
        chain->center_min = center2;
        chain->center_max = center2;
        chain->right_start_min = right_start;
        chain->right_end_max = right_end;
        chain->d_expire_max = d_expire;
    } else {
        if (center2 < chain->center_min) chain->center_min = center2;
        if (center2 > chain->center_max) chain->center_max = center2;
        if (right_start < chain->right_start_min) chain->right_start_min = right_start;
        if (right_end > chain->right_end_max) chain->right_end_max = right_end;
        if (d_expire > chain->d_expire_max) chain->d_expire_max = d_expire;
    }
    new_report = (struct DWIRF_adaptive_report *)scalloc(1, sizeof(struct DWIRF_adaptive_report));
    new_report->report_id = ++DWIRF_adaptive_next_report_id;
    new_report->center2 = center2;
    new_report->left_start = left_start;
    new_report->left_end = left_end;
    new_report->right_start = right_start;
    new_report->right_end = right_end;
    new_report->arm_length = arm_length;
    new_report->spacer_length = spacer_length;
    new_report->chain = chain;
    if (DWIRF_adaptive_reports_tail == NULL) {
        DWIRF_adaptive_reports_head = new_report;
        DWIRF_adaptive_reports_tail = new_report;
    } else {
        DWIRF_adaptive_reports_tail->next = new_report;
        DWIRF_adaptive_reports_tail = new_report;
    }
}

static void DWIRF_open_adaptive_prealign_skip_tsv_if_needed(void) {
    if (DWIRF_adaptive_prealign_skip_tsv_fp != NULL) return;
    if (DWIRF_adaptive_prealign_skip_tsv_path == NULL) return;
    DWIRF_adaptive_prealign_skip_tsv_fp = fopen(DWIRF_adaptive_prealign_skip_tsv_path, "w");
    if (DWIRF_adaptive_prealign_skip_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open adaptive pre-ALIGNIN skip TSV: %s\n",
                DWIRF_adaptive_prealign_skip_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_adaptive_prealign_skip_tsv_fp,
            "candidate_id\tcandidate_center2\tcandidate_center_bp\tscan_i\tmatched_report_id\t"
            "matched_report_center2\tmatched_report_center_bp\tmatched_report_right_start\tmatched_report_right_end\t"
            "chain_id\tchain_count\tradius_used\tdelta\tscan_margin\tadaptive_radius_only\n");
}

static void DWIRF_log_adaptive_prealign_skip(long long candidate_id, int center2, int scan_i,
                                             struct DWIRF_adaptive_report *report,
                                             int radius_used, int delta, int scan_margin,
                                             int adaptive_only) {
    if (DWIRF_adaptive_prealign_skip_tsv_path == NULL || report == NULL || report->chain == NULL) return;
    DWIRF_open_adaptive_prealign_skip_tsv_if_needed();
    if (DWIRF_adaptive_prealign_skip_tsv_fp == NULL) return;
    fprintf(DWIRF_adaptive_prealign_skip_tsv_fp,
            "%lld\t%d\t%.3f\t%d\t%lld\t%d\t%.3f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
            candidate_id, center2, center2 / 2.0, scan_i, report->report_id,
            report->center2, report->center2 / 2.0, report->right_start, report->right_end,
            report->chain->chain_id, report->chain->count, radius_used, delta, scan_margin, adaptive_only);
}

static int DWIRF_adaptive_prealign_chain_hit(int center2, int scan_i, long long *candidate_id_out) {
    struct DWIRF_adaptive_report *report;
    if (!DWIRF_adaptive_prealign_chain_filter) return 0;
    report = DWIRF_adaptive_reports_head;
    while (report != NULL) {
        struct DWIRF_adaptive_chain *chain = report->chain;
        if (chain != NULL && chain->count >= 3) {
            int radius = chain->current_radius;
            int scan_margin = chain->scan_margin;
            int normal_radius = 2 * d_range(report->arm_length);
            if (scan_i >= report->right_start - scan_margin &&
                scan_i <= report->right_end + scan_margin &&
                abs(center2 - report->center2) <= radius) {
                int adaptive_only = abs(center2 - report->center2) > normal_radius;
                long long candidate_id = ++DWIRF_alignin_candidate_id;
                DWIRF_prealign_skip_adaptive_radius_total++;
                if (adaptive_only) DWIRF_prealign_skip_adaptive_radius_only++;
                DWIRF_log_adaptive_prealign_skip(candidate_id, center2, scan_i, report,
                                                 radius, normal_radius / 2, scan_margin, adaptive_only);
                if (candidate_id_out != NULL) *candidate_id_out = candidate_id;
                return 1;
            }
        }
        report = report->next;
    }
    return 0;
}

static void DWIRF_write_adaptive_chain_stats(void) {
    FILE *fp;
    struct DWIRF_adaptive_chain *chain;
    if (DWIRF_adaptive_chain_stats_tsv_path == NULL) return;
    fp = fopen(DWIRF_adaptive_chain_stats_tsv_path, "w");
    if (fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open adaptive chain stats TSV: %s\n",
                DWIRF_adaptive_chain_stats_tsv_path);
        exit(2);
    }
    fprintf(fp, "chain_id\tcount\tactive\tnum_reports_in_chain\trepresentative_arm_length\trepresentative_spacer_length\tbase_radius\tlearned_radius\tcap\tcurrent_radius\tscan_margin\trecent_step_count\tcenter_min\tcenter_max\tright_start_min\tright_end_max\td_expire_max\n");
    chain = DWIRF_adaptive_chains;
    while (chain != NULL) {
        fprintf(fp, "%d\t%d\t%d\t%d\t%.3f\t%.3f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
                chain->chain_id, chain->count, chain->count >= 3,
                chain->num_reports_in_chain,
                chain->representative_arm_length, chain->representative_spacer_length,
                chain->base_radius, chain->learned_radius, chain->cap,
                chain->current_radius, chain->scan_margin, chain->recent_step_count,
                chain->center_min, chain->center_max,
                chain->right_start_min, chain->right_end_max, chain->d_expire_max);
        chain = chain->next;
    }
    fclose(fp);
}

static void DWIRF_shared_mmap_attach_if_needed(void);

static int DWIRF_shared_cache_enabled(void) {
    DWIRF_shared_mmap_attach_if_needed();
    return DWIRF_shared_ir_cache_mode != 0;
}

static int DWIRF_shared_cache_filters_enabled(void) {
    DWIRF_shared_mmap_attach_if_needed();
    return DWIRF_shared_ir_cache_mode != 0;
}

static int DWIRF_shared_center_bin_size(void) {
    int radius = 2 * d_range(DWIRF_D);
    return max(1024, radius);
}

static long long DWIRF_shared_center_bin(int center2) {
    int bin_size = DWIRF_shared_center_bin_size();
    if (center2 >= 0) return center2 / bin_size;
    return -(((-center2) + bin_size - 1) / bin_size);
}

static unsigned int DWIRF_shared_center_hash_index(long long bin_id) {
    unsigned long long x = (unsigned long long)bin_id;
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (unsigned int)(x % DWIRF_SHARED_CENTER_HASH_SIZE);
}

static long long DWIRF_shared_mmap_floor_div(long long a, long long b) {
    long long q = a / b;
    long long r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) q--;
    return q;
}

static long long DWIRF_shared_mmap_center_bin(int center2) {
    int bin_size;
    if (DWIRF_shared_mmap_header_ptr != NULL) bin_size = (int)DWIRF_shared_mmap_header_ptr->center_bin_size;
    else bin_size = DWIRF_shared_ir_cache_mmap_center_bin_size;
    if (bin_size < 128) bin_size = 128;
    return DWIRF_shared_mmap_floor_div((long long)center2, (long long)bin_size);
}

static unsigned int DWIRF_shared_mmap_bucket_index(long long bin_id) {
    unsigned long long x = (unsigned long long)bin_id;
    unsigned int hash_size = DWIRF_SHARED_MMAP_DEFAULT_HASH_SIZE;
    if (DWIRF_shared_mmap_header_ptr != NULL && DWIRF_shared_mmap_header_ptr->hash_size > 0)
        hash_size = DWIRF_shared_mmap_header_ptr->hash_size;
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return (unsigned int)(x % hash_size);
}

static size_t DWIRF_shared_mmap_total_size(uint32_t hash_size, uint32_t capacity) {
    return sizeof(struct DWIRF_shared_mmap_header) +
        ((size_t)hash_size * sizeof(int32_t)) +
        ((size_t)capacity * sizeof(struct DWIRF_shared_mmap_record));
}

static int DWIRF_shared_mmap_enabled(void) {
    return DWIRF_shared_mmap_header_ptr != NULL &&
        DWIRF_shared_mmap_bucket_heads != NULL &&
        DWIRF_shared_mmap_records != NULL;
}

static void DWIRF_shared_mmap_lock(void) {
    double t0;
    if (!DWIRF_shared_mmap_enabled()) return;
    t0 = DWIRF_wall_time();
    while (__sync_lock_test_and_set(&DWIRF_shared_mmap_header_ptr->maintenance_lock, 1)) {
        usleep(50);
    }
    DWIRF_shared_mmap_lock_wait_seconds += DWIRF_wall_time() - t0;
    __sync_synchronize();
}

static void DWIRF_shared_mmap_unlock(void) {
    if (!DWIRF_shared_mmap_enabled()) return;
    __sync_synchronize();
    __sync_lock_release(&DWIRF_shared_mmap_header_ptr->maintenance_lock);
}

static void DWIRF_shared_mmap_atomic_max_i32(volatile int32_t *slot, int32_t value) {
    int32_t old_value;
    if (slot == NULL) return;
    old_value = *slot;
    while (value > old_value) {
        if (__sync_bool_compare_and_swap(slot, old_value, value)) return;
        old_value = *slot;
    }
}

static int DWIRF_shared_mmap_pid_alive(uint32_t pid) {
    if (pid == 0) return 0;
    if (pid == (uint32_t)getpid()) return 1;
    errno = 0;
    if (kill((pid_t)pid, 0) == 0) return 1;
    if (errno == EPERM) return 1;
    return 0;
}

static int DWIRF_shared_mmap_min_active_D_locked(void) {
    int min_d = DWIRF_D;
    int found = 0;
    int i;
    for (i=0; i<DWIRF_SHARED_MMAP_MAX_WORKERS; i++) {
        struct DWIRF_shared_mmap_worker *worker = &DWIRF_shared_mmap_header_ptr->workers[i];
        if (!worker->active) continue;
        if (!DWIRF_shared_mmap_pid_alive(worker->pid)) {
            worker->active = 0;
            worker->pid = 0;
            worker->D_current = 0;
            continue;
        }
        if (!found || worker->D_current < min_d) min_d = worker->D_current;
        found = 1;
    }
    return found ? min_d : DWIRF_D;
}

static void DWIRF_shared_mmap_register_worker_locked(void) {
    uint32_t pid = (uint32_t)getpid();
    int free_slot = -1;
    int i;
    for (i=0; i<DWIRF_SHARED_MMAP_MAX_WORKERS; i++) {
        struct DWIRF_shared_mmap_worker *worker = &DWIRF_shared_mmap_header_ptr->workers[i];
        if (worker->active && worker->pid == pid) {
            worker->D_current = DWIRF_D;
            return;
        }
        if (worker->active && !DWIRF_shared_mmap_pid_alive(worker->pid)) {
            worker->active = 0;
            worker->pid = 0;
            worker->D_current = 0;
        }
        if (!worker->active && free_slot < 0) free_slot = i;
    }
    if (free_slot >= 0) {
        DWIRF_shared_mmap_header_ptr->workers[free_slot].pid = pid;
        DWIRF_shared_mmap_header_ptr->workers[free_slot].D_current = DWIRF_D;
        DWIRF_shared_mmap_header_ptr->workers[free_slot].active = 1;
    }
}

static void DWIRF_shared_mmap_unregister_worker(void) {
    uint32_t pid = (uint32_t)getpid();
    int i;
    if (!DWIRF_shared_mmap_enabled()) return;
    DWIRF_shared_mmap_lock();
    for (i=0; i<DWIRF_SHARED_MMAP_MAX_WORKERS; i++) {
        struct DWIRF_shared_mmap_worker *worker = &DWIRF_shared_mmap_header_ptr->workers[i];
        if (worker->active && worker->pid == pid) {
            worker->active = 0;
            worker->pid = 0;
            worker->D_current = 0;
        }
    }
    DWIRF_shared_mmap_unlock();
}

static void DWIRF_shared_mmap_rebuild_hash_locked(uint32_t n_records) {
    uint32_t i;
    int32_t largest_strict = 0;
    int32_t largest_chain = 0;
    for (i=0; i<DWIRF_shared_mmap_header_ptr->hash_size; i++) DWIRF_shared_mmap_bucket_heads[i] = -1;
    for (i=0; i<n_records; i++) {
        struct DWIRF_shared_mmap_record *rec = &DWIRF_shared_mmap_records[i];
        unsigned int bucket;
        rec->next_by_center = -1;
        if (!rec->ready) continue;
        bucket = DWIRF_shared_mmap_bucket_index(DWIRF_shared_mmap_center_bin(rec->center2));
        rec->next_by_center = DWIRF_shared_mmap_bucket_heads[bucket];
        DWIRF_shared_mmap_bucket_heads[bucket] = (int32_t)i;
        if (rec->strict_radius > largest_strict) largest_strict = rec->strict_radius;
        if (rec->record_type == DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER &&
            rec->chain_radius > largest_chain) largest_chain = rec->chain_radius;
    }
    DWIRF_shared_mmap_header_ptr->largest_strict_radius = largest_strict;
    DWIRF_shared_mmap_header_ptr->largest_chain_radius = largest_chain;
}

static void DWIRF_shared_mmap_evict_expired_locked(void) {
    uint32_t src;
    uint32_t dst = 0;
    uint32_t old_count;
    uint32_t evicted;
    int min_active_D;
    double t0;
    if (!DWIRF_shared_mmap_enabled()) return;
    t0 = DWIRF_wall_time();
    min_active_D = DWIRF_shared_mmap_min_active_D_locked();
    old_count = DWIRF_shared_mmap_header_ptr->records_reserved;
    for (src=0; src<old_count && src<DWIRF_shared_mmap_header_ptr->capacity; src++) {
        struct DWIRF_shared_mmap_record *rec = &DWIRF_shared_mmap_records[src];
        if (!rec->ready) continue;
        if (rec->d_expire < min_active_D) continue;
        if (dst != src) DWIRF_shared_mmap_records[dst] = *rec;
        dst++;
    }
    evicted = (old_count >= dst) ? old_count - dst : 0;
    for (src=dst; src<old_count && src<DWIRF_shared_mmap_header_ptr->capacity; src++) {
        memset(&DWIRF_shared_mmap_records[src], 0, sizeof(struct DWIRF_shared_mmap_record));
        DWIRF_shared_mmap_records[src].next_by_center = -1;
    }
    DWIRF_shared_mmap_rebuild_hash_locked(dst);
    DWIRF_shared_mmap_header_ptr->records_reserved = dst;
    DWIRF_shared_mmap_header_ptr->records_ready = dst;
    DWIRF_shared_mmap_header_ptr->records_evicted_total += evicted;
    DWIRF_shared_mmap_header_ptr->maintenance_epoch++;
    DWIRF_shared_mmap_records_evicted += evicted;
    DWIRF_shared_mmap_records_active_after_evict = dst;
    DWIRF_shared_mmap_eviction_passes++;
    DWIRF_shared_mmap_eviction_seconds += DWIRF_wall_time() - t0;
}

static void DWIRF_shared_mmap_attach_if_needed(void) {
    uint32_t hash_size = DWIRF_SHARED_MMAP_DEFAULT_HASH_SIZE;
    uint32_t capacity;
    size_t total_size;
    int fd;
    int need_init = 0;
    struct stat st;
    char *base;
    uint32_t i;
    if (DWIRF_shared_ir_cache_mode == 0) return;
    if (DWIRF_shared_mmap_enabled()) return;
    if (DWIRF_shared_ir_cache_mmap_path == NULL || DWIRF_shared_ir_cache_mmap_path[0] == 0) return;
    if (DWIRF_shared_ir_cache_mmap_capacity > 4000000000LL) DWIRF_shared_ir_cache_mmap_capacity = 4000000000LL;
    capacity = (uint32_t)DWIRF_shared_ir_cache_mmap_capacity;
    total_size = DWIRF_shared_mmap_total_size(hash_size, capacity);
    fd = open(DWIRF_shared_ir_cache_mmap_path, O_RDWR | O_CREAT, 0666);
    if (fd < 0) {
        fprintf(stderr, "\nDW-IRF warning: cannot open shared IR mmap cache %s: %s\n",
                DWIRF_shared_ir_cache_mmap_path, strerror(errno));
        return;
    }
    if (flock(fd, LOCK_EX) != 0) {
        fprintf(stderr, "\nDW-IRF warning: cannot lock shared IR mmap cache %s: %s\n",
                DWIRF_shared_ir_cache_mmap_path, strerror(errno));
        close(fd);
        return;
    }
    if (fstat(fd, &st) != 0 || st.st_size < (off_t)total_size) {
        if (ftruncate(fd, (off_t)total_size) != 0) {
            fprintf(stderr, "\nDW-IRF warning: cannot size shared IR mmap cache %s: %s\n",
                    DWIRF_shared_ir_cache_mmap_path, strerror(errno));
            flock(fd, LOCK_UN);
            close(fd);
            return;
        }
        need_init = 1;
    }
    base = (char *)mmap(NULL, total_size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (base == MAP_FAILED) {
        fprintf(stderr, "\nDW-IRF warning: cannot mmap shared IR cache %s: %s\n",
                DWIRF_shared_ir_cache_mmap_path, strerror(errno));
        flock(fd, LOCK_UN);
        close(fd);
        return;
    }
    DWIRF_shared_mmap_header_ptr = (struct DWIRF_shared_mmap_header *)base;
    DWIRF_shared_mmap_bucket_heads = (volatile int32_t *)(base + sizeof(struct DWIRF_shared_mmap_header));
    DWIRF_shared_mmap_records = (struct DWIRF_shared_mmap_record *)
        (base + sizeof(struct DWIRF_shared_mmap_header) + ((size_t)hash_size * sizeof(int32_t)));
    if (!need_init &&
        (DWIRF_shared_mmap_header_ptr->magic != DWIRF_SHARED_MMAP_MAGIC ||
         DWIRF_shared_mmap_header_ptr->version != DWIRF_SHARED_MMAP_VERSION ||
         DWIRF_shared_mmap_header_ptr->capacity != capacity ||
         DWIRF_shared_mmap_header_ptr->hash_size != hash_size)) {
        need_init = 1;
    }
    if (need_init) {
        memset(base, 0, total_size);
        DWIRF_shared_mmap_header_ptr->magic = DWIRF_SHARED_MMAP_MAGIC;
        DWIRF_shared_mmap_header_ptr->version = DWIRF_SHARED_MMAP_VERSION;
        DWIRF_shared_mmap_header_ptr->header_size = (uint32_t)sizeof(struct DWIRF_shared_mmap_header);
        DWIRF_shared_mmap_header_ptr->hash_size = hash_size;
        DWIRF_shared_mmap_header_ptr->center_bin_size = (uint32_t)DWIRF_shared_ir_cache_mmap_center_bin_size;
        DWIRF_shared_mmap_header_ptr->capacity = capacity;
        DWIRF_shared_mmap_header_ptr->largest_strict_radius = 0;
        DWIRF_shared_mmap_header_ptr->largest_chain_radius = 0;
        for (i=0; i<hash_size; i++) DWIRF_shared_mmap_bucket_heads[i] = -1;
        msync(base, sizeof(struct DWIRF_shared_mmap_header) + ((size_t)hash_size * sizeof(int32_t)), MS_SYNC);
    }
    __sync_synchronize();
    flock(fd, LOCK_UN);
    DWIRF_shared_mmap_fd = fd;
    DWIRF_shared_mmap_base = base;
    DWIRF_shared_mmap_size = total_size;
    DWIRF_shared_mmap_attached = 1;
    DWIRF_shared_mmap_lock();
    DWIRF_shared_mmap_register_worker_locked();
    DWIRF_shared_mmap_evict_expired_locked();
    DWIRF_shared_mmap_unlock();
}

static int DWIRF_shared_mmap_publish(int record_type,
                                     int center2,
                                     int left_start, int left_end,
                                     int right_start, int right_end,
                                     int arm_length, int spacer_length,
                                     long long local_record_id,
                                     long long chain_id,
                                     int chain_count,
                                     int chain_radius,
                                     int scan_margin) {
    uint32_t idx;
    uint32_t capacity;
    unsigned int bucket;
    int32_t old_head;
    struct DWIRF_shared_mmap_record *rec;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    DWIRF_shared_mmap_publish_attempts++;
    DWIRF_shared_mmap_lock();
    capacity = DWIRF_shared_mmap_header_ptr->capacity;
    idx = __sync_fetch_and_add(&DWIRF_shared_mmap_header_ptr->records_reserved, 1);
    if (idx >= capacity) {
        __sync_fetch_and_add(&DWIRF_shared_mmap_header_ptr->overflow_count, 1);
        DWIRF_shared_mmap_publish_overflow++;
        DWIRF_shared_mmap_unlock();
        return 0;
    }
    rec = &DWIRF_shared_mmap_records[idx];
    rec->ready = 0;
    rec->record_type = (uint32_t)record_type;
    rec->writer_pid = (uint32_t)getpid();
    rec->record_id = local_record_id;
    rec->chain_id = chain_id;
    rec->D_found = DWIRF_D;
    rec->center2 = center2;
    rec->left_start = left_start;
    rec->left_end = left_end;
    rec->right_start = right_start;
    rec->right_end = right_end;
    rec->arm_length = arm_length;
    rec->spacer_length = spacer_length;
    rec->strict_radius = 2 * d_range(right_end - right_start + 1);
    rec->d_expire = spacer_length + 2 * arm_length + max(5000, 2 * DWIRF_W);
    rec->chain_count = chain_count;
    rec->chain_radius = chain_radius;
    rec->scan_margin = scan_margin;
    rec->next_by_center = -1;
    __sync_synchronize();
    rec->ready = 1;
    __sync_synchronize();
    bucket = DWIRF_shared_mmap_bucket_index(DWIRF_shared_mmap_center_bin(center2));
    do {
        old_head = DWIRF_shared_mmap_bucket_heads[bucket];
        rec->next_by_center = old_head;
        __sync_synchronize();
    } while (!__sync_bool_compare_and_swap(&DWIRF_shared_mmap_bucket_heads[bucket], old_head, (int32_t)idx));
    __sync_fetch_and_add(&DWIRF_shared_mmap_header_ptr->records_ready, 1);
    DWIRF_shared_mmap_atomic_max_i32(&DWIRF_shared_mmap_header_ptr->largest_strict_radius, rec->strict_radius);
    if (record_type == DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER)
        DWIRF_shared_mmap_atomic_max_i32(&DWIRF_shared_mmap_header_ptr->largest_chain_radius, chain_radius);
    DWIRF_shared_mmap_publish_success++;
    DWIRF_shared_mmap_unlock();
    return 1;
}

static void DWIRF_shared_add_level1_to_center_hash(struct DWIRF_shared_ir *ir) {
    unsigned int bucket;
    if (ir == NULL) return;
    bucket = DWIRF_shared_center_hash_index(DWIRF_shared_center_bin(ir->center2));
    ir->level1_center_next = DWIRF_shared_level1_center_hash[bucket];
    DWIRF_shared_level1_center_hash[bucket] = ir;
}

static void DWIRF_shared_add_chain_member_to_center_hash(struct DWIRF_shared_ir *ir) {
    unsigned int bucket;
    if (ir == NULL) return;
    bucket = DWIRF_shared_center_hash_index(DWIRF_shared_center_bin(ir->center2));
    ir->chain_center_next = DWIRF_shared_chain_center_hash[bucket];
    DWIRF_shared_chain_center_hash[bucket] = ir;
}

static int DWIRF_shared_chain_union_bin_count(void) {
    int bins = (Length / DWIRF_SHARED_CHAIN_UNION_BIN_SIZE) + 3;
    if (bins < 16) bins = 16;
    return bins;
}

static unsigned short *DWIRF_shared_chain_union_alloc(int bins) {
    return (unsigned short *)scalloc(bins, sizeof(unsigned short));
}

static void DWIRF_shared_chain_union_alloc_if_needed(struct DWIRF_shared_chain *chain) {
    int bins;
    if (chain == NULL) return;
    if (chain->union_bin_count > 0) return;
    bins = DWIRF_shared_chain_union_bin_count();
    chain->union_bin_count = bins;
    chain->left_union_e0 = DWIRF_shared_chain_union_alloc(bins);
    chain->right_union_e0 = DWIRF_shared_chain_union_alloc(bins);
    chain->left_union_e5 = DWIRF_shared_chain_union_alloc(bins);
    chain->right_union_e5 = DWIRF_shared_chain_union_alloc(bins);
    chain->left_union_e10 = DWIRF_shared_chain_union_alloc(bins);
    chain->right_union_e10 = DWIRF_shared_chain_union_alloc(bins);
}

static void DWIRF_shared_chain_union_increment_range(unsigned short *bins, int bin_count,
                                                     int start, int end) {
    int b0;
    int b1;
    int b;
    if (bins == NULL || bin_count <= 0) return;
    if (end < start) return;
    if (end < 1 || start > Length) return;
    if (start < 1) start = 1;
    if (end > Length) end = Length;
    b0 = start / DWIRF_SHARED_CHAIN_UNION_BIN_SIZE;
    b1 = end / DWIRF_SHARED_CHAIN_UNION_BIN_SIZE;
    if (b0 < 0) b0 = 0;
    if (b1 >= bin_count) b1 = bin_count - 1;
    for (b = b0; b <= b1; b++) {
        if (bins[b] < 65535) bins[b]++;
    }
}

static int DWIRF_shared_chain_union_count_at(unsigned short *bins, int bin_count, int pos) {
    int b;
    if (bins == NULL || bin_count <= 0) return 0;
    if (pos < 1 || pos > Length) return 0;
    b = pos / DWIRF_SHARED_CHAIN_UNION_BIN_SIZE;
    if (b < 0 || b >= bin_count) return 0;
    return bins[b];
}

static void DWIRF_shared_chain_union_add_member(struct DWIRF_shared_chain *chain,
                                                struct DWIRF_shared_ir *ir) {
    if (chain == NULL || ir == NULL) return;
    DWIRF_shared_chain_union_alloc_if_needed(chain);
    DWIRF_shared_chain_union_increment_range(chain->left_union_e0, chain->union_bin_count,
                                             ir->left_start, ir->left_end);
    DWIRF_shared_chain_union_increment_range(chain->right_union_e0, chain->union_bin_count,
                                             ir->right_start, ir->right_end);
    DWIRF_shared_chain_union_increment_range(chain->left_union_e5, chain->union_bin_count,
                                             ir->left_start + 5000, ir->left_end - 5000);
    DWIRF_shared_chain_union_increment_range(chain->right_union_e5, chain->union_bin_count,
                                             ir->right_start + 5000, ir->right_end - 5000);
    DWIRF_shared_chain_union_increment_range(chain->left_union_e10, chain->union_bin_count,
                                             ir->left_start + 10000, ir->left_end - 10000);
    DWIRF_shared_chain_union_increment_range(chain->right_union_e10, chain->union_bin_count,
                                             ir->right_start + 10000, ir->right_end - 10000);
}

static void DWIRF_shared_chain_span_add_member(struct DWIRF_shared_chain *chain,
                                               struct DWIRF_shared_ir *ir) {
    if (chain == NULL || ir == NULL) return;
    if (chain->count <= 0) {
        chain->left_min = ir->left_start;
        chain->left_max = ir->left_end;
        chain->right_min = ir->right_start;
        chain->right_max = ir->right_end;
        return;
    }
    if (ir->left_start < chain->left_min) chain->left_min = ir->left_start;
    if (ir->left_end > chain->left_max) chain->left_max = ir->left_end;
    if (ir->right_start < chain->right_min) chain->right_min = ir->right_start;
    if (ir->right_end > chain->right_max) chain->right_max = ir->right_end;
}

static int DWIRF_shared_chain_span_margin(struct DWIRF_shared_chain *chain) {
    long long margin;
    if (chain == NULL || chain->count < 3) return 0;
    margin = (long long)DWIRF_shared_chain_span_margin_base +
        (long long)max(0, chain->count - 3) * (long long)DWIRF_shared_chain_span_margin_step;
    if (margin > DWIRF_shared_chain_span_margin_max) margin = DWIRF_shared_chain_span_margin_max;
    if (margin < 0) margin = 0;
    return (int)margin;
}

static int DWIRF_shared_chain_span_hit(struct DWIRF_shared_chain *chain,
                                       int center2, int scan_i,
                                       int *margin_out) {
    int margin;
    int left_point;
    if (chain == NULL || chain->count < 3) return 0;
    margin = DWIRF_shared_chain_span_margin(chain);
    left_point = center2 - scan_i;
    if (margin_out != NULL) *margin_out = margin;
    return left_point >= chain->left_min - margin &&
        left_point <= chain->left_max + margin &&
        scan_i >= chain->right_min - margin &&
        scan_i <= chain->right_max + margin;
}

static void DWIRF_shared_chain_union_add_counts(unsigned short *dst, unsigned short *src, int n) {
    int i;
    unsigned int v;
    if (dst == NULL || src == NULL || n <= 0) return;
    for (i = 0; i < n; i++) {
        v = (unsigned int)dst[i] + (unsigned int)src[i];
        dst[i] = (v > 65535U) ? 65535U : (unsigned short)v;
    }
}

static void DWIRF_shared_chain_union_merge_counts(struct DWIRF_shared_chain *dst,
                                                  struct DWIRF_shared_chain *src) {
    int n;
    if (dst == NULL || src == NULL) return;
    DWIRF_shared_chain_union_alloc_if_needed(dst);
    DWIRF_shared_chain_union_alloc_if_needed(src);
    n = min(dst->union_bin_count, src->union_bin_count);
    DWIRF_shared_chain_union_add_counts(dst->left_union_e0, src->left_union_e0, n);
    DWIRF_shared_chain_union_add_counts(dst->right_union_e0, src->right_union_e0, n);
    DWIRF_shared_chain_union_add_counts(dst->left_union_e5, src->left_union_e5, n);
    DWIRF_shared_chain_union_add_counts(dst->right_union_e5, src->right_union_e5, n);
    DWIRF_shared_chain_union_add_counts(dst->left_union_e10, src->left_union_e10, n);
    DWIRF_shared_chain_union_add_counts(dst->right_union_e10, src->right_union_e10, n);
}

static void DWIRF_shared_chain_union_policy(struct DWIRF_shared_chain *chain,
                                            int *erosion_out, int *support_out) {
    long long effective_support;
    int erosion = 10000;
    int support = 3;
    if (chain != NULL) {
        effective_support = (long long)chain->count + chain->union_skip_count;
        if (effective_support >= 2000) {
            erosion = 0;
            support = 1;
        } else if (effective_support >= 100) {
            erosion = 5000;
            support = 2;
        }
    }
    if (erosion_out != NULL) *erosion_out = erosion;
    if (support_out != NULL) *support_out = support;
}

static int DWIRF_shared_chain_union_counts(struct DWIRF_shared_chain *chain,
                                           int center2, int scan_i,
                                           int *erosion_out, int *support_out,
                                           int *left_support_out, int *right_support_out,
                                           int *left_raw_support_out, int *right_raw_support_out) {
    int erosion;
    int support;
    int left_scan_i;
    int left_support = 0;
    int right_support = 0;
    int left_raw_support = 0;
    int right_raw_support = 0;
    unsigned short *left_bins;
    unsigned short *right_bins;
    if (chain == NULL) return 0;
    if (chain->count < 3) return 0;
    DWIRF_shared_chain_union_alloc_if_needed(chain);
    DWIRF_shared_chain_union_policy(chain, &erosion, &support);
    left_scan_i = center2 - scan_i;
    if (erosion == 0) {
        left_bins = chain->left_union_e0;
        right_bins = chain->right_union_e0;
    } else if (erosion == 5000) {
        left_bins = chain->left_union_e5;
        right_bins = chain->right_union_e5;
    } else {
        left_bins = chain->left_union_e10;
        right_bins = chain->right_union_e10;
    }
    left_support = DWIRF_shared_chain_union_count_at(left_bins, chain->union_bin_count, left_scan_i);
    right_support = DWIRF_shared_chain_union_count_at(right_bins, chain->union_bin_count, scan_i);
    left_raw_support = DWIRF_shared_chain_union_count_at(chain->left_union_e0, chain->union_bin_count, left_scan_i);
    right_raw_support = DWIRF_shared_chain_union_count_at(chain->right_union_e0, chain->union_bin_count, scan_i);
    if (erosion_out != NULL) *erosion_out = erosion;
    if (support_out != NULL) *support_out = support;
    if (left_support_out != NULL) *left_support_out = left_support;
    if (right_support_out != NULL) *right_support_out = right_support;
    if (left_raw_support_out != NULL) *left_raw_support_out = left_raw_support;
    if (right_raw_support_out != NULL) *right_raw_support_out = right_raw_support;
    return 1;
}

static int DWIRF_intervals_overlap_positive(int a_start, int a_end, int b_start, int b_end) {
    return a_start <= b_end && b_start <= a_end;
}

static int DWIRF_chain_side_score(struct DWIRF_shared_chain *chain, int side) {
    if (chain == NULL) return 0;
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) return chain->left_missing_failure_score;
    if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) return chain->right_missing_failure_score;
    return 0;
}

static void DWIRF_chain_side_set_score(struct DWIRF_shared_chain *chain, int side, int score) {
    if (chain == NULL) return;
    if (score < 0) score = 0;
    if (score > DWIRF_chain_side_failure_max_score) score = DWIRF_chain_side_failure_max_score;
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) chain->left_missing_failure_score = score;
    else if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) chain->right_missing_failure_score = score;
}

static int DWIRF_chain_side_last_probe_scan(struct DWIRF_shared_chain *chain, int side) {
    if (chain == NULL) return 0;
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) return chain->left_missing_last_probe_scan_i;
    if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) return chain->right_missing_last_probe_scan_i;
    return 0;
}

static void DWIRF_chain_side_set_last_probe_scan(struct DWIRF_shared_chain *chain,
                                                 int side, int scan_i) {
    if (chain == NULL) return;
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) chain->left_missing_last_probe_scan_i = scan_i;
    else if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) chain->right_missing_last_probe_scan_i = scan_i;
}

static int DWIRF_chain_side_probe_spacing(struct DWIRF_shared_chain *chain, int side) {
    int score;
    int extra_score;
    long long span;
    long long spacing;
    if (DWIRF_chain_side_probe_max_bp <= DWIRF_chain_side_probe_min_bp)
        return DWIRF_chain_side_probe_min_bp;
    score = DWIRF_chain_side_score(chain, side);
    extra_score = score - DWIRF_chain_side_failure_activate_count;
    if (extra_score < 0) extra_score = 0;
    if (extra_score > DWIRF_chain_side_failure_activate_count)
        extra_score = DWIRF_chain_side_failure_activate_count;
    span = (long long)DWIRF_chain_side_probe_max_bp - (long long)DWIRF_chain_side_probe_min_bp;
    spacing = (long long)DWIRF_chain_side_probe_min_bp +
        (span * (long long)extra_score) / (long long)DWIRF_chain_side_failure_activate_count;
    if (spacing < 0) spacing = 0;
    if (spacing > INT_MAX) spacing = INT_MAX;
    return (int)spacing;
}

static void DWIRF_chain_side_frontier_alloc_if_needed(struct DWIRF_shared_chain *chain) {
    int bins;
    if (chain == NULL || chain->frontier_probe_bin_count > 0) return;
    bins = (Length / DWIRF_chain_side_frontier_bin_bp) + 3;
    if (bins < 16) bins = 16;
    chain->frontier_probe_bin_count = bins;
    chain->left_missing_frontier_probe_counts =
        (unsigned short *)scalloc(bins, sizeof(unsigned short));
    chain->right_missing_frontier_probe_counts =
        (unsigned short *)scalloc(bins, sizeof(unsigned short));
}

static unsigned short *DWIRF_chain_side_frontier_counts(struct DWIRF_shared_chain *chain,
                                                         int side) {
    if (chain == NULL) return NULL;
    DWIRF_chain_side_frontier_alloc_if_needed(chain);
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING)
        return chain->left_missing_frontier_probe_counts;
    if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING)
        return chain->right_missing_frontier_probe_counts;
    return NULL;
}

static int DWIRF_chain_side_frontier_bin(struct DWIRF_shared_chain *chain, int pos) {
    int bin;
    if (chain == NULL) return -1;
    DWIRF_chain_side_frontier_alloc_if_needed(chain);
    if (pos < 1) pos = 1;
    if (pos > Length) pos = Length;
    bin = pos / DWIRF_chain_side_frontier_bin_bp;
    if (bin < 0) bin = 0;
    if (bin >= chain->frontier_probe_bin_count)
        bin = chain->frontier_probe_bin_count - 1;
    return bin;
}

static int DWIRF_chain_side_missing_point(int side, int center2, int scan_i) {
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) return center2 - scan_i;
    if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) return scan_i;
    return -1;
}

static void DWIRF_chain_side_throttle_note_state(struct DWIRF_shared_chain *chain,
                                                 int side, int scan_i, int frontier_bin,
                                                 int active_probe) {
    DWIRF_last_chain_side_throttle_state.active = 1;
    DWIRF_last_chain_side_throttle_state.chain = chain;
    DWIRF_last_chain_side_throttle_state.side = side;
    DWIRF_last_chain_side_throttle_state.scan_i = scan_i;
    DWIRF_last_chain_side_throttle_state.frontier_bin = frontier_bin;
    DWIRF_last_chain_side_throttle_state.active_probe = active_probe;
}

static int DWIRF_chain_side_output_extends_chain(struct DWIRF_shared_chain *chain, int side,
                                                 int left_start, int left_end,
                                                 int right_start, int right_end,
                                                 int arm_length) {
    int extension = 0;
    if (chain == NULL) return 0;
    if (arm_length < DWIRF_chain_side_extension_min_arm) return 0;
    if (side == DWIRF_CHAIN_SIDE_LEFT_MISSING) {
        if (!DWIRF_intervals_overlap_positive(right_start, right_end,
                                              chain->right_min, chain->right_max))
            return 0;
        if (left_start < chain->left_min) extension = max(extension, chain->left_min - left_start);
        if (left_end > chain->left_max) extension = max(extension, left_end - chain->left_max);
    } else if (side == DWIRF_CHAIN_SIDE_RIGHT_MISSING) {
        if (!DWIRF_intervals_overlap_positive(left_start, left_end,
                                              chain->left_min, chain->left_max))
            return 0;
        if (right_start < chain->right_min) extension = max(extension, chain->right_min - right_start);
        if (right_end > chain->right_max) extension = max(extension, right_end - chain->right_max);
    } else {
        return 0;
    }
    return extension >= DWIRF_chain_side_extension_min_bp;
}

static void DWIRF_chain_side_throttle_note_failure(void) {
    struct DWIRF_shared_chain *chain = DWIRF_last_chain_side_throttle_state.chain;
    int side = DWIRF_last_chain_side_throttle_state.side;
    int score;
    if (!DWIRF_last_chain_side_throttle_state.active || chain == NULL) return;
    score = DWIRF_chain_side_score(chain, side);
    if (score < DWIRF_chain_side_failure_activate_count) {
        score++;
        if (DWIRF_chain_side_probe_mode == DWIRF_CHAIN_SIDE_PROBE_MODE_SCAN &&
            score >= DWIRF_chain_side_failure_activate_count)
            DWIRF_chain_side_set_last_probe_scan(chain, side,
                                                 DWIRF_last_chain_side_throttle_state.scan_i);
    } else if (DWIRF_last_chain_side_throttle_state.active_probe) {
        score += DWIRF_chain_side_probe_failure_weight;
    } else {
        score++;
    }
    DWIRF_chain_side_set_score(chain, side, score);
    DWIRF_chain_side_throttle_failures++;
}

static void DWIRF_chain_side_throttle_note_output(int left_start, int left_end,
                                                  int right_start, int right_end,
                                                  int arm_length) {
    struct DWIRF_shared_chain *chain = DWIRF_last_chain_side_throttle_state.chain;
    int side = DWIRF_last_chain_side_throttle_state.side;
    int score;
    if (!DWIRF_last_chain_side_throttle_state.active || chain == NULL) return;
    if (!DWIRF_chain_side_output_extends_chain(chain, side, left_start, left_end,
                                               right_start, right_end, arm_length))
        return;
    score = DWIRF_chain_side_score(chain, side);
    DWIRF_chain_side_set_score(chain, side, score - DWIRF_chain_side_extension_credit);
    DWIRF_chain_side_throttle_extension_credits++;
}

static int DWIRF_chain_side_throttle_hit(struct DWIRF_shared_chain *chain,
                                         int center2, int scan_i,
                                         int left_raw_support, int right_raw_support,
                                         struct DWIRF_shared_ir **member_out,
                                         int *side_out, int *frontier_bin_start_out) {
    int side;
    int score;
    int missing_point;
    int frontier_bin;
    int last_probe;
    int spacing;
    unsigned short *frontier_counts;
    if (!DWIRF_chain_side_throttle_enabled || chain == NULL) return 0;
    if (left_raw_support > 0 && right_raw_support > 0) return 0;
    if (left_raw_support <= 0 && right_raw_support <= 0) return 0;
    side = (right_raw_support > 0) ? DWIRF_CHAIN_SIDE_LEFT_MISSING : DWIRF_CHAIN_SIDE_RIGHT_MISSING;
    score = DWIRF_chain_side_score(chain, side);
    if (side_out != NULL) *side_out = side;
    if (member_out != NULL) *member_out = chain->members;
    DWIRF_chain_side_throttle_queries++;
    if (score < DWIRF_chain_side_failure_activate_count) {
        DWIRF_chain_side_throttle_note_state(chain, side, scan_i, -1, 0);
        return 0;
    }
    if (DWIRF_chain_side_probe_mode == DWIRF_CHAIN_SIDE_PROBE_MODE_SCAN) {
        spacing = DWIRF_chain_side_probe_spacing(chain, side);
        if (frontier_bin_start_out != NULL) *frontier_bin_start_out = spacing;
        last_probe = DWIRF_chain_side_last_probe_scan(chain, side);
        if (last_probe <= 0 || scan_i - last_probe >= spacing) {
            DWIRF_chain_side_set_last_probe_scan(chain, side, scan_i);
            DWIRF_chain_side_throttle_probe_runs++;
            DWIRF_chain_side_throttle_note_state(chain, side, scan_i, -1, 1);
            return 0;
        }
        return 1;
    }
    missing_point = DWIRF_chain_side_missing_point(side, center2, scan_i);
    frontier_bin = DWIRF_chain_side_frontier_bin(chain, missing_point);
    frontier_counts = DWIRF_chain_side_frontier_counts(chain, side);
    if (frontier_bin_start_out != NULL)
        *frontier_bin_start_out = frontier_bin * DWIRF_chain_side_frontier_bin_bp;
    if (frontier_counts != NULL && frontier_bin >= 0 &&
        frontier_counts[frontier_bin] < DWIRF_chain_side_frontier_probes_per_bin) {
        frontier_counts[frontier_bin]++;
        DWIRF_chain_side_throttle_probe_runs++;
        DWIRF_chain_side_throttle_note_state(chain, side, scan_i, frontier_bin, 1);
        return 0;
    }
    return 1;
}

static void DWIRF_chain_side_frontier_merge(struct DWIRF_shared_chain *dst,
                                             struct DWIRF_shared_chain *src) {
    int i;
    int n;
    unsigned int value;
    if (dst == NULL || src == NULL || dst == src) return;
    DWIRF_chain_side_set_score(dst, DWIRF_CHAIN_SIDE_LEFT_MISSING,
        DWIRF_chain_side_score(dst, DWIRF_CHAIN_SIDE_LEFT_MISSING) +
        DWIRF_chain_side_score(src, DWIRF_CHAIN_SIDE_LEFT_MISSING));
    DWIRF_chain_side_set_score(dst, DWIRF_CHAIN_SIDE_RIGHT_MISSING,
        DWIRF_chain_side_score(dst, DWIRF_CHAIN_SIDE_RIGHT_MISSING) +
        DWIRF_chain_side_score(src, DWIRF_CHAIN_SIDE_RIGHT_MISSING));
    dst->left_missing_last_probe_scan_i =
        max(dst->left_missing_last_probe_scan_i, src->left_missing_last_probe_scan_i);
    dst->right_missing_last_probe_scan_i =
        max(dst->right_missing_last_probe_scan_i, src->right_missing_last_probe_scan_i);
    if (src->frontier_probe_bin_count <= 0) return;
    DWIRF_chain_side_frontier_alloc_if_needed(dst);
    n = min(dst->frontier_probe_bin_count, src->frontier_probe_bin_count);
    for (i = 0; i < n; i++) {
        value = (unsigned int)dst->left_missing_frontier_probe_counts[i] +
            (unsigned int)src->left_missing_frontier_probe_counts[i];
        dst->left_missing_frontier_probe_counts[i] =
            (value > 65535U) ? 65535U : (unsigned short)value;
        value = (unsigned int)dst->right_missing_frontier_probe_counts[i] +
            (unsigned int)src->right_missing_frontier_probe_counts[i];
        dst->right_missing_frontier_probe_counts[i] =
            (value > 65535U) ? 65535U : (unsigned short)value;
    }
}

static int DWIRF_boundary_failure_bin(int pos) {
    if (pos >= 0) return pos / DWIRF_BOUNDARY_FAILURE_BIN_SIZE;
    return -(((-pos) + DWIRF_BOUNDARY_FAILURE_BIN_SIZE - 1) / DWIRF_BOUNDARY_FAILURE_BIN_SIZE);
}

static unsigned int DWIRF_boundary_failure_hash_index(int D, int right_chain_id,
                                                      int scan_bin, int left_bin) {
    unsigned int x = (unsigned int)D;
    x = x * 1000003U ^ (unsigned int)right_chain_id;
    x = x * 1000033U ^ (unsigned int)scan_bin;
    x = x * 1000037U ^ (unsigned int)left_bin;
    return x % DWIRF_BOUNDARY_FAILURE_HASH_SIZE;
}

static struct DWIRF_boundary_failure_entry *DWIRF_boundary_failure_find(int D,
                                                                        int right_chain_id,
                                                                        int scan_bin,
                                                                        int left_bin) {
    struct DWIRF_boundary_failure_entry *entry;
    unsigned int bucket = DWIRF_boundary_failure_hash_index(D, right_chain_id, scan_bin, left_bin);
    for (entry = DWIRF_boundary_failure_hash[bucket]; entry != NULL; entry = entry->next) {
        if (entry->D == D &&
            entry->right_chain_id == right_chain_id &&
            entry->scan_bin == scan_bin &&
            entry->left_bin == left_bin)
            return entry;
    }
    return NULL;
}

static int DWIRF_boundary_failure_cache_hit(int right_chain_id, int center2, int scan_i) {
    int scan_bin = DWIRF_boundary_failure_bin(scan_i);
    int left_bin = DWIRF_boundary_failure_bin(center2 - scan_i);
    struct DWIRF_boundary_failure_entry *entry =
        DWIRF_boundary_failure_find(DWIRF_D, right_chain_id, scan_bin, left_bin);
    if (entry == NULL) return 0;
    if (scan_i - entry->last_scan_i > DWIRF_boundary_failure_ttl_bp) return 0;
    if (entry->failure_count < DWIRF_boundary_failure_activate_count) return 0;
    if (DWIRF_boundary_failure_probe_every_skips > 0 &&
        entry->skipped_since_probe >= DWIRF_boundary_failure_probe_every_skips) {
        entry->skipped_since_probe = 0;
        entry->probe_count++;
        DWIRF_boundary_failure_cache_probe_runs++;
        return 0;
    }
    entry->skipped_since_probe++;
    entry->skip_count++;
    return 1;
}

static void DWIRF_boundary_failure_cache_note_state(int right_chain_id, int center2,
                                                    int scan_i, int left_support,
                                                    int right_support) {
    DWIRF_last_boundary_failure_state.active = 1;
    DWIRF_last_boundary_failure_state.right_chain_id = right_chain_id;
    DWIRF_last_boundary_failure_state.scan_bin = DWIRF_boundary_failure_bin(scan_i);
    DWIRF_last_boundary_failure_state.left_bin = DWIRF_boundary_failure_bin(center2 - scan_i);
    DWIRF_last_boundary_failure_state.scan_i = scan_i;
    DWIRF_last_boundary_failure_state.left_support = left_support;
    DWIRF_last_boundary_failure_state.right_support = right_support;
}

static void DWIRF_boundary_failure_cache_add_last(void) {
    struct DWIRF_boundary_failure_entry *entry;
    unsigned int bucket;
    if (!DWIRF_last_boundary_failure_state.active) return;
    entry = DWIRF_boundary_failure_find(DWIRF_D,
                                        DWIRF_last_boundary_failure_state.right_chain_id,
                                        DWIRF_last_boundary_failure_state.scan_bin,
                                        DWIRF_last_boundary_failure_state.left_bin);
    if (entry == NULL) {
        entry = (struct DWIRF_boundary_failure_entry *)scalloc(1, sizeof(struct DWIRF_boundary_failure_entry));
        entry->D = DWIRF_D;
        entry->right_chain_id = DWIRF_last_boundary_failure_state.right_chain_id;
        entry->scan_bin = DWIRF_last_boundary_failure_state.scan_bin;
        entry->left_bin = DWIRF_last_boundary_failure_state.left_bin;
        bucket = DWIRF_boundary_failure_hash_index(entry->D, entry->right_chain_id,
                                                   entry->scan_bin, entry->left_bin);
        entry->next = DWIRF_boundary_failure_hash[bucket];
        DWIRF_boundary_failure_hash[bucket] = entry;
        DWIRF_boundary_failure_cache_entries++;
    }
    entry->failure_count++;
    entry->last_scan_i = DWIRF_last_boundary_failure_state.scan_i;
    DWIRF_boundary_failure_cache_evidence_added++;
}

static void DWIRF_boundary_failure_cache_clear_last(void) {
    struct DWIRF_boundary_failure_entry *entry;
    if (!DWIRF_last_boundary_failure_state.active) return;
    entry = DWIRF_boundary_failure_find(DWIRF_D,
                                        DWIRF_last_boundary_failure_state.right_chain_id,
                                        DWIRF_last_boundary_failure_state.scan_bin,
                                        DWIRF_last_boundary_failure_state.left_bin);
    if (entry == NULL) return;
    entry->failure_count = 0;
    entry->skipped_since_probe = 0;
    entry->last_scan_i = DWIRF_last_boundary_failure_state.scan_i;
    DWIRF_boundary_failure_cache_cleared_by_output++;
}

static int DWIRF_shared_ir_matches_report_geometry(struct DWIRF_shared_ir *old_ir,
                                                   int left_start, int left_end,
                                                   int right_start, int right_end,
                                                   int arm_length) {
    int arm_tol;
    double left_overlap;
    double right_overlap;
    if (old_ir == NULL) return 0;
    if (!old_ir->chain_eligible) return 0;
    if (arm_length < 50000 || old_ir->arm_length < 50000) return 0;
    arm_tol = max(5000, (int)(0.05 * (double)old_ir->arm_length));
    if (abs(arm_length - old_ir->arm_length) > arm_tol) return 0;
    if (old_ir->right_end < left_start - 5000000) return 0;
    if (old_ir->left_start > right_end + 5000000) return 0;
    left_overlap = DWIRF_overlap_over_min_len(left_start, left_end, old_ir->left_start, old_ir->left_end);
    right_overlap = DWIRF_overlap_over_min_len(right_start, right_end, old_ir->right_start, old_ir->right_end);
    return max(left_overlap, right_overlap) >= 0.80;
}

static void DWIRF_shared_update_chain_radius(struct DWIRF_shared_chain *chain) {
    int steps[10];
    int n = 0;
    int i;
    int median_step = 0;
    int max_step = 0;
    int learned_radius;
    int cap_a;
    int cap_s;
    int cap;
    int base_radius;
    if (chain == NULL) return;
    base_radius = chain->base_radius;
    for (i=0; i<chain->recent_step_count; i++) {
        steps[n++] = chain->recent_steps[i];
        if (chain->recent_steps[i] > max_step) max_step = chain->recent_steps[i];
    }
    median_step = DWIRF_int_median_small(steps, n);
    learned_radius = max(base_radius, max(max_step, (int)(1.5 * (double)median_step)));
    cap_a = (int)(0.25 * chain->representative_arm_length);
    cap_s = (int)(0.50 * chain->representative_spacer_length + 0.10 * chain->representative_arm_length);
    cap = max(base_radius, min(min(cap_a, cap_s), 250000));
    chain->learned_radius = learned_radius;
    chain->cap = cap;
    chain->current_radius = (chain->count >= 3) ? min(learned_radius, cap) : base_radius;
    chain->scan_margin = (chain->count >= 3) ? min(10000, (int)(0.01 * chain->representative_arm_length)) : 0;
    if (chain->count >= 3 && !chain->active_reported) {
        chain->active_reported = 1;
        DWIRF_shared_chains_active++;
    }
}

static void DWIRF_shared_chain_add_member(struct DWIRF_shared_chain *chain, struct DWIRF_shared_ir *ir, struct DWIRF_shared_ir *parent) {
    int center_step;
    if (chain == NULL || ir == NULL) return;
    if (!ir->chain_eligible) return;
    if (parent != NULL) {
        center_step = abs(ir->center2 - parent->center2);
        chain->recent_steps[chain->recent_step_next] = center_step;
        chain->recent_step_next = (chain->recent_step_next + 1) % 10;
        if (chain->recent_step_count < 10) chain->recent_step_count++;
    }
    DWIRF_shared_chain_span_add_member(chain, ir);
    chain->count++;
    chain->representative_arm_length += ((double)ir->arm_length - chain->representative_arm_length) / (double)chain->count;
    chain->representative_spacer_length += ((double)ir->spacer_length - chain->representative_spacer_length) / (double)chain->count;
    chain->representative_center2 += ((double)ir->center2 - chain->representative_center2) / (double)chain->count;
    if (ir->d_expire > chain->d_expire) chain->d_expire = ir->d_expire;
    ir->active_level1 = 0;
    ir->promoted_to_chain = 1;
    ir->chain_id = chain->chain_id;
    ir->chain = chain;
    ir->chain_next = chain->members;
    chain->members = ir;
    DWIRF_shared_chain_union_add_member(chain, ir);
    DWIRF_shared_add_chain_member_to_center_hash(ir);
    DWIRF_shared_update_chain_radius(chain);
    DWIRF_shared_chains_updated++;
}

static void DWIRF_shared_remove_chain_from_list(struct DWIRF_shared_chain *target) {
    struct DWIRF_shared_chain *prev = NULL;
    struct DWIRF_shared_chain *chain = DWIRF_shared_chains;
    while (chain != NULL) {
        if (chain == target) {
            if (prev == NULL) DWIRF_shared_chains = chain->next;
            else prev->next = chain->next;
            return;
        }
        prev = chain;
        chain = chain->next;
    }
}

static void DWIRF_shared_merge_chain_into(struct DWIRF_shared_chain *dst,
                                          struct DWIRF_shared_chain *src) {
    struct DWIRF_shared_ir *ir;
    struct DWIRF_shared_ir *tail;
    double dst_count;
    double src_count;
    if (dst == NULL || src == NULL || dst == src) return;
    if (src->members == NULL) return;
    dst_count = (double)dst->count;
    src_count = (double)src->count;
    if (dst->count + src->count > 0) {
        dst->representative_arm_length =
            ((dst->representative_arm_length * dst_count) +
             (src->representative_arm_length * src_count)) / (dst_count + src_count);
        dst->representative_spacer_length =
            ((dst->representative_spacer_length * dst_count) +
             (src->representative_spacer_length * src_count)) / (dst_count + src_count);
        dst->representative_center2 =
            ((dst->representative_center2 * dst_count) +
             (src->representative_center2 * src_count)) / (dst_count + src_count);
    }
    if (src->d_expire > dst->d_expire) dst->d_expire = src->d_expire;
    if (src->count > 0) {
        if (dst->count <= 0 || src->left_min < dst->left_min) dst->left_min = src->left_min;
        if (dst->count <= 0 || src->left_max > dst->left_max) dst->left_max = src->left_max;
        if (dst->count <= 0 || src->right_min < dst->right_min) dst->right_min = src->right_min;
        if (dst->count <= 0 || src->right_max > dst->right_max) dst->right_max = src->right_max;
    }
    dst->count += src->count;
    dst->union_skip_count += src->union_skip_count;
    DWIRF_shared_chain_union_merge_counts(dst, src);
    DWIRF_chain_side_frontier_merge(dst, src);
    tail = src->members;
    while (tail->chain_next != NULL) tail = tail->chain_next;
    tail->chain_next = dst->members;
    dst->members = src->members;
    for (ir = src->members; ir != NULL; ir = ir->chain_next) {
        ir->chain = dst;
        ir->chain_id = dst->chain_id;
        ir->active_level1 = 0;
    }
    DWIRF_shared_remove_chain_from_list(src);
    DWIRF_shared_chains_merged++;
    DWIRF_shared_chain_members_merged += src->count;
    DWIRF_shared_update_chain_radius(dst);
}

static struct DWIRF_shared_chain *DWIRF_shared_create_chain_from_level1(struct DWIRF_shared_ir *first) {
    struct DWIRF_shared_chain *chain;
    if (first == NULL) return NULL;
    if (!first->chain_eligible) return NULL;
    chain = (struct DWIRF_shared_chain *)scalloc(1, sizeof(struct DWIRF_shared_chain));
    chain->chain_id = ++DWIRF_shared_next_chain_id;
    chain->count = 0;
    chain->representative_arm_length = first->arm_length;
    chain->representative_spacer_length = first->spacer_length;
    chain->representative_center2 = first->center2;
    chain->base_radius = 2 * d_range(first->arm_length);
    chain->current_radius = chain->base_radius;
    chain->learned_radius = chain->base_radius;
    chain->cap = chain->base_radius;
    chain->d_expire = first->d_expire;
    DWIRF_shared_chain_union_alloc_if_needed(chain);
    chain->next = DWIRF_shared_chains;
    DWIRF_shared_chains = chain;
    DWIRF_shared_chains_created++;
    DWIRF_shared_chain_add_member(chain, first, NULL);
    return chain;
}

static struct DWIRF_shared_ir *DWIRF_shared_alloc_ir(int center2,
                                                     int left_start, int left_end,
                                                     int right_start, int right_end,
                                                     int arm_length, int spacer_length) {
    struct DWIRF_shared_ir *ir;
    ir = (struct DWIRF_shared_ir *)scalloc(1, sizeof(struct DWIRF_shared_ir));
    ir->ir_id = ++DWIRF_shared_next_ir_id;
    ir->D_found = DWIRF_D;
    ir->left_start = left_start;
    ir->left_end = left_end;
    ir->right_start = right_start;
    ir->right_end = right_end;
    ir->center2 = center2;
    ir->arm_length = arm_length;
    ir->spacer_length = spacer_length;
    ir->strict_radius = 2 * d_range(right_end - right_start + 1);
    ir->d_expire = spacer_length + 2 * arm_length + max(5000, 2 * DWIRF_W);
    ir->active_level1 = 1;
    ir->next = DWIRF_shared_irs;
    DWIRF_shared_irs = ir;
    DWIRF_shared_add_level1_to_center_hash(ir);
    if (ir->strict_radius > DWIRF_shared_largest_strict_radius) DWIRF_shared_largest_strict_radius = ir->strict_radius;
    return ir;
}

static void DWIRF_open_shared_skip_tsv_if_needed(void) {
    if (DWIRF_shared_ir_cache_skips_tsv_fp != NULL) return;
    if (DWIRF_shared_ir_cache_skips_tsv_path == NULL) return;
    DWIRF_shared_ir_cache_skips_tsv_fp = fopen(DWIRF_shared_ir_cache_skips_tsv_path, "w");
    if (DWIRF_shared_ir_cache_skips_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open shared IR cache skip TSV: %s\n", DWIRF_shared_ir_cache_skips_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_shared_ir_cache_skips_tsv_fp,
            "D_current\tworker_id\tsnapshot_version\tcandidate_id\tcandidate_center2\tscan_i\tskip_stage\tmatched_ir_id\tmatched_chain_id\tmatched_member_ir_id\tmatched_center2\tmatched_right_start\tmatched_right_end\tdelta\tradius_used\tscan_margin_used\n");
}

static void DWIRF_log_shared_skip(long long candidate_id, int center2, int scan_i,
                                  const char *stage, struct DWIRF_shared_ir *matched,
                                  struct DWIRF_shared_chain *chain, int radius, int scan_margin) {
    int delta_logged;
    if (DWIRF_shared_ir_cache_skips_tsv_path == NULL || matched == NULL) return;
    DWIRF_open_shared_skip_tsv_if_needed();
    if (DWIRF_shared_ir_cache_skips_tsv_fp == NULL) return;
    delta_logged = (radius > 0) ? radius / 2 : d_range(DWIRF_D);
    fprintf(DWIRF_shared_ir_cache_skips_tsv_fp,
            "%d\t0\t%lld\t%lld\t%d\t%d\t%s\t%lld\t%lld\t%lld\t%d\t%d\t%d\t%d\t%d\t%d\n",
            DWIRF_D, DWIRF_shared_cache_snapshot_version, candidate_id, center2, scan_i, stage ? stage : "",
            matched->ir_id, chain ? chain->chain_id : matched->chain_id,
            (chain != NULL) ? matched->ir_id : 0,
            matched->center2, matched->right_start, matched->right_end,
            delta_logged, radius, scan_margin);
}

static void DWIRF_log_shared_mmap_skip(long long candidate_id, int center2, int scan_i,
                                       const char *stage, struct DWIRF_shared_mmap_record *matched,
                                       int radius, int scan_margin) {
    int delta_logged;
    if (DWIRF_shared_ir_cache_skips_tsv_path == NULL || matched == NULL) return;
    DWIRF_open_shared_skip_tsv_if_needed();
    if (DWIRF_shared_ir_cache_skips_tsv_fp == NULL) return;
    delta_logged = (radius > 0) ? radius / 2 : d_range(DWIRF_D);
    fprintf(DWIRF_shared_ir_cache_skips_tsv_fp,
            "%d\t%u\t%lld\t%lld\t%d\t%d\t%s\t%lld\t%lld\t%lld\t%d\t%d\t%d\t%d\t%d\t%d\n",
            DWIRF_D, matched->writer_pid, DWIRF_shared_cache_snapshot_version,
            candidate_id, center2, scan_i, stage ? stage : "",
            matched->record_id, matched->chain_id, matched->record_id,
            matched->center2, matched->right_start, matched->right_end,
            delta_logged, radius, scan_margin);
}

static void DWIRF_open_shared_publications_tsv_if_needed(void) {
    if (DWIRF_shared_ir_cache_publications_tsv_fp != NULL) return;
    if (DWIRF_shared_ir_cache_publications_tsv_path == NULL) return;
    DWIRF_shared_ir_cache_publications_tsv_fp = fopen(DWIRF_shared_ir_cache_publications_tsv_path, "w");
    if (DWIRF_shared_ir_cache_publications_tsv_fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open shared IR cache publications TSV: %s\n", DWIRF_shared_ir_cache_publications_tsv_path);
        exit(2);
    }
    fprintf(DWIRF_shared_ir_cache_publications_tsv_fp,
            "D_current\tworker_id\tevent_type\tir_id\tchain_id\tcenter2\tleft_start\tleft_end\tright_start\tright_end\tarm_length\tspacer\td_expire\tsnapshot_version_after\n");
}

static void DWIRF_log_shared_publication(const char *event_type, struct DWIRF_shared_ir *ir, long long chain_id) {
    if (DWIRF_shared_ir_cache_publications_tsv_path == NULL || ir == NULL) return;
    DWIRF_open_shared_publications_tsv_if_needed();
    if (DWIRF_shared_ir_cache_publications_tsv_fp == NULL) return;
    fprintf(DWIRF_shared_ir_cache_publications_tsv_fp,
            "%d\t0\t%s\t%lld\t%lld\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%lld\n",
            DWIRF_D, event_type ? event_type : "", ir->ir_id, chain_id,
            ir->center2, ir->left_start, ir->left_end, ir->right_start, ir->right_end,
            ir->arm_length, ir->spacer_length, ir->d_expire, DWIRF_shared_cache_snapshot_version);
}

static int DWIRF_shared_mmap_strict_match_one(struct DWIRF_shared_mmap_record *rec,
                                              int center2, int scan_i) {
    int left_scan_i;
    if (rec == NULL) return 0;
    if (!rec->ready) return 0;
    if (rec->d_expire < DWIRF_D) return 0;
    if (rec->record_type != DWIRF_SHARED_MMAP_RECORD_STRICT &&
        rec->record_type != DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER) return 0;
    if (DWIRF_duplicate_criteria_mode == 1) {
        left_scan_i = center2 - scan_i;
        if (left_scan_i < rec->left_start || left_scan_i > rec->left_end) return 0;
        if (scan_i < rec->right_start || scan_i > rec->right_end) return 0;
        return 1;
    }
    if (abs(center2 - rec->center2) > rec->strict_radius) return 0;
    if (scan_i < rec->right_start || scan_i > rec->right_end) return 0;
    return 1;
}

static int DWIRF_shared_mmap_exact_match_one(struct DWIRF_shared_mmap_record *rec,
                                             int center2,
                                             int right_start,
                                             int right_end) {
    if (rec == NULL) return 0;
    if (!rec->ready) return 0;
    if (rec->d_expire < DWIRF_D) return 0;
    if (rec->record_type != DWIRF_SHARED_MMAP_RECORD_STRICT &&
        rec->record_type != DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER) return 0;
    if (abs(center2 - rec->center2) > rec->strict_radius) return 0;
    if (!DWIRF_post_alignout_containment_suppression) {
        return rec->right_start == right_start && rec->right_end == right_end;
    }
    return rec->right_start <= right_start && rec->right_end >= right_end;
}

static int DWIRF_shared_mmap_chain_match_one(struct DWIRF_shared_mmap_record *rec,
                                             int center2, int scan_i) {
    if (rec == NULL) return 0;
    if (!rec->ready) return 0;
    if (rec->record_type != DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER) return 0;
    if (rec->d_expire < DWIRF_D) return 0;
    if (rec->chain_count < 3) return 0;
    if (scan_i < rec->right_start - rec->scan_margin) return 0;
    if (scan_i > rec->right_end + rec->scan_margin) return 0;
    if (abs(center2 - rec->center2) > rec->chain_radius) return 0;
    return 1;
}

static int DWIRF_shared_mmap_scan_center_bins(int center2, int radius,
                                              int scan_i,
                                              int right_start,
                                              int right_end,
                                              int query_type,
                                              struct DWIRF_shared_mmap_record *matched_out) {
    long long bin_lo;
    long long bin_hi;
    long long bin_id;
    uint32_t capacity;
    int found = 0;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    if (radius < 0) radius = 0;
    DWIRF_shared_mmap_lock();
    capacity = DWIRF_shared_mmap_header_ptr->capacity;
    bin_lo = DWIRF_shared_mmap_center_bin(center2 - radius);
    bin_hi = DWIRF_shared_mmap_center_bin(center2 + radius);
    for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
        unsigned int bucket = DWIRF_shared_mmap_bucket_index(bin_id);
        int32_t idx = DWIRF_shared_mmap_bucket_heads[bucket];
        while (idx >= 0 && (uint32_t)idx < capacity) {
            struct DWIRF_shared_mmap_record *rec = &DWIRF_shared_mmap_records[idx];
            DWIRF_shared_mmap_records_seen++;
            if (query_type == 1) {
                DWIRF_shared_mmap_strict_comparisons++;
                if (DWIRF_shared_mmap_strict_match_one(rec, center2, scan_i)) {
                    if (matched_out != NULL) *matched_out = *rec;
                    found = 1;
                    goto done;
                }
            } else if (query_type == 2) {
                if (DWIRF_shared_mmap_exact_match_one(rec, center2, right_start, right_end)) {
                    if (matched_out != NULL) *matched_out = *rec;
                    found = 1;
                    goto done;
                }
            } else if (query_type == 3) {
                DWIRF_shared_mmap_chain_comparisons++;
                if (DWIRF_shared_mmap_chain_match_one(rec, center2, scan_i)) {
                    if (matched_out != NULL) *matched_out = *rec;
                    found = 1;
                    goto done;
                }
            }
            idx = rec->next_by_center;
        }
    }
done:
    DWIRF_shared_mmap_unlock();
    return found;
}

static int DWIRF_shared_mmap_strict_contained_scan_all(int center2, int scan_i,
                                                       struct DWIRF_shared_mmap_record *matched_out) {
    uint32_t capacity;
    uint32_t idx;
    int found = 0;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    DWIRF_shared_mmap_lock();
    capacity = DWIRF_shared_mmap_header_ptr->capacity;
    for (idx = 0; idx < capacity; idx++) {
        struct DWIRF_shared_mmap_record *rec = &DWIRF_shared_mmap_records[idx];
        if (!rec->ready) continue;
        DWIRF_shared_mmap_records_seen++;
        DWIRF_shared_mmap_strict_comparisons++;
        if (DWIRF_shared_mmap_strict_match_one(rec, center2, scan_i)) {
            if (matched_out != NULL) *matched_out = *rec;
            found = 1;
            break;
        }
    }
    DWIRF_shared_mmap_unlock();
    return found;
}

static int DWIRF_shared_mmap_strict_prealign_hit(int center2, int scan_i) {
    struct DWIRF_shared_mmap_record matched;
    int radius;
    long long candidate_id;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    DWIRF_shared_mmap_strict_queries++;
    radius = max(2 * d_range(DWIRF_D), (int)DWIRF_shared_mmap_header_ptr->largest_strict_radius);
    memset(&matched, 0, sizeof(matched));
    if (DWIRF_duplicate_criteria_mode == 1) {
        if (!DWIRF_shared_mmap_strict_contained_scan_all(center2, scan_i, &matched)) return 0;
    } else if (!DWIRF_shared_mmap_scan_center_bins(center2, radius, scan_i, 0, 0, 1, &matched)) return 0;
    candidate_id = ++DWIRF_alignin_candidate_id;
    DWIRF_prealign_skip_shared_mmap_strict++;
    DWIRF_log_shared_mmap_skip(candidate_id, center2, scan_i, "mmap_strict",
                               &matched, matched.strict_radius ? matched.strict_radius : radius, 0);
    DWIRF_stage_sample(DWIRF_STAGE_MMAP_STRICT_SKIP, scan_i, center2,
                       matched.record_id, matched.chain_id, matched.center2,
                       matched.right_start, matched.right_end,
                       matched.strict_radius ? matched.strict_radius : radius, 0, 0,
                       -1, -1, matched.left_start, matched.left_end,
                       matched.right_start, matched.right_end,
                       matched.arm_length, matched.arm_length, matched.spacer_length,
                       0, 0, 0);
    return 1;
}

static int DWIRF_shared_mmap_chain_prealign_hit(int center2, int scan_i) {
    struct DWIRF_shared_mmap_record matched;
    int radius;
    long long candidate_id;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    DWIRF_shared_mmap_chain_queries++;
    radius = (int)DWIRF_shared_mmap_header_ptr->largest_chain_radius;
    if (radius <= 0) return 0;
    memset(&matched, 0, sizeof(matched));
    if (!DWIRF_shared_mmap_scan_center_bins(center2, radius, scan_i, 0, 0, 3, &matched)) return 0;
    candidate_id = ++DWIRF_alignin_candidate_id;
    DWIRF_prealign_skip_shared_mmap_chain++;
    DWIRF_log_shared_mmap_skip(candidate_id, center2, scan_i, "mmap_chain",
                               &matched, matched.chain_radius ? matched.chain_radius : radius,
                               matched.scan_margin);
    DWIRF_stage_sample(DWIRF_STAGE_MMAP_CHAIN_SKIP, scan_i, center2,
                       matched.record_id, matched.chain_id, matched.center2,
                       matched.right_start, matched.right_end,
                       matched.strict_radius, matched.chain_radius ? matched.chain_radius : radius,
                       matched.scan_margin, -1, -1, matched.left_start, matched.left_end,
                       matched.right_start, matched.right_end,
                       matched.arm_length, matched.arm_length, matched.spacer_length,
                       0, 0, 0);
    return 1;
}

static int DWIRF_shared_mmap_exact_publication_hit(int center2,
                                                  int right_start,
                                                  int right_end) {
    int radius;
    if (!DWIRF_shared_mmap_enabled()) return 0;
    radius = max(2 * d_range(DWIRF_D), (int)DWIRF_shared_mmap_header_ptr->largest_strict_radius);
    return DWIRF_shared_mmap_scan_center_bins(center2, radius, 0, right_start, right_end, 2, NULL);
}

static int DWIRF_shared_strict_match_one(struct DWIRF_shared_ir *ir, int center2, int scan_i, int radius) {
    int left_scan_i;
    if (ir == NULL) return 0;
    if (ir->d_expire < DWIRF_D) return 0;
    if (DWIRF_duplicate_criteria_mode == 1) {
        left_scan_i = center2 - scan_i;
        if (left_scan_i < ir->left_start || left_scan_i > ir->left_end) return 0;
        if (scan_i < ir->right_start || scan_i > ir->right_end) return 0;
        return 1;
    }
    if (abs(center2 - ir->center2) > ir->strict_radius) return 0;
    if (scan_i < ir->right_start || scan_i > ir->right_end) return 0;
    return 1;
}

static int DWIRF_shared_exact_match_one(struct DWIRF_shared_ir *ir,
                                        int center2,
                                        int right_start,
                                        int right_end) {
    if (ir == NULL) return 0;
    if (ir->d_expire < DWIRF_D) return 0;
    if (abs(center2 - ir->center2) > ir->strict_radius) return 0;
    if (!DWIRF_post_alignout_containment_suppression) {
        return ir->right_start == right_start && ir->right_end == right_end;
    }
    return ir->right_start <= right_start && ir->right_end >= right_end;
}

static int DWIRF_shared_exact_publication_hit(int center2,
                                              int right_start,
                                              int right_end) {
    struct DWIRF_shared_ir *ir;
    int radius = max(2 * d_range(DWIRF_D), DWIRF_shared_largest_strict_radius);
    long long bin_lo;
    long long bin_hi;
    long long bin_id;
    if (!DWIRF_shared_cache_enabled()) return 0;
    bin_lo = DWIRF_shared_center_bin(center2 - radius);
    bin_hi = DWIRF_shared_center_bin(center2 + radius);
    for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
        unsigned int bucket = DWIRF_shared_center_hash_index(bin_id);
        for (ir = DWIRF_shared_level1_center_hash[bucket]; ir != NULL; ir = ir->level1_center_next) {
            if (!ir->active_level1) continue;
            if (DWIRF_shared_exact_match_one(ir, center2, right_start, right_end)) return 1;
        }
    }
    for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
        unsigned int bucket = DWIRF_shared_center_hash_index(bin_id);
        for (ir = DWIRF_shared_chain_center_hash[bucket]; ir != NULL; ir = ir->chain_center_next) {
            if (DWIRF_shared_exact_match_one(ir, center2, right_start, right_end)) return 1;
        }
    }
    if (DWIRF_shared_mmap_exact_publication_hit(center2, right_start, right_end)) return 1;
    return 0;
}

static int DWIRF_shared_strict_hit_internal(int center2, int scan_i, int count_metrics,
                                            struct DWIRF_shared_ir **matched_out,
                                            int *matched_level_out) {
    struct DWIRF_shared_ir *ir;
    int radius = max(2 * d_range(DWIRF_D), DWIRF_shared_largest_strict_radius);
    long long bin_lo;
    long long bin_hi;
    long long bin_id;
    if (!DWIRF_shared_cache_enabled()) return 0;
    if (count_metrics) DWIRF_shared_ir_strict_queries++;
    if (DWIRF_duplicate_criteria_mode == 1) {
        for (ir = DWIRF_shared_irs; ir != NULL; ir = ir->next) {
            int matched_level;
            if (!ir->active_level1 && ir->chain == NULL) continue;
            matched_level = ir->active_level1 ? 1 : 2;
            if (count_metrics) DWIRF_shared_ir_strict_comparisons++;
            if (DWIRF_shared_strict_match_one(ir, center2, scan_i, radius)) {
                if (matched_out != NULL) *matched_out = ir;
                if (matched_level_out != NULL) *matched_level_out = matched_level;
                return 1;
            }
        }
        return 0;
    }
    bin_lo = DWIRF_shared_center_bin(center2 - radius);
    bin_hi = DWIRF_shared_center_bin(center2 + radius);
    for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
        unsigned int bucket = DWIRF_shared_center_hash_index(bin_id);
        for (ir = DWIRF_shared_level1_center_hash[bucket]; ir != NULL; ir = ir->level1_center_next) {
            if (!ir->active_level1) continue;
            if (count_metrics) DWIRF_shared_ir_strict_comparisons++;
            if (DWIRF_shared_strict_match_one(ir, center2, scan_i, radius)) {
                if (matched_out != NULL) *matched_out = ir;
                if (matched_level_out != NULL) *matched_level_out = 1;
                return 1;
            }
        }
    }
    for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
        unsigned int bucket = DWIRF_shared_center_hash_index(bin_id);
        for (ir = DWIRF_shared_chain_center_hash[bucket]; ir != NULL; ir = ir->chain_center_next) {
            if (count_metrics) DWIRF_shared_ir_strict_comparisons++;
            if (DWIRF_shared_strict_match_one(ir, center2, scan_i, radius)) {
                if (matched_out != NULL) *matched_out = ir;
                if (matched_level_out != NULL) *matched_level_out = 2;
                return 1;
            }
        }
    }
    return 0;
}

static int DWIRF_shared_strict_prealign_hit(int center2, int scan_i) {
    struct DWIRF_shared_ir *matched = NULL;
    int matched_level = 0;
    struct DWIRF_shared_chain *boundary_chain = NULL;
    long long candidate_id;
    double t0;
    int boundary_left_support = 0;
    int boundary_right_support = 0;
    if (!DWIRF_shared_cache_enabled()) return 0;
    t0 = DWIRF_wall_time();
    if (!DWIRF_shared_strict_hit_internal(center2, scan_i, 1, &matched, &matched_level)) {
        if (DWIRF_shared_mmap_strict_prealign_hit(center2, scan_i)) {
            DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
            DWIRF_stage_prealign_strict_lookup_seconds += DWIRF_wall_time() - t0;
            return 1;
        }
        DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_prealign_strict_lookup_seconds += DWIRF_wall_time() - t0;
        return 0;
    }
    candidate_id = ++DWIRF_alignin_candidate_id;
    DWIRF_prealign_skip_shared_ir_strict_total++;
    if (matched_level == 1) DWIRF_prealign_skip_shared_ir_strict_level1++;
    else DWIRF_prealign_skip_shared_ir_strict_chain_member++;
    DWIRF_log_shared_skip(candidate_id, center2, scan_i,
                          matched_level == 1 ? "strict_level1" : "strict_chain_member",
                          matched, matched ? matched->chain : NULL,
                          matched ? matched->strict_radius : 2 * d_range(DWIRF_D), 0);
    DWIRF_stage_sample(matched_level == 1 ? DWIRF_STAGE_STRICT_LEVEL1_SKIP : DWIRF_STAGE_STRICT_CHAIN_MEMBER_SKIP,
                       scan_i, center2,
                       matched ? matched->ir_id : -1,
                       matched ? matched->chain_id : -1,
                       matched ? matched->center2 : -1,
                       matched ? matched->right_start : -1,
                       matched ? matched->right_end : -1,
                       matched ? matched->strict_radius : 2 * d_range(DWIRF_D),
                       0, 0, -1, -1,
                       matched ? matched->left_start : -1,
                       matched ? matched->left_end : -1,
                       matched ? matched->right_start : -1,
                       matched ? matched->right_end : -1,
                       matched ? matched->arm_length : -1,
                       matched ? matched->arm_length : -1,
                       matched ? matched->spacer_length : -1,
                       0, 0, matched ? matched->chain_eligible : 0);
    DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
    DWIRF_stage_prealign_strict_lookup_seconds += DWIRF_wall_time() - t0;
    return 1;
}

static int DWIRF_shared_chain_radius_hit(int center2, int scan_i) {
    struct DWIRF_shared_chain *chain;
    struct DWIRF_shared_ir *ir;
    struct DWIRF_shared_chain *boundary_chain = NULL;
    long long candidate_id;
    double t0;
    int boundary_left_support = 0;
    int boundary_right_support = 0;
    if (!DWIRF_shared_cache_enabled()) return 0;
    DWIRF_last_boundary_failure_state.active = 0;
    DWIRF_last_chain_side_throttle_state.active = 0;
    DWIRF_last_chain_side_throttle_state.chain = NULL;
    DWIRF_last_chain_side_throttle_state.side = DWIRF_CHAIN_SIDE_NONE;
    DWIRF_last_chain_side_throttle_state.scan_i = 0;
    DWIRF_last_chain_side_throttle_state.frontier_bin = -1;
    DWIRF_last_chain_side_throttle_state.active_probe = 0;
    DWIRF_shared_chain_queries++;
    t0 = DWIRF_wall_time();
    for (chain = DWIRF_shared_chains; chain != NULL; chain = chain->next) {
        long long bin_lo;
        long long bin_hi;
        long long bin_id;
        if (chain->count < 3 || chain->d_expire < DWIRF_D) continue;
        DWIRF_shared_chain_comparisons++;
        {
            int union_erosion = 0;
            int union_support = 0;
            int left_support = 0;
            int right_support = 0;
            int left_raw_support = 0;
            int right_raw_support = 0;
            if (!DWIRF_shared_chain_union_counts(chain, center2, scan_i,
                                                 &union_erosion, &union_support,
                                                 &left_support, &right_support,
                                                 &left_raw_support, &right_raw_support)) {
                continue;
            }
            if (DWIRF_chain_filter_mode != DWIRF_CHAIN_FILTER_MODE_LEGACY &&
                left_raw_support > 0 && right_raw_support > 0) {
                ir = chain->members;
                candidate_id = ++DWIRF_alignin_candidate_id;
                DWIRF_prealign_skip_shared_chain_total++;
                DWIRF_prealign_skip_shared_chain_raw_union_total++;
                DWIRF_log_shared_skip(candidate_id, center2, scan_i, "shared_chain_raw_union",
                                      ir, chain, 0, chain->count);
                DWIRF_stage_sample(DWIRF_STAGE_CHAIN_SKIP, scan_i, center2,
                                   ir ? ir->ir_id : -1, chain->chain_id, ir ? ir->center2 : -1,
                                   ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                   0, chain->count, chain->count,
                                   left_raw_support, right_raw_support,
                                   ir ? ir->left_start : -1, ir ? ir->left_end : -1,
                                   ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                   ir ? ir->arm_length : -1, ir ? ir->arm_length : -1,
                                   ir ? ir->spacer_length : -1,
                                   0, 0, ir ? ir->chain_eligible : 0);
                DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
                DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
                return 1;
            }
            if (DWIRF_chain_filter_mode == DWIRF_CHAIN_FILTER_MODE_AGGRESSIVE &&
                ((left_raw_support > 0 && right_raw_support <= 0) ||
                (right_raw_support > 0 && left_raw_support <= 0))) {
                int throttle_side = DWIRF_CHAIN_SIDE_NONE;
                int throttle_frontier_bin_start = 0;
                struct DWIRF_shared_ir *throttle_ir = NULL;
                if (DWIRF_chain_side_throttle_hit(chain, center2, scan_i,
                                                  left_raw_support, right_raw_support,
                                                  &throttle_ir, &throttle_side,
                                                  &throttle_frontier_bin_start)) {
                    ir = throttle_ir ? throttle_ir : chain->members;
                    candidate_id = ++DWIRF_alignin_candidate_id;
                    DWIRF_prealign_skip_shared_chain_total++;
                    DWIRF_prealign_skip_chain_side_throttle++;
                    DWIRF_log_shared_skip(candidate_id, center2, scan_i,
                                          throttle_side == DWIRF_CHAIN_SIDE_LEFT_MISSING ?
                                          "chain_side_left_missing" : "chain_side_right_missing",
                                          ir, chain, throttle_frontier_bin_start,
                                          DWIRF_chain_side_score(chain, throttle_side));
                    DWIRF_stage_sample(DWIRF_STAGE_CHAIN_SKIP, scan_i, center2,
                                       ir ? ir->ir_id : -1, chain->chain_id, ir ? ir->center2 : -1,
                                       ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                       throttle_frontier_bin_start,
                                       DWIRF_chain_side_score(chain, throttle_side),
                                       chain->count, left_raw_support, right_raw_support,
                                       ir ? ir->left_start : -1, ir ? ir->left_end : -1,
                                       ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                       ir ? ir->arm_length : -1, ir ? ir->arm_length : -1,
                                       ir ? ir->spacer_length : -1,
                                       0, 0, ir ? ir->chain_eligible : 0);
                    DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
                    DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
                    return 1;
                }
            }
            if (DWIRF_chain_filter_mode == DWIRF_CHAIN_FILTER_MODE_RELAXED) {
                /* Relaxed mode has exactly one chain skip rule: both predicted
                   arm positions must be inside this chain's raw arm unions. */
                continue;
            }
            if (left_support >= union_support && right_support >= union_support) {
                ir = chain->members;
                candidate_id = ++DWIRF_alignin_candidate_id;
                DWIRF_prealign_skip_shared_chain_total++;
                DWIRF_prealign_skip_shared_chain_union_total++;
                chain->union_skip_count++;
                DWIRF_log_shared_skip(candidate_id, center2, scan_i, "shared_chain_union", ir, chain, union_erosion, union_support);
                DWIRF_stage_sample(DWIRF_STAGE_CHAIN_SKIP, scan_i, center2,
                                   ir ? ir->ir_id : -1, chain->chain_id, ir ? ir->center2 : -1,
                                   ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                   union_erosion, union_support, chain->count,
                                   left_support, right_support,
                                   ir ? ir->left_start : -1, ir ? ir->left_end : -1,
                                   ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                   ir ? ir->arm_length : -1, ir ? ir->arm_length : -1,
                                   ir ? ir->spacer_length : -1,
                                   0, 0, ir ? ir->chain_eligible : 0);
                DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
                DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
                return 1;
            }
            if (DWIRF_boundary_failure_cache_enabled &&
                ((right_support >= union_support && left_support < union_support &&
                  (!DWIRF_boundary_failure_require_weak_raw_outside || left_raw_support == 0)) ||
                 (left_support >= union_support && right_support < union_support &&
                  (!DWIRF_boundary_failure_require_weak_raw_outside || right_raw_support == 0)))) {
                if (DWIRF_boundary_failure_cache_hit((int)chain->chain_id, center2, scan_i)) {
                    ir = chain->members;
                    candidate_id = ++DWIRF_alignin_candidate_id;
                    DWIRF_prealign_skip_shared_chain_total++;
                    DWIRF_prealign_skip_boundary_failure_cache++;
                    DWIRF_log_shared_skip(candidate_id, center2, scan_i, "boundary_failure_cache",
                                          ir, chain, union_erosion, union_support);
                    DWIRF_stage_sample(DWIRF_STAGE_CHAIN_SKIP, scan_i, center2,
                                       ir ? ir->ir_id : -1, chain->chain_id, ir ? ir->center2 : -1,
                                       ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                       union_erosion, union_support, chain->count,
                                       left_support, right_support,
                                       ir ? ir->left_start : -1, ir ? ir->left_end : -1,
                                       ir ? ir->right_start : -1, ir ? ir->right_end : -1,
                                       ir ? ir->arm_length : -1, ir ? ir->arm_length : -1,
                                       ir ? ir->spacer_length : -1,
                                       0, 0, ir ? ir->chain_eligible : 0);
                    DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
                    DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
                    return 1;
                }
                if (boundary_chain == NULL || right_support > boundary_right_support) {
                    boundary_chain = chain;
                    boundary_left_support = left_support;
                    boundary_right_support = right_support;
                }
            }
        }
        bin_lo = DWIRF_shared_center_bin(center2 - chain->current_radius);
        bin_hi = DWIRF_shared_center_bin(center2 + chain->current_radius);
        for (bin_id = bin_lo; bin_id <= bin_hi; bin_id++) {
            unsigned int bucket = DWIRF_shared_center_hash_index(bin_id);
            for (ir = DWIRF_shared_chain_center_hash[bucket]; ir != NULL; ir = ir->chain_center_next) {
                if (ir->chain != chain) continue;
                if (ir->d_expire < DWIRF_D) continue;
                DWIRF_shared_chain_comparisons++;
                if (scan_i < ir->right_start - chain->scan_margin) continue;
                if (scan_i > ir->right_end + chain->scan_margin) continue;
                if (abs(center2 - ir->center2) > chain->current_radius) continue;
                candidate_id = ++DWIRF_alignin_candidate_id;
                DWIRF_prealign_skip_shared_chain_total++;
                DWIRF_log_shared_skip(candidate_id, center2, scan_i, "shared_chain", ir, chain, chain->current_radius, chain->scan_margin);
                DWIRF_stage_sample(DWIRF_STAGE_CHAIN_SKIP, scan_i, center2,
                                   ir->ir_id, chain->chain_id, ir->center2,
                                   ir->right_start, ir->right_end,
                                   ir->strict_radius, chain->current_radius, chain->scan_margin,
                                   -1, -1, ir->left_start, ir->left_end,
                                   ir->right_start, ir->right_end,
                                   ir->arm_length, ir->arm_length, ir->spacer_length,
                                   0, 0, ir->chain_eligible);
                DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
                DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
                return 1;
            }
        }
    }
    if (boundary_chain != NULL) {
        DWIRF_boundary_failure_cache_note_state((int)boundary_chain->chain_id, center2, scan_i,
                                                boundary_left_support, boundary_right_support);
    }
    if (DWIRF_chain_filter_mode == DWIRF_CHAIN_FILTER_MODE_RELAXED) {
        DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
        return 0;
    }
    if (DWIRF_shared_mmap_chain_prealign_hit(center2, scan_i)) {
        DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
        return 1;
    }
    DWIRF_shared_cache_query_seconds += DWIRF_wall_time() - t0;
    DWIRF_stage_prealign_chain_lookup_seconds += DWIRF_wall_time() - t0;
    return 0;
}

static void DWIRF_shared_mmap_publish_strict_ir(struct DWIRF_shared_ir *ir) {
    if (ir == NULL) return;
    DWIRF_stage_published_strict_anchors_total++;
    DWIRF_shared_mmap_publish(DWIRF_SHARED_MMAP_RECORD_STRICT,
                              ir->center2, ir->left_start, ir->left_end,
                              ir->right_start, ir->right_end,
                              ir->arm_length, ir->spacer_length,
                              ir->ir_id, ir->chain_id, 0, 0, 0);
}

static void DWIRF_shared_mmap_publish_chain_member(struct DWIRF_shared_ir *ir) {
    struct DWIRF_shared_chain *chain;
    if (ir == NULL) return;
    chain = ir->chain;
    if (chain == NULL) return;
    if (chain->count < 3 || chain->current_radius <= 0) return;
    DWIRF_shared_mmap_publish(DWIRF_SHARED_MMAP_RECORD_CHAIN_MEMBER,
                              ir->center2, ir->left_start, ir->left_end,
                              ir->right_start, ir->right_end,
                              ir->arm_length, ir->spacer_length,
                              ir->ir_id, chain->chain_id, chain->count,
                              chain->current_radius, chain->scan_margin);
}

static void DWIRF_shared_mmap_publish_active_chain(struct DWIRF_shared_chain *chain) {
    struct DWIRF_shared_ir *member;
    if (chain == NULL) return;
    if (chain->count < 3) return;
    for (member = chain->members; member != NULL; member = member->chain_next)
        DWIRF_shared_mmap_publish_chain_member(member);
}

static void DWIRF_shared_publish_accepted_ir(int center2,
                                             int left_start, int left_end,
                                             int right_start, int right_end,
                                             int arm_length, int spacer_length) {
    struct DWIRF_shared_ir *ir;
    struct DWIRF_shared_ir *old_ir;
    struct DWIRF_shared_ir *parent = NULL;
    struct DWIRF_shared_chain *chain;
    struct DWIRF_shared_chain *next_chain;
    struct DWIRF_shared_chain *matched_chain = NULL;
    int matched_chain_count = 0;
    int matching_level1_count = 0;
    double t0;
    if (!DWIRF_shared_cache_enabled()) return;
    t0 = DWIRF_wall_time();
    DWIRF_shared_ir_publish_attempts++;
    if (DWIRF_shared_exact_publication_hit(center2, right_start, right_end)) {
        DWIRF_shared_ir_duplicate_not_inserted++;
        ir = DWIRF_shared_alloc_ir(center2, left_start, left_end, right_start, right_end, arm_length, spacer_length);
        ir->active_level1 = 0;
        DWIRF_shared_cache_snapshot_version++;
        DWIRF_log_shared_publication("duplicate_or_contained_not_inserted", ir, 0);
        DWIRF_shared_cache_publish_lock_hold_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_shared_publish_seconds += DWIRF_wall_time() - t0;
        return;
    }
    ir = DWIRF_shared_alloc_ir(center2, left_start, left_end, right_start, right_end, arm_length, spacer_length);
    ir->chain_eligible = 1;
    DWIRF_shared_mmap_publish_strict_ir(ir);
    for (chain = DWIRF_shared_chains; chain != NULL; chain = chain->next) {
        for (old_ir = chain->members; old_ir != NULL; old_ir = old_ir->chain_next) {
            if (DWIRF_shared_ir_matches_report_geometry(old_ir, left_start, left_end, right_start, right_end, arm_length)) {
                matched_chain_count++;
                if (matched_chain == NULL || chain->count > matched_chain->count) {
                    matched_chain = chain;
                    parent = old_ir;
                }
                break;
            }
        }
    }
    if (matched_chain != NULL) {
        if (matched_chain_count > 1) {
            for (chain = DWIRF_shared_chains; chain != NULL; chain = next_chain) {
                next_chain = chain->next;
                if (chain == matched_chain) continue;
                for (old_ir = chain->members; old_ir != NULL; old_ir = old_ir->chain_next) {
                    if (DWIRF_shared_ir_matches_report_geometry(old_ir, left_start, left_end, right_start, right_end, arm_length)) {
                        DWIRF_shared_merge_chain_into(matched_chain, chain);
                        break;
                    }
                }
            }
        }
        DWIRF_shared_chain_add_member(matched_chain, ir, parent);
        DWIRF_shared_ir_attached_to_existing_chain++;
        DWIRF_shared_cache_snapshot_version++;
        DWIRF_log_shared_publication("attached_to_chain", ir, matched_chain->chain_id);
        DWIRF_stage_sample(DWIRF_STAGE_PUBLISHED_CHAIN_MEMBER, -1, center2,
                           ir->ir_id, matched_chain->chain_id, ir->center2,
                           ir->right_start, ir->right_end,
                           ir->strict_radius, matched_chain->current_radius, matched_chain->scan_margin,
                           -1, -1, left_start, left_end, right_start, right_end,
                           arm_length, arm_length, spacer_length, 0, 1, 1);
        DWIRF_shared_mmap_publish_active_chain(matched_chain);
        DWIRF_shared_cache_snapshot_refreshes++;
        DWIRF_shared_cache_publish_lock_hold_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_shared_publish_seconds += DWIRF_wall_time() - t0;
        return;
    }
    for (old_ir = DWIRF_shared_irs; old_ir != NULL; old_ir = old_ir->next) {
        if (!old_ir->active_level1) continue;
        if (old_ir == ir) continue;
        if (DWIRF_shared_ir_matches_report_geometry(old_ir, left_start, left_end, right_start, right_end, arm_length)) {
            matching_level1_count++;
            if (parent == NULL) parent = old_ir;
        }
    }
    if (matching_level1_count >= 2 && parent != NULL) {
        chain = DWIRF_shared_create_chain_from_level1(parent);
        if (chain == NULL) {
            DWIRF_shared_cache_publish_lock_hold_seconds += DWIRF_wall_time() - t0;
            return;
        }
        for (old_ir = DWIRF_shared_irs; old_ir != NULL; old_ir = old_ir->next) {
            if (!old_ir->active_level1) continue;
            if (!old_ir->chain_eligible) continue;
            if (old_ir == ir || old_ir == parent) continue;
            if (DWIRF_shared_ir_matches_report_geometry(old_ir, left_start, left_end, right_start, right_end, arm_length)) {
                DWIRF_shared_chain_add_member(chain, old_ir, parent);
                DWIRF_shared_ir_promoted_members_removed_from_level1++;
            }
        }
        DWIRF_shared_chain_add_member(chain, ir, parent);
        DWIRF_shared_ir_promoted_to_new_chain++;
        DWIRF_shared_cache_snapshot_version++;
        DWIRF_log_shared_publication("promoted_to_chain", ir, chain->chain_id);
        DWIRF_stage_sample(DWIRF_STAGE_PUBLISHED_CHAIN_MEMBER, -1, center2,
                           ir->ir_id, chain->chain_id, ir->center2,
                           ir->right_start, ir->right_end,
                           ir->strict_radius, chain->current_radius, chain->scan_margin,
                           -1, -1, left_start, left_end, right_start, right_end,
                           arm_length, arm_length, spacer_length, 0, 1, 1);
        DWIRF_shared_mmap_publish_active_chain(chain);
        DWIRF_shared_cache_snapshot_refreshes++;
        DWIRF_shared_cache_publish_lock_hold_seconds += DWIRF_wall_time() - t0;
        DWIRF_stage_shared_publish_seconds += DWIRF_wall_time() - t0;
        return;
    }
    DWIRF_shared_ir_inserted_level1++;
    DWIRF_shared_cache_snapshot_version++;
    DWIRF_log_shared_publication("inserted_level1", ir, 0);
    DWIRF_stage_sample(DWIRF_STAGE_PUBLISHED_LEVEL1, -1, center2,
                       ir->ir_id, 0, ir->center2,
                       ir->right_start, ir->right_end,
                       ir->strict_radius, 0, 0,
                       -1, -1, left_start, left_end, right_start, right_end,
                       arm_length, arm_length, spacer_length, 0, 1, 1);
    DWIRF_shared_cache_snapshot_refreshes++;
    DWIRF_shared_cache_publish_lock_hold_seconds += DWIRF_wall_time() - t0;
    DWIRF_stage_shared_publish_seconds += DWIRF_wall_time() - t0;
}

static void DWIRF_write_shared_ir_cache_stats(void) {
    FILE *fp;
    long long invariant_diff;
    if (DWIRF_shared_ir_cache_stats_tsv_path == NULL) return;
    invariant_diff = (DWIRF_shared_filter_alignin_before - DWIRF_shared_filter_alignin_after) -
        (DWIRF_prealign_skip_shared_ir_strict_total + DWIRF_prealign_skip_shared_chain_total +
         DWIRF_prealign_skip_shared_mmap_strict + DWIRF_prealign_skip_shared_mmap_chain +
         DWIRF_prealign_skip_dup_cache);
    if (invariant_diff != 0) {
        fprintf(stderr, "\nDW-IRF warning: shared IR cache skip invariant failed: before-after-skips = %lld\n", invariant_diff);
    }
    fp = fopen(DWIRF_shared_ir_cache_stats_tsv_path, "w");
    if (fp == NULL) {
        fprintf(stderr, "\nDW-IRF error: cannot open shared IR cache stats TSV: %s\n", DWIRF_shared_ir_cache_stats_tsv_path);
        exit(2);
    }
    fprintf(fp,
            "D_current\tmode\tsnapshot_version\tshared_ir_strict_queries\tshared_ir_strict_comparisons\tprealign_skip_shared_ir_strict_total\tprealign_skip_shared_ir_strict_level1\tprealign_skip_shared_ir_strict_chain_member\tpost_alignout_dup_cache_pre_alignin_checks\tpost_alignout_dup_cache_pre_alignin_hits\tprealign_skip_dup_cache\tpost_alignout_dup_cache_entries_added\tdup_cache_add_suppressed_by_latest_shared_strict_hit\tshared_chain_queries\tshared_chain_comparisons\tprealign_skip_shared_chain_total\tboundary_failure_cache_entries\tboundary_failure_cache_evidence_added\tboundary_failure_cache_probe_runs\tboundary_failure_cache_cleared_by_output\tprealign_skip_boundary_failure_cache\tshared_ir_publish_attempts\tshared_ir_inserted_level1\tshared_ir_duplicate_not_inserted\tshared_ir_attached_to_existing_chain\tshared_ir_promoted_to_new_chain\tshared_ir_promoted_members_removed_from_level1\tshared_chains_created\tshared_chains_updated\tshared_chains_active\tALIGNIN_before_shared_filters\tALIGNIN_after_shared_filters\tALIGNIN_skip_invariant_diff\tshared_cache_snapshot_refreshes\tshared_mmap_attached\tshared_mmap_records_reserved\tshared_mmap_records_ready\tshared_mmap_records_evicted\tshared_mmap_records_evicted_total\tshared_mmap_records_active_after_evict\tshared_mmap_eviction_passes\tshared_mmap_overflow_count\tshared_mmap_publish_attempts\tshared_mmap_publish_success\tshared_mmap_publish_overflow\tshared_mmap_records_seen\tshared_mmap_strict_queries\tshared_mmap_strict_comparisons\tprealign_skip_shared_mmap_strict\tshared_mmap_chain_queries\tshared_mmap_chain_comparisons\tprealign_skip_shared_mmap_chain\tshared_mmap_largest_strict_radius\tshared_mmap_largest_chain_radius\tshared_cache_query_time\tshared_cache_publish_lock_wait_time\tshared_cache_publish_lock_hold_time\tshared_cache_index_build_time\tshared_mmap_eviction_time\tshared_mmap_lock_wait_time\tALIGNIN_calls\tALIGNOUT_calls\n");
    fprintf(fp,
            "%d\t%s"
            "\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
            "\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
            "\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
            "\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
            "\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
            "\t%.9f\t%.9f\t%.9f\t%.9f\t%.9f\t%.9f\t%lld\t%lld\n",
            DWIRF_D,
            DWIRF_shared_ir_cache_mode == 2 ? "shared" : (DWIRF_shared_ir_cache_mode == 1 ? "local" : "none"),
            DWIRF_shared_cache_snapshot_version,
            DWIRF_shared_ir_strict_queries,
            DWIRF_shared_ir_strict_comparisons,
            DWIRF_prealign_skip_shared_ir_strict_total,
            DWIRF_prealign_skip_shared_ir_strict_level1,
            DWIRF_prealign_skip_shared_ir_strict_chain_member,
            DWIRF_post_alignout_dup_cache_pre_alignin_checks,
            DWIRF_post_alignout_dup_cache_pre_alignin_hits,
            DWIRF_prealign_skip_dup_cache,
            DWIRF_post_alignout_dup_cache_entries_added,
            DWIRF_dup_cache_add_suppressed_by_latest_shared_strict_hit,
            DWIRF_shared_chain_queries,
            DWIRF_shared_chain_comparisons,
            DWIRF_prealign_skip_shared_chain_total,
            DWIRF_boundary_failure_cache_entries,
            DWIRF_boundary_failure_cache_evidence_added,
            DWIRF_boundary_failure_cache_probe_runs,
            DWIRF_boundary_failure_cache_cleared_by_output,
            DWIRF_prealign_skip_boundary_failure_cache,
            DWIRF_shared_ir_publish_attempts,
            DWIRF_shared_ir_inserted_level1,
            DWIRF_shared_ir_duplicate_not_inserted,
            DWIRF_shared_ir_attached_to_existing_chain,
            DWIRF_shared_ir_promoted_to_new_chain,
            DWIRF_shared_ir_promoted_members_removed_from_level1,
            DWIRF_shared_chains_created,
            DWIRF_shared_chains_updated,
            DWIRF_shared_chains_active,
            DWIRF_shared_filter_alignin_before,
            DWIRF_shared_filter_alignin_after,
            invariant_diff,
            DWIRF_shared_cache_snapshot_refreshes,
            DWIRF_shared_mmap_attached,
            (long long)(DWIRF_shared_mmap_enabled() ? DWIRF_shared_mmap_header_ptr->records_reserved : 0),
            (long long)(DWIRF_shared_mmap_enabled() ? DWIRF_shared_mmap_header_ptr->records_ready : 0),
            DWIRF_shared_mmap_records_evicted,
            (long long)(DWIRF_shared_mmap_enabled() ? DWIRF_shared_mmap_header_ptr->records_evicted_total : 0),
            DWIRF_shared_mmap_records_active_after_evict,
            DWIRF_shared_mmap_eviction_passes,
            (long long)(DWIRF_shared_mmap_enabled() ? DWIRF_shared_mmap_header_ptr->overflow_count : 0),
            DWIRF_shared_mmap_publish_attempts,
            DWIRF_shared_mmap_publish_success,
            DWIRF_shared_mmap_publish_overflow,
            DWIRF_shared_mmap_records_seen,
            DWIRF_shared_mmap_strict_queries,
            DWIRF_shared_mmap_strict_comparisons,
            DWIRF_prealign_skip_shared_mmap_strict,
            DWIRF_shared_mmap_chain_queries,
            DWIRF_shared_mmap_chain_comparisons,
            DWIRF_prealign_skip_shared_mmap_chain,
            (long long)(DWIRF_shared_mmap_enabled() ? (int)DWIRF_shared_mmap_header_ptr->largest_strict_radius : 0),
            (long long)(DWIRF_shared_mmap_enabled() ? (int)DWIRF_shared_mmap_header_ptr->largest_chain_radius : 0),
            DWIRF_shared_cache_query_seconds,
            DWIRF_shared_cache_publish_lock_wait_seconds,
            DWIRF_shared_cache_publish_lock_hold_seconds,
            DWIRF_shared_cache_index_build_seconds,
            DWIRF_shared_mmap_eviction_seconds,
            DWIRF_shared_mmap_lock_wait_seconds,
            DWIRF_prof_alignin_calls,
            DWIRF_prof_alignout_calls);
    fclose(fp);
}

static int64_t DWIRF_i64_abs_diff(int64_t a, int64_t b) {
    return (a >= b) ? (a - b) : (b - a);
}

static int64_t DWIRF_floor_div_i64(int64_t a, int64_t b) {
    int64_t q = a / b;
    int64_t r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) q--;
    return q;
}

static unsigned int DWIRF_alignout_cluster_hash_index(int g, int center_cluster, int right_cluster) {
    unsigned long long x;
    x = (unsigned long long)(unsigned int)g;
    x = x * 1000003ULL ^ (unsigned long long)(unsigned int)center_cluster;
    x = x * 1000033ULL ^ (unsigned long long)(unsigned int)right_cluster;
    return (unsigned int)(x % DWIRF_ALIGNOUT_CLUSTER_HASH_SIZE);
}

static int DWIRF_should_suppress_alignout(int g, int center2, int right_i) {
    int center_cluster;
    int right_cluster;
    unsigned int bucket;
    struct DWIRF_alignout_cluster_entry *entry;
    if (!DWIRF_suppress_nearby_alignout) return 0;
    center_cluster = center2 / (2 * DWIRF_center_cluster_bp);
    right_cluster = right_i / DWIRF_right_cluster_bp;
    bucket = DWIRF_alignout_cluster_hash_index(g, center_cluster, right_cluster);
    entry = DWIRF_alignout_cluster_hash[bucket];
    while (entry != NULL) {
        if (entry->g == g && entry->center_cluster == center_cluster && entry->right_cluster == right_cluster) {
            return 1;
        }
        entry = entry->next;
    }
    entry = (struct DWIRF_alignout_cluster_entry *)scalloc(1, sizeof(struct DWIRF_alignout_cluster_entry));
    entry->g = g;
    entry->center_cluster = center_cluster;
    entry->right_cluster = right_cluster;
    entry->next = DWIRF_alignout_cluster_hash[bucket];
    DWIRF_alignout_cluster_hash[bucket] = entry;
    return 0;
}

static void DWIRF_print_profile(void) {
    double profiled_inside_scan;
    double seed_scan_other;
    double alignout_mean_time = 0.0;
    double alignout_p50_time = 0.0;
    double alignout_p90_time = 0.0;
    double alignout_p99_time = 0.0;
    double alignout_max_time = 0.0;
    int arm_p50 = 0, arm_p90 = 0, arm_p99 = 0, arm_max = 0;
    int spacer_p50 = 0, spacer_p90 = 0, spacer_p99 = 0, spacer_max = 0;
    int score_p50 = 0, score_p90 = 0, score_p99 = 0, score_max = 0;
    long long alignout_candidates_total = 0;
    long long alignout_calls_after_suppression_total = 0;
    long long alignout_suppressed_total = 0;
    long long outputs_after_suppression_total = 0;
    int g;
    for (g=1; g<=MAXTUPLESIZES; g++) {
        alignout_candidates_total += DWIRF_alignout_candidates_before_suppression[g];
        alignout_calls_after_suppression_total += DWIRF_alignout_calls_after_suppression[g];
        alignout_suppressed_total += DWIRF_alignout_suppressed_nearby[g];
        outputs_after_suppression_total += DWIRF_outputs_after_suppression[g];
    }
    profiled_inside_scan = DWIRF_prof_interval_tests_seconds
                          + DWIRF_prof_centerseen_seconds
                          + DWIRF_prof_alignin_seconds
                          + DWIRF_prof_alignout_seconds;
    seed_scan_other = DWIRF_prof_seed_scan_seconds - profiled_inside_scan;
    if (seed_scan_other < 0.0) seed_scan_other = 0.0;
    if (DWIRF_alignout_time_values.n > 0) {
        alignout_mean_time = DWIRF_prof_alignout_seconds / (double)DWIRF_alignout_time_values.n;
        alignout_p50_time = DWIRF_double_percentile(&DWIRF_alignout_time_values, 50.0);
        alignout_p90_time = DWIRF_double_percentile(&DWIRF_alignout_time_values, 90.0);
        alignout_p99_time = DWIRF_double_percentile(&DWIRF_alignout_time_values, 99.0);
        alignout_max_time = DWIRF_double_percentile(&DWIRF_alignout_time_values, 100.0);
    }
    if (DWIRF_alignout_arm_len_values.n > 0) {
        arm_p50 = DWIRF_int_percentile(&DWIRF_alignout_arm_len_values, 50.0);
        arm_p90 = DWIRF_int_percentile(&DWIRF_alignout_arm_len_values, 90.0);
        arm_p99 = DWIRF_int_percentile(&DWIRF_alignout_arm_len_values, 99.0);
        arm_max = DWIRF_int_percentile(&DWIRF_alignout_arm_len_values, 100.0);
    }
    if (DWIRF_alignout_spacer_len_values.n > 0) {
        spacer_p50 = DWIRF_int_percentile(&DWIRF_alignout_spacer_len_values, 50.0);
        spacer_p90 = DWIRF_int_percentile(&DWIRF_alignout_spacer_len_values, 90.0);
        spacer_p99 = DWIRF_int_percentile(&DWIRF_alignout_spacer_len_values, 99.0);
        spacer_max = DWIRF_int_percentile(&DWIRF_alignout_spacer_len_values, 100.0);
    }
    if (DWIRF_alignout_score_values.n > 0) {
        score_p50 = DWIRF_int_percentile(&DWIRF_alignout_score_values, 50.0);
        score_p90 = DWIRF_int_percentile(&DWIRF_alignout_score_values, 90.0);
        score_p99 = DWIRF_int_percentile(&DWIRF_alignout_score_values, 99.0);
        score_max = DWIRF_int_percentile(&DWIRF_alignout_score_values, 100.0);
    }
    fprintf(stderr,
            "\nDW-IRF profile:\n"
            "  tuple_matches_visited = %lld\n"
            "  tuple_matches_accepted_after_DW_check = %lld\n"
            "  add_tuple_match_to_Center3_calls = %lld\n"
            "  intervalmatches3_calls = %lld\n"
            "  TestIntervalCriteria34_calls = %lld\n"
            "  TestIntervalCriteria34_passes = %lld\n"
            "  centers_passing_interval_tests = %ld\n"
            "  centerseen_hits = %lld\n"
            "  centerseen_misses = %lld\n"
            "  ALIGNIN_narrowbandwrap_calls = %lld\n"
            "  ALIGNOUT_narrowbandwrap_calls = %lld\n"
            "  ALIGNOUT_candidates_before_suppression = %lld\n"
            "  ALIGNOUT_calls_after_suppression = %lld\n"
            "  ALIGNOUT_suppressed_nearby = %lld\n"
            "  outputs_after_suppression = %lld\n"
            "  rejected_center_cache_skips = %lld\n"
            "  raw_outputs_before_min_report_arm = %lld\n"
            "  final_outputs_after_min_report_arm = %lld\n"
            "  outputs_suppressed_min_report_arm = %lld\n"
            "  post_alignout_dup_cache_entries_added = %lld\n"
            "  post_alignout_dup_cache_pre_alignin_checks = %lld\n"
            "  post_alignout_dup_cache_pre_alignin_hits = %lld\n"
            "  prealign_skip_normal_radius = %lld\n"
            "  prealign_skip_dup_cache = %lld\n"
            "  prealign_skip_adaptive_radius_total = %lld\n"
            "  prealign_skip_adaptive_radius_only = %lld\n"
            "  shared_ir_strict_queries = %lld\n"
            "  shared_ir_strict_comparisons = %lld\n"
            "  prealign_skip_shared_ir_strict_total = %lld\n"
            "  prealign_skip_shared_ir_strict_level1 = %lld\n"
            "  prealign_skip_shared_ir_strict_chain_member = %lld\n"
            "  shared_chain_queries = %lld\n"
            "  shared_chain_comparisons = %lld\n"
            "  prealign_skip_shared_chain_total = %lld\n"
            "  prealign_skip_shared_chain_union_total = %lld\n"
            "  prealign_skip_shared_chain_raw_union_total = %lld\n"
            "  chain_side_throttle_queries = %lld\n"
            "  chain_side_throttle_probe_runs = %lld\n"
            "  chain_side_throttle_failures = %lld\n"
            "  chain_side_throttle_extension_credits = %lld\n"
            "  prealign_skip_chain_side_throttle = %lld\n"
            "  boundary_failure_cache_entries = %lld\n"
            "  boundary_failure_cache_evidence_added = %lld\n"
            "  boundary_failure_cache_probe_runs = %lld\n"
            "  boundary_failure_cache_cleared_by_output = %lld\n"
            "  prealign_skip_boundary_failure_cache = %lld\n"
            "  shared_ir_publish_attempts = %lld\n"
            "  shared_ir_inserted_level1 = %lld\n"
            "  shared_ir_duplicate_not_inserted = %lld\n"
            "  shared_ir_attached_to_existing_chain = %lld\n"
            "  shared_ir_promoted_to_new_chain = %lld\n"
            "  shared_ir_promoted_members_removed_from_level1 = %lld\n"
            "  shared_chains_created = %lld\n"
            "  shared_chains_updated = %lld\n"
            "  shared_chains_active = %lld\n"
            "  shared_chains_merged = %lld\n"
            "  shared_chain_members_merged = %lld\n"
            "  dup_cache_add_suppressed_by_latest_shared_strict_hit = %lld\n"
            "  adaptive_chains_created = %lld\n"
            "  adaptive_chains_active = %lld\n"
            "  adaptive_largest_chain_count = %lld\n"
            "  adaptive_largest_learned_radius = %d\n"
            "  adaptive_largest_cap = %d\n"
            "  adaptive_largest_current_radius = %d\n"
            "  adaptive_largest_scan_margin = %d\n"
            "  ALIGNIN_successes = %lld\n"
            "  ALIGNOUT_successes = %lld\n"
            "  capped_ALIGNIN_score_passes_before_refinement = %lld\n"
            "  capped_ALIGNIN_rowlimit_score_passes_before_refinement = %lld\n"
            "  success_gated_refinement_eligible = %lld\n"
            "  C2_preserved_capped_gate_centers = %lld\n"
            "  ALIGNIN_refinements_attempted = %lld\n"
            "  ALIGNIN_refinements_successful = %lld\n"
            "  ALIGNOUT_refinements_attempted = %lld\n"
            "  ALIGNOUT_refinements_successful = %lld\n"
            "  ALIGNOUT_mean_time_seconds = %.9f\n"
            "  ALIGNOUT_p50_time_seconds = %.9f\n"
            "  ALIGNOUT_p90_time_seconds = %.9f\n"
            "  ALIGNOUT_p99_time_seconds = %.9f\n"
            "  ALIGNOUT_max_time_seconds = %.9f\n"
            "  reported_arm_length_p50 = %d\n"
            "  reported_arm_length_p90 = %d\n"
            "  reported_arm_length_p99 = %d\n"
            "  reported_arm_length_max = %d\n"
            "  reported_spacer_length_p50 = %d\n"
            "  reported_spacer_length_p90 = %d\n"
            "  reported_spacer_length_p99 = %d\n"
            "  reported_spacer_length_max = %d\n"
            "  final_score_p50 = %d\n"
            "  final_score_p90 = %d\n"
            "  final_score_p99 = %d\n"
            "  final_score_max = %d\n"
            "  compare_alignin_samples = %lld\n"
            "  compare_alignin_capped_passes = %lld\n"
            "  compare_alignin_full_passes = %lld\n"
            "  ALIGNIN_Classlength_total_before_cap = %lld\n"
            "  ALIGNIN_Classlength_max_before_cap = %d\n"
            "  ALIGNIN_Classlength_total_after_cap = %lld\n"
            "  ALIGNIN_Classlength_max_after_cap = %d\n"
            "  ALIGNOUT_Classlength_total_before_cap = %lld\n"
            "  ALIGNOUT_Classlength_max_before_cap = %d\n"
            "  ALIGNOUT_Classlength_total_after_cap = %lld\n"
            "  ALIGNOUT_Classlength_max_after_cap = %d\n"
            "  wall_seed_scan_inclusive_seconds = %.6f\n"
            "  wall_seed_scan_other_exclusive_seconds = %.6f\n"
            "  wall_intervalmatches3_seconds = %.6f\n"
            "  wall_TestIntervalCriteria34_seconds = %.6f\n"
            "  wall_interval_tests_seconds = %.6f\n"
            "  update_running_minmax_calls = %lld\n"
            "  update_running_minmax_cleared_centers = %lld\n"
            "  add_tuple_match_continuations = %lld\n"
            "  add_tuple_match_new_entries = %lld\n"
            "  shift_interval_pointer_calls = %lld\n"
            "  history_update_calls = %lld\n"
            "  history_insert_calls = %lld\n"
            "  history_remove_calls = %lld\n"
            "  history_unlink_calls = %lld\n"
            "  tuple_processing_calls = %lld\n"
            "  simcode_walk_calls = %lld\n"
            "  wall_tuple_code_update_seconds = %.6f\n"
            "  wall_tuple_processing_seconds = %.6f\n"
            "  wall_simcode_walk_seconds = %.6f\n"
            "  wall_update_running_minmax_seconds = %.6f\n"
            "  wall_add_tuple_match_to_Center3_seconds = %.6f\n"
            "  wall_add_tuple_match_alloc_seconds = %.6f\n"
            "  wall_shift_interval_pointers_seconds = %.6f\n"
            "  wall_history_update_seconds = %.6f\n"
            "  wall_history_insert_seconds = %.6f\n"
            "  wall_history_remove_seconds = %.6f\n"
            "  wall_history_unlink_seconds = %.6f\n"
            "  wall_centerseen_seconds = %.6f\n"
            "  wall_rejected_cache_lookup_seconds = %.6f\n"
            "  wall_support_filter_seconds = %.6f\n"
            "  wall_ALIGNIN_seconds = %.6f\n"
            "  wall_ALIGNIN_refinement_seconds = %.6f\n"
            "  wall_ALIGNOUT_seconds = %.6f\n"
            "  wall_ALIGNOUT_refinement_seconds = %.6f\n"
            "  wall_output_seconds = %.6f\n",
            DWIRF_prof_tuple_matches_visited,
            DWIRF_prof_tuple_matches_accepted,
            DWIRF_prof_add_tuple_match_to_center3_calls,
            DWIRF_prof_intervalmatches3_calls,
            DWIRF_prof_test_interval_criteria_calls,
            DWIRF_prof_test_interval_criteria_passes,
            DWIRF_centers_passing_interval,
            DWIRF_prof_centerseen_hits,
            DWIRF_prof_centerseen_misses,
            DWIRF_prof_alignin_calls,
            DWIRF_prof_alignout_calls,
            alignout_candidates_total,
            alignout_calls_after_suppression_total,
            alignout_suppressed_total,
            outputs_after_suppression_total,
            DWIRF_rejected_center_cache_skips,
            DWIRF_raw_outputs_before_min_report_arm,
            DWIRF_final_outputs_after_min_report_arm,
            DWIRF_outputs_suppressed_min_report_arm,
            DWIRF_post_alignout_dup_cache_entries_added,
            DWIRF_post_alignout_dup_cache_pre_alignin_checks,
            DWIRF_post_alignout_dup_cache_pre_alignin_hits,
            DWIRF_prealign_skip_normal_radius,
            DWIRF_prealign_skip_dup_cache,
            DWIRF_prealign_skip_adaptive_radius_total,
            DWIRF_prealign_skip_adaptive_radius_only,
            DWIRF_shared_ir_strict_queries,
            DWIRF_shared_ir_strict_comparisons,
            DWIRF_prealign_skip_shared_ir_strict_total,
            DWIRF_prealign_skip_shared_ir_strict_level1,
            DWIRF_prealign_skip_shared_ir_strict_chain_member,
            DWIRF_shared_chain_queries,
            DWIRF_shared_chain_comparisons,
            DWIRF_prealign_skip_shared_chain_total,
            DWIRF_prealign_skip_shared_chain_union_total,
            DWIRF_prealign_skip_shared_chain_raw_union_total,
            DWIRF_chain_side_throttle_queries,
            DWIRF_chain_side_throttle_probe_runs,
            DWIRF_chain_side_throttle_failures,
            DWIRF_chain_side_throttle_extension_credits,
            DWIRF_prealign_skip_chain_side_throttle,
            DWIRF_boundary_failure_cache_entries,
            DWIRF_boundary_failure_cache_evidence_added,
            DWIRF_boundary_failure_cache_probe_runs,
            DWIRF_boundary_failure_cache_cleared_by_output,
            DWIRF_prealign_skip_boundary_failure_cache,
            DWIRF_shared_ir_publish_attempts,
            DWIRF_shared_ir_inserted_level1,
            DWIRF_shared_ir_duplicate_not_inserted,
            DWIRF_shared_ir_attached_to_existing_chain,
            DWIRF_shared_ir_promoted_to_new_chain,
            DWIRF_shared_ir_promoted_members_removed_from_level1,
            DWIRF_shared_chains_created,
            DWIRF_shared_chains_updated,
            DWIRF_shared_chains_active,
            DWIRF_shared_chains_merged,
            DWIRF_shared_chain_members_merged,
            DWIRF_dup_cache_add_suppressed_by_latest_shared_strict_hit,
            DWIRF_adaptive_chains_created,
            DWIRF_adaptive_chains_active,
            DWIRF_adaptive_largest_chain_count,
            DWIRF_adaptive_largest_learned_radius,
            DWIRF_adaptive_largest_cap,
            DWIRF_adaptive_largest_current_radius,
            DWIRF_adaptive_largest_scan_margin,
            DWIRF_prof_alignin_successes,
            DWIRF_prof_alignout_successes,
            DWIRF_prof_capped_alignin_score_passes,
            DWIRF_prof_capped_alignin_rowlimit_score_passes,
            DWIRF_prof_success_gated_refinement_eligible,
            DWIRF_prof_c2_preserved_capped_gate_centers,
            DWIRF_prof_alignin_refinements_attempted,
            DWIRF_prof_alignin_refinements_successful,
            DWIRF_prof_alignout_refinements_attempted,
            DWIRF_prof_alignout_refinements_successful,
            alignout_mean_time,
            alignout_p50_time,
            alignout_p90_time,
            alignout_p99_time,
            alignout_max_time,
            arm_p50, arm_p90, arm_p99, arm_max,
            spacer_p50, spacer_p90, spacer_p99, spacer_max,
            score_p50, score_p90, score_p99, score_max,
            DWIRF_compare_alignin_samples,
            DWIRF_compare_alignin_capped_passes,
            DWIRF_compare_alignin_full_passes,
            DWIRF_prof_alignin_classlength_total_before,
            DWIRF_prof_alignin_classlength_max_before,
            DWIRF_prof_alignin_classlength_total_after,
            DWIRF_prof_alignin_classlength_max_after,
            DWIRF_prof_alignout_classlength_total_before,
            DWIRF_prof_alignout_classlength_max_before,
            DWIRF_prof_alignout_classlength_total_after,
            DWIRF_prof_alignout_classlength_max_after,
            DWIRF_prof_seed_scan_seconds,
            seed_scan_other,
            DWIRF_prof_intervalmatches3_seconds,
            DWIRF_prof_test_interval_criteria_seconds,
            DWIRF_prof_interval_tests_seconds,
            DWIRF_prof_update_running_minmax_calls,
            DWIRF_prof_update_running_minmax_cleared_centers,
            DWIRF_prof_add_tuple_match_continuations,
            DWIRF_prof_add_tuple_match_new_entries,
            DWIRF_prof_shift_interval_pointer_calls,
            DWIRF_prof_history_update_calls,
            DWIRF_prof_history_insert_calls,
            DWIRF_prof_history_remove_calls,
            DWIRF_prof_history_unlink_calls,
            DWIRF_prof_tuple_processing_calls,
            DWIRF_prof_simcode_walk_calls,
            DWIRF_prof_tuple_code_update_seconds,
            DWIRF_prof_tuple_processing_seconds,
            DWIRF_prof_simcode_walk_seconds,
            DWIRF_prof_update_running_minmax_seconds,
            DWIRF_prof_add_tuple_match_seconds,
            DWIRF_prof_add_tuple_match_alloc_seconds,
            DWIRF_prof_shift_interval_pointer_seconds,
            DWIRF_prof_history_update_seconds,
            DWIRF_prof_history_insert_seconds,
            DWIRF_prof_history_remove_seconds,
            DWIRF_prof_history_unlink_seconds,
            DWIRF_prof_centerseen_seconds,
            DWIRF_prof_rejected_cache_lookup_seconds,
            DWIRF_prof_support_filter_seconds,
            DWIRF_prof_alignin_seconds,
            DWIRF_prof_alignin_refinement_seconds,
            DWIRF_prof_alignout_seconds,
            DWIRF_prof_alignout_refinement_seconds,
            DWIRF_prof_output_seconds);
    for (g=1; g<=MAXTUPLESIZES; g++) {
        if (DWIRF_alignout_candidates_before_suppression[g] ||
            DWIRF_alignout_calls_after_suppression[g] ||
            DWIRF_alignout_suppressed_nearby[g] ||
            DWIRF_outputs_after_suppression[g]) {
            fprintf(stderr,
                    "  tuple_index_%d_ALIGNOUT_candidates_before_suppression = %lld\n"
                    "  tuple_index_%d_ALIGNOUT_calls_after_suppression = %lld\n"
                    "  tuple_index_%d_ALIGNOUT_suppressed_nearby = %lld\n"
                    "  tuple_index_%d_outputs_after_suppression = %lld\n",
                    g, DWIRF_alignout_candidates_before_suppression[g],
                    g, DWIRF_alignout_calls_after_suppression[g],
                    g, DWIRF_alignout_suppressed_nearby[g],
                    g, DWIRF_outputs_after_suppression[g]);
        }
    }
}

static int DWIRF_tuple_is_enabled(int g) {
    DWIRF_load_config();
    return DWIRF_tuple_index == 0 || g == DWIRF_tuple_index;
}

static int DWIRF_tuple_is_windowed(int g) {
    return DWIRF_tuple_is_enabled(g);
}

int DWIRF_center_mode_enabled(int g) {
    return DWIRF_tuple_is_windowed(g);
}

int DWIRF_center_running_min(int i, int g) {
    DWIRF_load_config();
    return 2 * i - (DWIRF_D + DWIRF_W) - Tuplesize[g] + 1;
}

int DWIRF_center_running_max(int i, int g) {
    DWIRF_load_config();
    return 2 * i - DWIRF_effective_lower_distance - Tuplesize[g] + 1;
}

int DWIRF_center_list_size(int g, int original_size) {
    int h;
    int max_delta = 0;
    int size;
    DWIRF_load_config();
    for (h = 1; h <= Intervals[g].num_intervals; h++) {
        if (Intervals[g].delta[h] > max_delta) max_delta = Intervals[g].delta[h];
    }
    size = 2 * DWIRF_W + 4 * max_delta + 64;
    if (size < original_size) size = original_size;
    return size;
}

double DWIRF_center_threshold_multiplier_value(void) {
    DWIRF_load_config();
    return DWIRF_center_threshold_multiplier;
}

static int DWIRF_distance_allowed(int g, int d) {
    if (!DWIRF_tuple_is_windowed(g)) return 1;
    return d >= DWIRF_effective_lower_distance && d <= DWIRF_D + DWIRF_W;
}

static int DWIRF_encode_tuple_ending_at(int pos, int g, int *out_code) {
    int start;
    int x;
    int code = 0;
    if (pos < Tuplesize[g]) return 0;
    start = pos - Tuplesize[g] + 1;
    for (x = start; x <= pos; x++) {
        if (x < 1 || x > Length || Index[(unsigned char)Sequence[x]] == -1) return 0;
        code = code * 4 + Index[Sequence[x]];
    }
    *out_code = code;
    return 1;
}

struct DWIRF_full_history_header {
    uint64_t magic;
    uint32_t version;
    uint32_t tuple_size;
    uint32_t length;
    uint32_t entry_count;
};

static size_t DWIRF_full_history_map_size(int length) {
    return sizeof(struct DWIRF_full_history_header) +
        ((size_t)(length + 1) * sizeof(struct historyentry));
}

static void DWIRF_sanitize_name(const char *src, char *dst, size_t dst_size) {
    size_t i;
    if (dst_size == 0) return;
    for (i = 0; i + 1 < dst_size && src != NULL && src[i] != 0; i++) {
        char c = src[i];
        if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.') dst[i] = c;
        else dst[i] = '_';
    }
    dst[i] = 0;
    if (i == 0) {
        strncpy(dst, "sequence", dst_size - 1);
        dst[dst_size - 1] = 0;
    }
}

static void DWIRF_build_full_history_map_entries(int g, struct historyentry *entries) {
    int *last_by_code;
    int pos;
    int code;
    long valid_entries = 0;
    int code_count = four_to_the[Tuplesize[g]];
    last_by_code = (int *)scalloc(code_count, sizeof(int));
    memset(entries, 0, (size_t)(Length + 1) * sizeof(struct historyentry));
    for (pos = 1; pos <= Length; pos++) {
        if (DWIRF_encode_tuple_ending_at(pos, g, &code)) {
            entries[pos].location = pos;
            entries[pos].code = code;
            entries[pos].previous = last_by_code[code];
            last_by_code[code] = pos;
            valid_entries++;
        }
    }
    fprintf(stderr, "\nDW-IRF full history map build g=%d valid_entries=%ld", g, valid_entries);
    sfree(last_by_code);
}

static struct historyentry *DWIRF_attach_full_history_map(int g, const char *chrom_name) {
    char safe_name[256];
    char path[2048];
    int fd;
    int need_build = 0;
    size_t map_size;
    void *base;
    struct DWIRF_full_history_header *header;
    struct historyentry *entries;
    if (!DWIRF_full_history_map_dir || DWIRF_full_history_map_dir[0] == 0) {
        fprintf(stderr, "\nDW-IRF error: DW_IRF_HISTORY_SOURCE=full_map requires DW_IRF_FULL_HISTORY_MAP_DIR.\n");
        exit(2);
    }
    DWIRF_sanitize_name(chrom_name, safe_name, sizeof(safe_name));
    snprintf(path, sizeof(path), "%s/%s_len%d_t%d.full_history.bin",
             DWIRF_full_history_map_dir, safe_name, Length, Tuplesize[g]);
    fd = open(path, O_RDWR | O_CREAT, 0666);
    if (fd < 0) {
        fprintf(stderr, "\nDW-IRF error: cannot open full history map %s: %s\n", path, strerror(errno));
        exit(2);
    }
    if (flock(fd, LOCK_EX) != 0) {
        fprintf(stderr, "\nDW-IRF error: cannot lock full history map %s: %s\n", path, strerror(errno));
        exit(2);
    }
    map_size = DWIRF_full_history_map_size(Length);
    if (ftruncate(fd, (off_t)map_size) != 0) {
        fprintf(stderr, "\nDW-IRF error: cannot size full history map %s: %s\n", path, strerror(errno));
        exit(2);
    }
    base = mmap(NULL, map_size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (base == MAP_FAILED) {
        fprintf(stderr, "\nDW-IRF error: cannot mmap full history map %s: %s\n", path, strerror(errno));
        exit(2);
    }
    header = (struct DWIRF_full_history_header *)base;
    entries = (struct historyentry *)((char *)base + sizeof(struct DWIRF_full_history_header));
    if (header->magic != DWIRF_FULL_HISTORY_MAGIC ||
        header->version != DWIRF_FULL_HISTORY_VERSION ||
        header->tuple_size != (uint32_t)Tuplesize[g] ||
        header->length != (uint32_t)Length ||
        header->entry_count != (uint32_t)(Length + 1)) {
        need_build = 1;
    }
    if (need_build) {
        header->magic = 0;
        header->version = DWIRF_FULL_HISTORY_VERSION;
        header->tuple_size = (uint32_t)Tuplesize[g];
        header->length = (uint32_t)Length;
        header->entry_count = (uint32_t)(Length + 1);
        DWIRF_build_full_history_map_entries(g, entries);
        msync(base, map_size, MS_SYNC);
        header->magic = DWIRF_FULL_HISTORY_MAGIC;
        msync(base, sizeof(*header), MS_SYNC);
    }
    flock(fd, LOCK_UN);
    close(fd);
    DWIRF_full_history_mmap_base[g] = base;
    DWIRF_full_history_mmap_size[g] = map_size;
    fprintf(stderr, "\nDW-IRF full history map g=%d path=%s size_bytes=%zu built=%s", g, path, map_size, need_build ? "yes" : "no");
    return entries;
}

static void DWIRF_advance_full_history_heads(int g, int upper_pos) {
    int pos;
    int code;
    double t0 = 0.0;
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_update_calls++;
        t0 = DWIRF_wall_time();
    }
    if (upper_pos > Length) upper_pos = Length;
    if (upper_pos <= DWIRF_full_history_scan_pos[g]) goto done;
    for (pos = DWIRF_full_history_scan_pos[g] + 1; pos <= upper_pos; pos++) {
        if (History[g][pos].location != pos) continue;
        code = History[g][pos].code;
        Tuplehash[g][code] = pos;
        DWIRF_inserted_positions[g]++;
    }
    DWIRF_full_history_scan_pos[g] = upper_pos;
    DWIRF_active_positions[g] = upper_pos;
    if (DWIRF_active_positions[g] > DWIRF_max_active_positions[g]) {
        DWIRF_max_active_positions[g] = DWIRF_active_positions[g];
    }
done:
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_update_seconds += DWIRF_wall_time() - t0;
    }
}

static void DWIRF_unlink_history_slot(int g, int slot) {
    int code;
    int cur;
    int prev;
    double t0 = 0.0;
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_unlink_calls++;
        t0 = DWIRF_wall_time();
    }
    if (slot <= 0 || slot >= Historysize[g]) goto done;
    if (History[g][slot].location == 0) goto done;
    code = History[g][slot].code;
    cur = Tuplehash[g][code];
    prev = 0;
    while (cur != 0) {
        if (cur == slot) {
            if (prev == 0) Tuplehash[g][code] = History[g][cur].previous;
            else History[g][prev].previous = History[g][cur].previous;
            History[g][slot].location = 0;
            History[g][slot].previous = 0;
            History[g][slot].code = 0;
            DWIRF_active_positions[g]--;
            DWIRF_removed_positions[g]++;
            goto done;
        }
        prev = cur;
        cur = History[g][cur].previous;
    }

    /* Defensive cleanup if a stale ring slot is active but no bucket points at it. */
    History[g][slot].location = 0;
    History[g][slot].previous = 0;
    History[g][slot].code = 0;
done:
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_unlink_seconds += DWIRF_wall_time() - t0;
    }
}

static void DWIRF_insert_history_position(int g, int pos) {
    int code;
    int slot;
    double t0 = 0.0;
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_insert_calls++;
        t0 = DWIRF_wall_time();
    }
    if (!DWIRF_encode_tuple_ending_at(pos, g, &code)) goto done;
    slot = (pos % (Historysize[g] - 1)) + 1;
    if (History[g][slot].location != 0) DWIRF_unlink_history_slot(g, slot);
    History[g][slot].location = pos;
    History[g][slot].code = code;
    History[g][slot].previous = Tuplehash[g][code];
    Tuplehash[g][code] = slot;
    DWIRF_active_positions[g]++;
    DWIRF_inserted_positions[g]++;
    if (DWIRF_active_positions[g] > DWIRF_max_active_positions[g]) {
        DWIRF_max_active_positions[g] = DWIRF_active_positions[g];
    }
done:
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_insert_seconds += DWIRF_wall_time() - t0;
    }
}

static void DWIRF_remove_history_position(int g, int pos) {
    int slot;
    double t0 = 0.0;
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_remove_calls++;
        t0 = DWIRF_wall_time();
    }
    if (pos < 1 || Historysize[g] <= 1) goto done;
    slot = (pos % (Historysize[g] - 1)) + 1;
    if (History[g][slot].location == pos) DWIRF_unlink_history_slot(g, slot);
done:
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_remove_seconds += DWIRF_wall_time() - t0;
    }
}

static void DWIRF_update_lagged_history(int g, int i) {
    int enter_pos;
    int exit_pos;
    double t0 = 0.0;
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_update_calls++;
        t0 = DWIRF_wall_time();
    }
    if (!DWIRF_tuple_is_windowed(g)) goto done;
    enter_pos = i - DWIRF_effective_lower_distance;
    exit_pos = i - (DWIRF_D + DWIRF_W) - 1;
    if (exit_pos >= 1) DWIRF_remove_history_position(g, exit_pos);
    if (enter_pos >= 1 && enter_pos < i) DWIRF_insert_history_position(g, enter_pos);
done:
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_history_update_seconds += DWIRF_wall_time() - t0;
    }
}

static void DWIRF_apply_interval_size(void) {
    int g;
    int h;
    int selected = 1;
    int best_h;
    int best_diff;
    struct distribution_parameters distparam;
    DWIRF_load_config();

    for (g = 1; g <= NTS; g++) {
        if (!DWIRF_tuple_is_enabled(g)) continue;
        best_h = 1;
        best_diff = abs(Intervals[g].size[1] - DWIRF_interval_size);
        for (h = 1; h <= Intervals[g].num_intervals; h++) {
            int diff = abs(Intervals[g].size[h] - DWIRF_interval_size);
            if (diff < best_diff) {
                best_diff = diff;
                best_h = h;
            }
        }
        if (best_diff == 0) {
            selected = best_h;
        } else {
            selected = best_h;
            fprintf(stderr,
                    "\nDW-IRF note: interval_size=%d is not a built-in IRF interval for tuple_index %d (%s). "
                    "RNKP/delta are recomputed; frequent_center_ratio reuses nearest built-in interval %d (size=%d). "
                    "TODO: calibrate frequent_center_ratio for custom DW-IRF interval sizes.\n",
                    DWIRF_interval_size, g, DWIRF_tuple_index_meaning(g),
                    best_h, Intervals[g].size[best_h]);
        }

        Intervals[g].size[1] = DWIRF_interval_size;
        distparam = distribution_k_run_sums_version4(Pmatch, Intervals[g].size[1], Tuplesize[g]);
        Intervals[g].RNKP[1] = distparam.exp - 1.65 * sqrt(distparam.var);
        Intervals[g].delta[1] = (int)floor(2.3 * sqrt(Pindel * Intervals[g].size[1]));
        Intervals[g].frequent_center_ratio[1] = Intervals[g].frequent_center_ratio[selected];
        Intervals[g].num_intervals = 1;
    }
}

static void DWIRF_print_history_stats(void) {
    int g;
    DWIRF_load_config();
    fprintf(stderr, "\nDW-IRF history statistics:");
    for (g = 1; g <= NTS; g++) {
        if (!DWIRF_tuple_is_windowed(g)) continue;
        fprintf(stderr,
                "\n  tuple_index %d (%s): inserted=%ld removed=%ld active=%ld max_active_history_positions=%ld expected_active_width~=%d rejected_debug_matches=%ld",
                g, DWIRF_tuple_index_meaning(g), DWIRF_inserted_positions[g],
                DWIRF_removed_positions[g], DWIRF_active_positions[g],
                DWIRF_max_active_positions[g], DWIRF_history_width,
                DWIRF_rejected_debug_matches[g]);
    }
    fprintf(stderr, "\n");
}

/*******************************************************************/
/****************** end DW-IRF distance window *********************/
/*******************************************************************/



/*******************************************************************/



/*******************************************************************/

/***************************** debugmessage function ***************/

/*******************************************************************/

//#define IRFDEBUG
//#define IRFDEBUG2
    
void doCriticalErrorAndQuit(const char *format, ... )	{ 

	va_list				argp;
	

	if (format==NULL) return;

	va_start(argp, format);
	
	vfprintf(stderr,format, argp); 
	fflush(stderr);

	va_end(argp);

	exit(-1);

}

/* end of added on 10/30/03 */

void debugerror(const char *format, ... )	{ 
	
	va_list				argp;
	

	if (format==NULL) return;

	va_start(argp, format);
	
	vfprintf(stderr,format, argp); 
	//vfprintf(Fptxt, format, argp); 
	fflush(stderr);
	//fflush(Fptxt);

	va_end(argp);

}
/*******************************************************************/
/**************************  init_index()  *************************/
/*******************************************************************/
void init_index(void)

{
  int i;

  /* index has 256 entries so that finding the entries for A, C, G and T */
  /* require no calculation */
  Index=(int *)scalloc(256,sizeof(int));
  memory_stats_print("\n init_index: requesting", 256 * sizeof(int) );
/*  if(Index==NULL){debugerror("\nInit_index: Out of memory!");exit(0);} */

  for (i=0; i<256; i++)
	Index[i]=-1;

  Index['A']=0;
  Index['C']=1;
  Index['G']=2;
  Index['T']=3;
}

/******************************************************************************************/
/* Added by Gelfand on 10/14/2004 to search for "similar" tuples that allow GT match      */
/* This function goes through all the codes that are SIMILAR in the scheme of Gs matching 
   Ts for RNA.
   Call it with a buffer containing integer codes of DNA letters and the size of the tuple.
   Call it "pow(2,N)-1" times where N is the number of Gs and Cs in the string, or it will
   go for the next iteration.
*/
int all_GT_tuple_codes(int *dnastring, int *dnastringOriginal, char *intcomp, int tuple) {

  int j,tp,rccode;

  /* find all matching tuples */
  tp = tuple-1;

  /* find G or T */
  for (; tp>=0; tp--)
      if (dnastringOriginal[tp]>1) break;
  dnastring[tp]-=2; // change to A or C


  /* binary addition simmulation */
  for (; tp>=0; tp--) {
    if ( dnastring[tp] <0 ) {

        dnastring[tp]+=4;  // change back to G or T

        /* don't carry the first caracter */
        if (tp==0) break;

        /* find the next G or T again */
        for (j=tp-1; j>=0; j--)
            if (dnastringOriginal[j]>1) break;

        /* if not found, quit */
        if (dnastringOriginal[j]<=1)
            break;

        /* change tp */
        tp=j+1;

        dnastring[tp-1]-=2; // change to A or C
        continue;  
    }
    break;
  }

  /* debug 
  for (j=0; j<tuple; j++)
      fprintf(stderr,"%d ",dnastring[j]);
  fprintf(stderr,"\n");*/

  /* calculate code */
  rccode=0;
  for (j=tuple-1;j>=0;j--) {
    rccode=rccode*4+Complement[intcomp[dnastring[j]]]; /* important to use it like that to make sure MR works ok */
  }

  return rccode;
}

/*******************************************************************/
/**************************  Init_rc_codes()  **********************/
/*******************************************************************/
/* added on 09/28/04 by Gelfand to speed up RC codes ***************/
void Init_rc_codes(void)

{
  int j,tp,tuple,s,code,rccode,k,simcode,ncodes,u,g;
  int p4t;
  char intcomp[4];
  int dnastring[20]; /* must be bigger then the largest tuple */
  int dnastringcopy[20];

  /* important to use it like that to make sure MR works ok */
  intcomp[0]='A';
  intcomp[1]='C';
  intcomp[2]='G';
  intcomp[3]='T';

  /* set RCcodes  */
  {
    RCcodes = (int *)scalloc(four_to_the[Tuplesize[NTS]],sizeof(int));
    memory_stats_print("\ninit_rc_codes: requesting", four_to_the[Tuplesize[NTS]] * sizeof(int) );
    //if(RCcodes==NULL){debugerror("\ninit_rc_codes: Out of memory!");exit(0);}


    /* Added by Gelfand on 10/14/2004 to search for "similar" tuples 
    that allow GT match      */
        for(g=1;g<=NTS;g++) {
	    /* G. Benson 12/27/22 fixed error sizeof(int) --> sizeof(int *) */
            RCcodesSimilar[g] = (int **)scalloc(four_to_the[Tuplesize[g]],sizeof(int *));
            memory_stats_print("\ninit_rc_codes: requesting", four_to_the[Tuplesize[g]] * sizeof(int) );
            //if(RCcodesSimilar[g]==NULL){debugerror("\ninit_rc_codes: Out of memory!");exit(0);}

#ifdef IRF_GT_MATCH_YES
            /* this part ensures the code will work when GTmatch is not selected are not present */
            if (!paramset.gtmatchyesno) {
#endif

                  /* set the arrays to -1 */
                      for (j=0; j<four_to_the[Tuplesize[g]]; j++) {
                            RCcodesSimilar[g][j] = (int*)scalloc(1,sizeof(int));
                            memory_stats_print("\ninit_rc_codes: requesting", 1 * sizeof(int) );
                            //if(RCcodesSimilar[g][j]==NULL){debugerror("\ninit_rc_codes: Out of memory!");exit(0);}
                            RCcodesSimilar[g][j][0]=-1;
                      }
#ifdef IRF_GT_MATCH_YES
            }
#endif
        }

    /* init integer string */
    tuple = Tuplesize[NTS];
    for (j=0; j<tuple; j++) 
        dnastring[j]=0;
    dnastring[j-1]=-1;    

    /* debug 
    fprintf(stderr,"\n"); */

	/* go through all compositions */
    p4t=four_to_the[tuple];
	for (j=0; j<p4t; j++) {

        tp = tuple-1;
        dnastring[tp]++;

	    /* binary addition simmulation */
	    for (; tp>0; tp--) {
		    if ( dnastring[tp] > 3 ) {dnastring[tp]=0; dnastring[tp-1]++; continue;  }
		    break;
	    }

        /* calculate code and rccode */
        code=0;
        for (s=0;s<tuple;s++) {
            code=code*4+dnastring[s]; 
        }
        rccode=0;
        for (s=tuple-1;s>=0;s--) {
            rccode=rccode*4+Complement[intcomp[dnastring[s]]]; /* important to use it like that to make sure MR works ok */
        }
        RCcodes[code]=rccode;


        /* debug 
        for (s=0;s<tuple;s++)
            fprintf(stderr,"%d ",dnastring[s]);
        fprintf(stderr,"   c: %d   rc: %d\n",code,rccode);
        */
    }

    /* debug 
    fprintf(stderr,"\n\n");
    */
		
  }

#ifdef IRF_GT_MATCH_YES

  /* Added by Gelfand on 10/14/2004 to search for "similar" tuples 
  that allow GT match      */
  if (paramset.gtmatchyesno) {

      /* now do the tables for smaller tuples */
      for(g=NTS;g>=1;g--)
      {

        /* init integer string */
        tuple = Tuplesize[g];
        for (j=0; j<tuple; j++) 
            dnastring[j]=0;
        dnastring[j-1]=-1;   


	    /* go through all compositions */
        p4t=four_to_the[tuple];
	    for (j=0; j<p4t; j++) {

            tp = tuple-1;
            dnastring[tp]++;

	        /* binary addition simmulation */
	        for (; tp>0; tp--) {
		        if ( dnastring[tp] > 3 ) {dnastring[tp]=0; dnastring[tp-1]++; continue;  }
		        break;
	        }

            /* calculate code and rccode */
            code=0;
            for (s=0;s<tuple;s++) {
                code=code*4+dnastring[s]; 
            }
            rccode=0;
            for (s=tuple-1;s>=0;s--) {
                rccode=rccode*4+Complement[intcomp[dnastring[s]]]; /* important to use it like that to make sure MR works ok */
            }


            memcpy(dnastringcopy,dnastring,sizeof(int)*tuple);
    
            /* calculate number of codes for this tuple, depends on the # of Gs and Cs */
            ncodes=0;
            for (k=0; k<tuple; k++) {
                if (dnastringcopy[k]>1) ncodes++;
            }
            ncodes = (int)pow(2,ncodes)-1;

            /* debug 
            fprintf(stderr,"\n\n");
            fprintf(stderr,"   code: %d   rcode: %d\n",code,rccode);
              for (u=0; u<tuple; u++)
                fprintf(stderr,"\t%d",dnastring[u]);
            fprintf(stderr,"\n\n");
            fprintf(stderr,"\tsimilar:\n"); */
            /* end debug */

            /* go through the codes and build the "GT similar" table */
            for (k=0;k<ncodes;k++) {

                simcode=all_GT_tuple_codes(dnastringcopy,dnastring,intcomp,tuple);

                { 

                    if (NULL==RCcodesSimilar[g][rccode]) {
                        RCcodesSimilar[g][rccode] = (int*)scalloc(ncodes+1,sizeof(int));
                        memory_stats_print("\ninit_rc_codes: requesting", (ncodes+1) * sizeof(int) );
                        //if(RCcodesSimilar[g][rccode]==NULL){debugerror("\ninit_rc_codes: Out of memory!");exit(0);}
                    }

                    RCcodesSimilar[g][rccode][k]=simcode;
                }   

                /* debug 
                for (u=0; u<tuple; u++)
                    fprintf(stderr,"\t%d ",dnastringcopy[u]);
                fprintf(stderr,"\n");
                fprintf(stderr,"\t\t%d:\t%d (%d)\n\n",k,simcode,RCcodesSimilar[g][rccode][k]); 
                 */
                /* end debug */
        

            }
            if (NULL!=RCcodesSimilar[g][rccode]) 
                RCcodesSimilar[g][rccode][k]=-1;
            else {
                RCcodesSimilar[g][rccode] = (int*)scalloc(1,sizeof(int));
                memory_stats_print("\ninit_rc_codes: requesting", 1 * sizeof(int) );
                //if(RCcodesSimilar[g][rccode]==NULL){debugerror("\ninit_rc_codes: Out of memory!");exit(0);}
                RCcodesSimilar[g][rccode][0]=-1;
            }


        } /* for (j=0; j<p4t; j++) {*/

      } /* end of for(g=NTS;g>=1;g--) */

  } /* end of if (paramset.gtmatchyesno) */

#endif

}


/*******************************************************************/
/**************************    init_sm()   *************************/
/*******************************************************************/
/* Only to be used with IRF_GT_MATCH_YES defined!!!                */
void init_sm(int match,int gtmatch, int mismatch)

{
  int i,j,*currint;

  /* SM has 256*w56 entries to map MATCH-MISMATCH matrix */
  SM=(int *)scalloc(256*256,sizeof(int));
  memory_stats_print("\n init_index: requesting", 256*256 * sizeof(int) );
//  if(SM==NULL){debugerror("\nInit_sm: Out of memory!");exit(0);}


  /* generate 256x256 into matrix */
  for(i=0,currint=SM;i<=255;i++)
  {
    for(j=0;j<=255;j++,currint++)
    {
        if(i==j) *currint=match;
        else *currint=mismatch;
    }
  }

  /* add the GT match  */
  /* Note that the second character is complemented!!! */
  SM['G'*256+'A']=gtmatch;
  SM['T'*256+'C']=gtmatch;

}

/*******************************************************************/
/**************************  init_complement()  ********************/
/***************** added 02-08-01 reverse complement ***************/
/*******************************************************************/

void init_complement(void)

{
  int i;

  /* complement has 256 entries so that finding the entries for A, C, G and T */
  /* require no calculation */
  Complement=(int *)scalloc(256,sizeof(int));
  memory_stats_print("\n init_complement: requesting", 256 * sizeof(int) );
  //if(Complement==NULL){debugerror("\nInit_complement: Out of memory!");exit(0);}

  for (i=0; i<256; i++)
	Complement[i]=-1;

  /* for mirror repeats */
  if (MRyesno) {
    Complement['A']=0;
    Complement['C']=1;
    Complement['G']=2;
    Complement['T']=3;
  } else {
    Complement['A']=3;
    Complement['C']=2;
    Complement['G']=1;
    Complement['T']=0;
  }

}

/*******************************************************************/
/**************************  Clear_Histories()  ********************/
/***************** added 02-08-29 ****************** ***************/
/*******************************************************************/

void Clear_Histories(void) {
	  
	  int g;

	  for(g=1;g<=NTS;g++)
	  {
		  if (!(DWIRF_tuple_is_windowed(g) && DWIRF_use_full_history_map)) {
		  	  memset( History[g], 0, sizeof(struct historyentry) * Historysize[g] );
		  }
		  memset(Tuplehash[g], 0,  four_to_the[Tuplesize[g]] * sizeof(int));
		  Nextfreehistoryindex[g]=1;  /* set all to 1 because 0 indicates */
		  /* Tuplehash points to nothing */
	  }
	  
}

/*******************************************************************/
/*******************  init_complement_ascii()   ********************/
/********** added 06-27-02 reverse complement ascii ****************/
/*******************************************************************/

void init_complement_ascii(void)

{
  /* complement has 256 entries so that finding the entries for A, C, G and T which are complement ascii values */
  /* require no calculation */
  int i;
  Complementascii=(char *)scalloc(256,sizeof(int));

  memory_stats_print("\n init_complement_ascii: requesting", 256 * sizeof(int) );
  //if(Complementascii==NULL){debugerror("\ninit_complement_ascii: Out of memory!");exit(0);}
  
  for (i=0; i<256; i++)
	Complementascii[i]=i;

  /* for mirror repeats */
  if (MRyesno) {
      Complementascii['A']='A';
      Complementascii['C']='C';
      Complementascii['G']='G';
      Complementascii['T']='T';
      Complementascii['a']='a';
      Complementascii['c']='c';
      Complementascii['g']='g';
      Complementascii['t']='t';
  } else {
      Complementascii['A']='T';
      Complementascii['C']='G';
      Complementascii['G']='C';
      Complementascii['T']='A';
      Complementascii['a']='t';
      Complementascii['c']='g';
      Complementascii['g']='c';
      Complementascii['t']='a';
  }

}

/*******************************************************************/
/************* InitTuplesizeTuplemaxdistance() *********************/
/*******************************************************************/

void InitTuplesizeTuplemaxdistance()
{

 
  //debugmessage("\ntuple sizes 0,4,5,7"); 
  Tuplemaxdistance[0]=0;
  Tuplemaxdistance[1]=154;
  Tuplemaxdistance[2]=813;
  Tuplemaxdistance[3]=14800;

  
  /* debugmessage("\ntuple distances 0, 29, 159, MAXDISTANCE");  */
}

/******************************************************************/
/************* InitK_RunsSumsAndRandomWalk()  *********************/
/*******************************************************************/

void InitK_RunsSumsAndRandomWalk() 
{
  int g;
  
  for(g=1;g<=NTS;g++)
  {
    /* K runs sums values */
    
    /* Random Walk values */
    Delta[g]=Intervals[g].delta[Intervals[g].num_intervals]; 
  }
}


/******************************************************************/
/**************************  process_sequence() ********************/
/************************02-08-01 reverse complement ***************/
/*******************************************************************/


void process_sequence(FASTASEQUENCE* pseq)
{
  
  char datstring[_MAX_PATH],txtstring[_MAX_PATH],htmlstring[_MAX_PATH],maskstring[_MAX_PATH],paramstring[_MAX_PATH],gtextra[20]="";
 
  int build_entire_code,g,badcharindex,found,progbarpos,percentincrease,onepercent,lastlocation/*, pfd=0*/,scoreIn,simCode,nsc;
  int mintuplesize,maxtuplesize;
  int code,y,i,h,d,j,z,zz,rccode,p,k,LJ;
  int index;
  int startforsecondalignment;
  int cindex;
  int intervalsize;
  int rnkp;
  int jtemp;
  int success_at_larger_interval_size;
	double frequent_center_ratio;
  char ltest;
  double  im3; /*debug, remove laters*/
  double dwirf_scan_start;
  double dwirf_output_start;
  double dwirf_process_start;
  double dwirf_t0;
  double dwirf_frontend_t0;
  double dwirf_tuple_loop_t0;
  double dwirf_simcode_t0;
  double dwirf_simcode_profile_tuple_t0;
  double dwirf_simcode_profile_walk_t0;
  int dwirf_simcode_profile_code;
  int dwirf_classlength_before_cap;
  int dwirf_classlength_after_cap;
  int dwirf_capped_score;
  int dwirf_alignin_stop_reason;
  int dwirf_alignin_hit_row_limit;
  int dwirf_alignin_final_row_index;
  int dwirf_alignin_final_maxrowscore;
  int dwirf_alignin_max_score_seen;
  int dwirf_alignin_refinement_attempted;
  int dwirf_alignin_refinement_success;
  int dwirf_alignin_refined_stop_reason;
  int dwirf_alignin_refined_final_row_index;
  int dwirf_alignin_refined_final_maxrowscore;
  int dwirf_alignin_refined_score;
  int dwirf_alignin_refined_classlength;
  int dwirf_alignin_rows_added_by_refinement;
  double dwirf_capped_alignin_time;
  double dwirf_full_alignin_time;
  int dwirf_full_score;
  long long dwirf_alignout_call_id;
  double dwirf_alignout_time;
  int dwirf_alignout_score;
  int dwirf_alignout_stop_reason;
  int dwirf_alignout_hit_row_limit;
  int dwirf_alignout_final_row_index;
  int dwirf_alignout_final_maxrowscore;
  int dwirf_alignout_max_score_seen;
  int dwirf_alignout_refinement_attempted;
  int dwirf_alignout_refinement_success;
  int dwirf_alignout_classlength;
  int dwirf_alignout_logged;
  int dwirf_report_left_start;
  int dwirf_report_left_end;
  int dwirf_report_right_start;
  int dwirf_report_right_end;
  int dwirf_report_arm_length;
  int dwirf_report_spacer_length;
  int dwirf_emit_report;
  long long dwirf_alignin_candidate_id;
  int dwirf_candidate_logged;
  struct DWIRF_support_summary dwirf_support_summary;
  struct DWIRF_alignment_summary dwirf_alignin_summary;
  struct DWIRF_alignment_summary dwirf_output_summary;
  
#ifdef IS_ALIGNMENT_PROFILER_ON
  /* alignment profiler */
	ClearAlignmentProfiler();
	AlignmentProfiler.sequenceStarted=time(NULL);
#endif


  dwirf_process_start = DWIRF_wall_time();
  DWIRF_current_chrom_name = pseq->name;

  /* generate the parameter string to be used in file names */
  sprintf(paramstring,"%d.%d.%d.%d.%d.%d.%d.%d",
		paramset.match,paramset.mismatch,paramset.indel,
		paramset.PM,paramset.PI,paramset.minscore,paramset.maxlength,paramset.maxloop);
  
  
  /* print the names of the files */
  sprintf(htmlstring,"%s.%s.html",paramset.outputprefix,paramstring);
  sprintf(txtstring ,"%s.%s.txt.html",paramset.outputprefix,paramstring);
  sprintf(datstring ,"%s.%s.dat",paramset.outputprefix,paramstring);
  sprintf(maskstring,"%s.%s.mask",paramset.outputprefix,paramstring);
  
 

  /* open files */
  Fpdat=fopen(datstring,"w");
		
 
if (!paramset.HTMLoff) {

  /* start html file */
  Fptxt=fopen(txtstring,"w");

  fprintf(Fptxt,"<HTML>");
  fprintf(Fptxt,"<HEAD>");
  fprintf(Fptxt,"<TITLE>%s</TITLE>",txtstring);
  fprintf(Fptxt,"</HEAD>");
  fprintf(Fptxt,"<BODY bgcolor=\"#FBF8BC\">");
  fprintf(Fptxt,"<PRE>");
  
  fprintf(Fptxt,"\nInverted Repeats Finder Program written by:");
  fprintf(Fptxt,"\n\n   Gary Benson, Yevgeniy Gelfand");
  fprintf(Fptxt,"\n      Bioinformatics Program");
  fprintf(Fptxt,"\n          Boston University");
  fprintf(Fptxt,"\n\nVersion %s", versionstring);
  fprintf(Fptxt,"\n\nPlease cite:\nP. E. Warburton, J. Giordano, F. Cheung, Y. Gelfand and G. Benson. \nInverted Repeat Structure of the Human Genome: The X-Chromosome \nContains a Preponderance of Large, Highly Homologous Inverted \nRepeats That Contain Testes Genes, \nGenome Research, 14:1861-1869, 2004. 10.1101/gr.2542904.\n");

  if (paramset.gtmatchyesno) 
      sprintf(gtextra," -gt %d", paramset.gtmatch);

  /*
  fprintf(Fptxt,"\n\nSequence: %s\n\nParameters: %d %d %d %d %d %d %d %d%s%s%s%s%s\n\n",
		pseq->name,paramset.match,paramset.mismatch,paramset.indel,
        paramset.PM,paramset.PI,paramset.minscore,paramset.maxlength,paramset.maxloop,paramset.datafile?" -d":"",paramset.maskedfile?" -m":"",paramset.flankingsequence?" -f":"",paramset.lowercase?" -l":"",paramset.mryesno?" -mr":"",gtextra);
  */
  fprintf(Fptxt,"\n\nSequence: %s\nParameters: %s\n",pseq->name,paramset.parameters);

  fprintf(Fptxt,"Length: %d",Length);
  fprintf(Fptxt,"\nACGTcount: A:%3.2f, C:%3.2f, G:%3.2f, T:%3.2f, N:%3.2f\n\n",
		(double)pseq->composition['A'-'A']/Length,
		(double)pseq->composition['C'-'A']/Length,
		(double)pseq->composition['G'-'A']/Length,
		(double)pseq->composition['T'-'A']/Length,
		1.0 - (double)(pseq->composition['A'-'A']+pseq->composition['C'-'A']+pseq->composition['G'-'A']+pseq->composition['T'-'A'])/Length);
}  
	
  /* start dat file */
  fprintf(Fpdat,"Inverted Repeats Finder Program written by:\n\n");
  fprintf(Fpdat,"Gary Benson\n");
  fprintf(Fpdat,"Bioinformatics Program\n");
  fprintf(Fpdat,"Boston University\n");
  fprintf(Fpdat,"Version %s\n", versionstring);
  

  /*
  fprintf(Fpdat,"\n\nSequence: %s\n\nParameters: %d %d %d %d %d %d %d %d%s%s%s%s%s\n\n",
		pseq->name,paramset.match,paramset.mismatch,paramset.indel,
		paramset.PM,paramset.PI,paramset.minscore,paramset.maxlength,paramset.maxloop,paramset.datafile?" -d":"",paramset.maskedfile?" -m":"",paramset.flankingsequence?" -f":"",paramset.lowercase?" -l":"",paramset.mryesno?" -mr":"",gtextra);
  */
  fprintf(Fpdat,"\n\nSequence: %s\n\n\nParameters: %s\n\n",pseq->name,paramset.parameters);
  fflush(Fpdat);
	
  /* clean all the datastructures */
  //ClearCenterlists();
  ClearCenterlists3();
  Clear_MaxMincenters3();
  Clear_Histories();
//  Clear_Tags();
  free_centerseenlist();
  DWIRF_load_config();
  mintuplesize=Tuplesize[1];
  maxtuplesize=Tuplesize[NTS];
	
	


  onepercent = Length/100;
  percentincrease = 0;
  progbarpos = 0;

  /* start processing */
  //debugmessage("\n\nProcess sequence");
  build_entire_code=1;
  dwirf_scan_start = DWIRF_wall_time();
  for(i=0;i<=Length;i++)   /* Sequence starts at 1, not zero */
  {
    if (DWIRF_runtime_limit_seconds > 0.0 && (i & 4095) == 0 &&
        DWIRF_wall_time() - dwirf_process_start >= DWIRF_runtime_limit_seconds) {
        DWIRF_runtime_limit_reached = 1;
        fprintf(stderr, "\nDW-IRF runtime limit reached after %.0f seconds at scan position %d.\n",
                DWIRF_runtime_limit_seconds, i);
        fflush(stderr);
        break;
    }

    /* if percent changed then set indicator */
    percentincrease++;
    if(percentincrease==onepercent)
    {
        percentincrease = 0;
        progbarpos++;
        paramset.percent = progbarpos;
        fprintf(stderr,"."); fflush(stderr);
    }

	/* adjust the running max and min centers */
	for(k=1;k<=NTS;k++)
		Update_Runningmaxmincenters3(i,k);
    DWIRF_struct_sample_active_centers(i);

    if((i==0)  /* before start of sequence or */
      ||(strchr("ACGT",Sequence[i])==NULL))  /* not one of A,C,G,T */
    {
      badcharindex=i;
      build_entire_code=1;
      /* find first good string of mintupsize characters */
      g=0;
      while((g<mintuplesize)&&(i<Length))
      {
        i++;
        /* adjust the running max and min centers */
		for(k=1;k<=NTS;k++)
		Update_Runningmaxmincenters3(i,k);
        if(strchr("ACGT",Sequence[i])==NULL)
        {
          badcharindex=i;
          g=0;
        }
        else g++;
      }
      if(g<mintuplesize) break;  /* i=Length and minimum tuple not found */
    }
    if(build_entire_code)
    {
      if (DWIRF_frontend_metrics_enabled) dwirf_frontend_t0 = DWIRF_wall_time();
      code=0;
      for(g=badcharindex+1;g<=i;g++)
      {
        code=code*4+Index[Sequence[g]]; 
				
        /* debugmessage("\nSequence[%d]=%c, Index=%d, code=%d",g,Sequence[g],Index[Sequence[g]],code);*/
      }

#ifdef old_stuff_nut_used_sdfasdfasdfasd      
      /* added 02-08-01 reverse complement code */
      rccode=0;
      for(g=i;g>=badcharindex+1;g--)
      {
        rccode=rccode*4+Complement[Sequence[g]];
        /* debugmessage("\nSequence[%d]=%c, Complement=%d, rccode=%d",g,Sequence[g],Complement[Sequence[g]],rccode); */
      }
      rccode=rccode*four_to_the[maxtuplesize-(i-badcharindex)];  /* must increase length of rccode when not as long as
      maxtuplesize */
#endif

      rccode=RCcodes[code]; /* added by Gelfand on 09/28/04 */


      if(i-badcharindex>=maxtuplesize){build_entire_code=0;}
      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_tuple_code_update_seconds += DWIRF_wall_time() - dwirf_frontend_t0;
      }

    }
		
    else
    {
      if (DWIRF_frontend_metrics_enabled) dwirf_frontend_t0 = DWIRF_wall_time();
      code=(code%four_to_the[Tuplesize[NTS]-1])*4+Index[Sequence[i]];
      
#ifdef old_stuff_nut_used_sdfasdfasdfasd 
      /* added 02-08-01 reverse complement code */
      rccode=(rccode/4)+(four_to_the[Tuplesize[NTS]-1]*Complement[Sequence[i]]);
#endif

      rccode=RCcodes[code]; /* added by Gelfand on 09/28/04 */
      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_tuple_code_update_seconds += DWIRF_wall_time() - dwirf_frontend_t0;
      }


    }
    if (DWIRF_frontend_metrics_enabled) dwirf_frontend_t0 = DWIRF_wall_time();
    Tuplecode[NTS]=code;
    /* debugmessage("\nTuplecode[%d] %d\n",NTS,Tuplecode[NTS]);*/
    /* added 02-08-01 reverse complement code */
    Tuplerccode[NTS]=rccode;
    /* debugmessage("\nTuplerccode[%d] %d\n",NTS,Tuplerccode[NTS]); */
    
    for(h=NTS-1;h>=1;h--)
    {
      Tuplecode[h]=code%four_to_the[Tuplesize[h]];
      /* debugmessage("\nTuplecode[%d] %d\n",h,Tuplecode[h]); */
      
      /* added 02-08-01 reverse complement code */
      Tuplerccode[h]=rccode/four_to_the[Tuplesize[NTS]-Tuplesize[h]];
      /* debugmessage("\nTuplerccode[%d] %d\n",h,Tuplerccode[h]);*/
    }
    if (DWIRF_frontend_metrics_enabled) {
        DWIRF_prof_tuple_code_update_seconds += DWIRF_wall_time() - dwirf_frontend_t0;
    }
    
    /* test that tuplecodes are being processed correctly */
    /*
	debugmessage("\n\n i=  %d",i);
		//if (i==2000) exit(0);
		
    debugmessage("\n   tupsize index           code                 rccode");
    for(h=1;h<=NTS;h++)
    {
      // debugmessage("\nTuplecode[%d] %d\n",h,Tuplecode[h]);
      debugmessage("\n        %d          ",h);
      for(g=1;g<=Tuplesize[NTS]-Tuplesize[h];g++){ debugmessage("  ");}
      prntcode=Tuplecode[h];
      for(g=1;g<=Tuplesize[h];g++)
      {
        debugmessage("%d ",prntcode/four_to_the[Tuplesize[h]-g]);
        prntcode=prntcode%four_to_the[Tuplesize[h]-g];
      }
      
      // debugmessage("\nTuplerccode[%d] %d\n",h,Tuplerccode[h]); 
      debugmessage("          ");
      for(g=1;g<=Tuplesize[NTS]-Tuplesize[h];g++){ debugmessage("  ");}
      prntcode=Tuplerccode[h];
      for(g=1;g<=Tuplesize[h];g++)
      {
        debugmessage("%d ",prntcode/four_to_the[Tuplesize[h]-g]);
        prntcode=prntcode%four_to_the[Tuplesize[h]-g];
      }
    }
    debugmessage("\n");
    */
    /* process index i using all the tuplesizes */
//    fprintf(stderr,"\ni=%d",i);
    


    g=1;
    ltest = Sequence[i+1]; /* for the "look ahead character test", Gelfand */
    while((g<=NTS)&&(i-badcharindex>=Tuplesize[g])) /* check for valid tuple */
    {
      if (DWIRF_simcode_metrics_enabled)
          dwirf_simcode_profile_tuple_t0 = DWIRF_wall_time();
      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_tuple_processing_calls++;
          dwirf_tuple_loop_t0 = DWIRF_wall_time();
      }
			
      
      if (!DWIRF_tuple_is_enabled(g)) {
          if (DWIRF_frontend_metrics_enabled) {
              DWIRF_prof_tuple_processing_seconds += DWIRF_wall_time() - dwirf_tuple_loop_t0;
          }
          g++;
          continue;
      }

      if (DWIRF_tuple_is_windowed(g)) {
          /*
             DW-IRF optimized history: at scan position i, insert only the
             tuple that has just entered the admissible distance window and
             delete the tuple that just exited it.  Tuplehash/History still
             expose IRF's original linked-bucket interface to the center and
             elongation logic below.
          */
          if (DWIRF_use_full_history_map) {
              DWIRF_advance_full_history_heads(g, i - DWIRF_effective_lower_distance);
          } else {
              DWIRF_update_lagged_history(g, i);
          }
          y = 0;
      } else {
      h=Nextfreehistoryindex[g];      /* next free index in history list */
      j=h+1;                          /* advance next free index         */
      if(j>=Historysize[g]) j=1;      /* we use a circular history list  */
      
			/*  if((History[g][j].location!=0)   if the next entry has already been used  */
      /*  &&(j==Tuplehash[g][History[g][j].code]))  check Tuplehash. If it still */
			/* Tuplehash[g][History[g][j].code]=0;   points here, zero it out.     */
      
			
			
			
			
      if(History[g][j].location!=0)                /* if the next entry has already been used  */
			{
				if(j==Tuplehash[g][History[g][j].code])    /* check Tuplehash. If it still */
					Tuplehash[g][History[g][j].code]=0;         /* points here, zero it out.     */
				else                                        /* otherwise, scan through list and find */
				{                                                                                                                                                             
					/* entry that points to j and make it point */
					jtemp=Tuplehash[g][History[g][j].code];   /*to zero */
					while((jtemp!=j)&&(jtemp!=0))             /* exits loop either after pointer to entry j */
					{                                                                                                                                                           
						/* is cleared or finds zero pointer */
						if(History[g][jtemp].previous==j)
						{
							History[g][jtemp].previous=0;
							jtemp=0;
						}
						else jtemp=History[g][jtemp].previous;
					}
					
				}  
				
			}  
			
  	  Nextfreehistoryindex[g]=j;      /* store next free index */

															
			y=Tuplehash[g][Tuplecode[g]]; /* index in history list of last
      occurrence of code */
			
         


      /* move BEFORE the z extraction. Gelfand, 11/10/04 */
      Tuplehash[g][Tuplecode[g]]=h;   /* store index of current tuple   */
      History[g][h].location=i;       /* store info about current tuple */
      History[g][h].previous=y;
      History[g][h].code=Tuplecode[g];
      }
            
      /* added 02-08-01                                     */
      /* for inverted repeats, z is index in history        */
      /* of last occurrence of reverse complement of code   */
      //z=Tuplehash[g][Tuplerccode[g]]; /* index in history list of last occurrence of reverse complement code */
	  

   /* added on 10/14/04 by Gelfand to for GTmatch tuple checking */
   simCode = Tuplerccode[g];
   for (nsc=-1; simCode!=-1; simCode=RCcodesSimilar[g][Tuplerccode[g]][nsc]) {
      dwirf_simcode_profile_code = (simCode >= 0 && simCode < DWIRF_SIMCODE_PROFILE_CODE_COUNT) ? simCode : -1;
      if (DWIRF_simcode_metrics_enabled)
          dwirf_simcode_profile_walk_t0 = DWIRF_wall_time();
      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_simcode_walk_calls++;
          dwirf_simcode_t0 = DWIRF_wall_time();
      }

       //debug
     /*     if (nsc==-1) fprintf(stderr,"\nRegular! %d ",simCode);
          else fprintf(stderr,"\nSimcode! %d",simCode);
              fflush(stderr);
      */

//       {
//           fprintf(stderr,"g=%d, Tuplesize[g]=%d, simCode=%d, four_to_the[Tuplesize[g]=%d\n",g, Tuplesize[g], simCode, four_to_the[Tuplesize[g]]);
//           exit(1);
//       }

      z=Tuplehash[g][simCode];




      /* following modified 02-08-01        */
      /* includes while loop                */
      /* reverse complement                 */
      zz=0;        /* zz holds entry which points to z */
      /* if Tuplehash points to z, zz=0   */
      /* debugmessage("\nz:%3d   zz:%3d",z,zz); */      
      while(z!=0)
      {


        d=i-History[g][z].location; /* d=distance between matching tuples */
        DWIRF_prof_tuple_matches_visited++;
        if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0) {
            DWIRF_simcode_nodes_visited_total++;
            DWIRF_simcode_nodes_visited[dwirf_simcode_profile_code]++;
            if (d < DWIRF_effective_lower_distance) {
                DWIRF_simcode_nodes_rejected_too_close_total++;
                DWIRF_simcode_nodes_rejected_too_close[dwirf_simcode_profile_code]++;
            } else if (d > DWIRF_D + DWIRF_W) {
                DWIRF_simcode_nodes_rejected_too_far_total++;
                DWIRF_simcode_nodes_rejected_too_far[dwirf_simcode_profile_code]++;
            }
        }
                                    /** note that d must be at least as large as one tuple so that the tuples are
                                    not overlapping
        **/
        lastlocation = i - d - Tuplesize[g]; /* need for LookAhead and GTMatch detection, Gelfand 11/18/2004 */
     	
		//fprintf(stderr,"i: %d     y: %d     z: %d     d: %d   g:  %d    Tuplecode[g]: %d    Tuplerccode[g]:  %d    History[g][j].location: %d   History[g][j].code:  %d\n",i,y,z,d,g, Tuplecode[g],Tuplerccode[g],History[g][j].location,History[g][j].code);
			
        /*fprintf(stderr,"\n    Matching Tuples:  tuplesize index:%d  last reverse complement index:%d  distance:%d"
          ,g,History[g][z].location,d); */

        if((DWIRF_tuple_is_windowed(g) && DWIRF_use_full_history_map && d > DWIRF_D + DWIRF_W) ||
           ((!DWIRF_tuple_is_windowed(g)) && d>Tuplemaxdistance[g]))   /* if d exceeds Tuplemaxdistance, then  */
        {                           /* make the previous location 0.        */
          if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0) {
              DWIRF_simcode_breaks_after_old_window_total++;
              DWIRF_simcode_breaks_after_old_window[dwirf_simcode_profile_code]++;
          }
          /* We are no longer interested in the z */
          //debugmessage("\n     !distance between tuples exceeds Tuplemaxdistance[%d]: %d!",g,Tuplemaxdistance[g]);
          if(DWIRF_tuple_is_windowed(g) && DWIRF_use_full_history_map) {
              z=0;
          } else if(zz==0) {
              
                /* Gelfand, 11/10/04 */
                /* NOTE: it appears code and rccode can be the same. But it does not seem to be a problem */

                Tuplehash[g][simCode]=0; /* if no previous z, reset tuplehash         */

          } else History[g][zz].previous=0;           /* else zero history pointer at zz.          */
          /* Entry at z will be zeroed out when reused */ 
          z=0;                      /* set z to zero to stop while loop */
        } 
        else if (d<Tuplesize[g])  /* if d is too small, tuple and reverse complement overlap */
        {
          //debugmessage("\n     !tuple and reverse complement overlap!");
          zz=z;
          z=History[g][z].previous; /* get next matching tuple */
        }
        else /* process tuple */
        {


		  

          zz=z;
          z=History[g][z].previous; /* get next matching tuple */   /*******stopped here 02-08-01 *******/
					
					//if (g==1) fprintf(stderr,"\nzz=%d  z=%d  d=%d  locationOfZ: %d \n",zz,z,d,History[g][z].location);
          /* DW-IRF lagged history should only contain admissible distances.
             Keep this defensive check for debug/off-by-one validation. */
          if (!DWIRF_distance_allowed(g, d)) {
              DWIRF_rejected_debug_matches[g]++;
              if (DWIRF_debug_history) {
                  fprintf(stderr,
                          "\nDW-IRF debug: rejected stale match g=%d i=%d previous=%d d=%d expected=[%d,%d]",
                          g, i, History[g][zz].location, d, DWIRF_D - DWIRF_W, DWIRF_D + DWIRF_W);
              }
              continue;
          }
          DWIRF_prof_tuple_matches_accepted++;
          if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0) {
              DWIRF_simcode_nodes_in_D_window++;
              DWIRF_simcode_nodes_in_window[dwirf_simcode_profile_code]++;
          }

          /* process */
          

          /* calculate correct Center index */
          index=2*i-d-Tuplesize[g]+1; /* index is true center times 2 to avoid 1/2 values */
          
          /* calculate entry in circular list for center index */
          cindex=index%Centerlistsize[g];
          
          //debugmessage("\n     Center[%d][%d].end_of_list:%d",g,cindex,Center[g][cindex].end_of_list);
          /* add tuple to Center[g][cindex] */
          /*debugmessage("\n      add tuple match i:%d  true centerindex:%d  cindex:%d  Tuplesize:%d  tuplesize index:%d",
            i, index, cindex, Tuplesize[g], g);
			*/		
		              
           
              //if ((Sequence[i]=='G' && ((simCode/four_to_the[Tuplesize[g]-1])==0)) || (Sequence[i]=='T' && ((simCode/four_to_the[Tuplesize[g]-1])==1)))							
              //if ((Sequence[i]=='G' && Sequence[rcloc=(History[g][zz].location-Tuplesize[g]+1)]=='T') || (Sequence[i]=='T' && Sequence[rcloc]=='G')) {							
              //    
              //    add_tuple_match_to_Center3(i,Tuplesize[g],index,g,cindex, rcloc, GTDetectMatch ); 
              //} else */



//          add_tuple_match_to_Center(i,Tuplesize[g],index,g,cindex,z,y);
          //add_tuple_match_to_Center2(i,Tuplesize[g],index,g,cindex);

          DWIRF_prof_add_tuple_match_to_center3_calls++;
          if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0)
              DWIRF_simcode_add_tuple_match_calls[dwirf_simcode_profile_code]++;
          add_tuple_match_to_Center3(i,Tuplesize[g],index,g,cindex, Gtmatchyesno ? (lastlocation + 1) : 0 );


					
									
          /*debugmessage("\n         after add_tuple_match Center[%d][%d].end_of_list: %d",
            g,cindex,Center[g][cindex].end_of_list);        */
					
          /* print for testing purposes */
          //PrintCenterMatchlist(g,cindex);


          /* Check if the next character also matches, if yes, we will pick it up on the next try, leave for now */
          /* Changed in v3.02 */
          /* Two changes are made to this code, Gelfand, July 14, 2004 */
          /* a. Forgot that complemented sequence was completely uppercased, therefore I cannot use it to predict 
                value of the next tuple. Using first sequence now.
             b. Now checking if Tuplemaxdistance[g] is not exceeded, otherwise the tuple will nevel be tested.
          */
          if (paramset.la && lastlocation>=1 && (ltest == Complementascii[Sequence[lastlocation]]) && Index[ltest]!=-1 && (Tuplemaxdistance[g] > (d+Tuplesize[g]))) {
              //Center3[g][cindex].waitingToAlign = 1;
              continue;
          }

									
          /* using intervals to test the criteria after a match is found */
          h=Intervals[g].num_intervals;
          success_at_larger_interval_size=0;  /* prevents redundant alignment if IR already found with larger interval */
          while((h>=1)&&(!success_at_larger_interval_size))
          {
              
              intervalsize=Intervals[g].size[h];
              
     
              /* debugmessage("\n           Tuplesize index: %d  Interval index: %d  Interval size: %d",
              g,h,intervalsize);*/
              
              rnkp=Intervals[g].RNKP[h];
              frequent_center_ratio=Intervals[g].frequent_center_ratio[h];
              /* restrict testing to those matches which are far enough from */
              /* the center to have enough matches to meet the RNKP criteria */
              /* suggestion, at least 75% of the RNKP criteria               */
              /* this assumes that the RNKP criteria is satisfied by one long */
              /* run of matches                                               */
              /* if(i-(index/2)>=rnkp*.75)*/ /* index is center*2 *//* must redo this
              to get interval correct */
              
              /* see if interval size is too large, that is, the position in the sequence 
              is too close to the center to meet the rnkp criterion for this interval size */
              
              if((2*i-index>=rnkp*2)
                  &&((im3=intervalmatches3(i,g,cindex,h))>=
                  frequent_center_ratio*rnkp*DWIRF_center_threshold_multiplier)) /* test changed by Gary Benson 8/2003 
                                               to reflect lowest ratio of most frequent center tuple matches to RNKP value 
                                               in 95% of simulation trials */
                                               /*.3*rnkp))*/ /* test added by Gary Benson 12/05/02 */
                                               /* requires a minimum number of matches in center */ 
            { 
//							if(TestIntervalCriteria3(g,index,intervalsize,h,i)) {
//							if(TestIntervalCriteria4(g,index,h,i)) {


// test to find something not being passed by TestIntervalCriteria34
/*
if ((i==120354) && (g==2) && (h==1) && (index==240197)) {
        
                                                // we must run TestIntervalCriteria34(g,index,h,i) anyway
                                                // to fill the values correctly and move the lo and hi interval pointers 
                                                TestIntervalCriteria34(g,index,h,i);

                                                // to view the center info, Gelfand, 07/30.2004 
                                                fprintf(stderr,"\n:i = %d", i);
                                                fprintf(stderr,"\n:index = %d", index);
                                                fprintf(stderr,"\n tupleindex: %d",TestMaxIntervalSum.tupleindex);
                                                fprintf(stderr,"\n intervalindex: %d",TestMaxIntervalSum.intervalindex);
                                                fprintf(stderr,"\n matches_in_interval: %d",TestMaxIntervalSum.matches_in_interval);
                                                fprintf(stderr,"\n lowcenter: %d",TestMaxIntervalSum.lowcenter);
                                                fprintf(stderr,"\n highcenter: %d",TestMaxIntervalSum.highcenter);
                                                fprintf(stderr,"\n testcenter: %d",TestMaxIntervalSum.testcenter);
                                                fprintf(stderr,"\n im3: %d",im3);
                                                fprintf(stderr,"\n frequent_center_ratio*rnkp: %.4lf\n",frequent_center_ratio*rnkp);
                                                
}
*/  

							if(TestIntervalCriteria34(g,index,h,i)) {
								if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0)
									DWIRF_simcode_interval_passes[dwirf_simcode_profile_code]++;
								


                                
                            

								
								Classlength=i-index/2;
								
                                /*
                                if (Center3[g][cindex].waitingToAlign) {
                                    
                                    Center3[g][cindex].waitingToAlign = 0;
                                    found = 0;
                                } else
                                */

									int dwirf_pre_centerseen_found = 0;
									int dwirf_pre_centerseen_reason = 0;
									int dwirf_pre_centerseen_entry_center = -1;
									int dwirf_pre_centerseen_entry_rightstart = -1;
									int dwirf_pre_centerseen_entry_rightend = -1;
									int dwirf_pre_centerseen_entry_delta = -1;
									int dwirf_pre_centerseen_entry_g = -1;
									int dwirf_pre_centerseen_entry_h = -1;
									/* check if this center has already been processed */
									if (DWIRF_shared_cache_enabled()) {
										DWIRF_shared_filter_alignin_before++;
										found = DWIRF_shared_strict_prealign_hit(index,i);
										dwirf_pre_centerseen_found = found;
										dwirf_pre_centerseen_reason = 0;
									} else {
										dwirf_t0 = DWIRF_wall_time();
										found=search_for_center_match_in_centerseenlist(index,i,g,h);
										DWIRF_prof_centerseen_seconds += DWIRF_wall_time() - dwirf_t0;
										if (found) DWIRF_prof_centerseen_hits++;
										else DWIRF_prof_centerseen_misses++;
										dwirf_pre_centerseen_found = found;
										dwirf_pre_centerseen_reason = DWIRF_centerseen_last_reason;
										dwirf_pre_centerseen_entry_center = DWIRF_centerseen_last_entry_center;
										dwirf_pre_centerseen_entry_rightstart = DWIRF_centerseen_last_entry_rightstart;
										dwirf_pre_centerseen_entry_rightend = DWIRF_centerseen_last_entry_rightend;
										dwirf_pre_centerseen_entry_delta = DWIRF_centerseen_last_entry_delta;
										dwirf_pre_centerseen_entry_g = DWIRF_centerseen_last_entry_g;
										dwirf_pre_centerseen_entry_h = DWIRF_centerseen_last_entry_h;
										if (found) DWIRF_prealign_skip_normal_radius++;
									}
								

								if (!found) {
									DWIRF_log_center_pass(g,h,i,History[g][zz].location,d,index,intervalsize,rnkp,frequent_center_ratio,im3);
									if (DWIRF_center_only) {
										add_to_centerseenlist(index,i,i,im3,g,h);
										success_at_larger_interval_size=1;
										continue;
									}
									dwirf_t0 = DWIRF_wall_time();
									found = DWIRF_rejected_center_cache_hit(g,index,i);
									DWIRF_prof_rejected_cache_lookup_seconds += DWIRF_wall_time() - dwirf_t0;
									if (found) {
										DWIRF_rejected_center_cache_skips++;
										success_at_larger_interval_size=1;
										continue;
									}
									if (DWIRF_post_alignout_dup_cache_hit(g,h,index,i)) {
										DWIRF_prealign_skip_dup_cache++;
										DWIRF_stage_sample(DWIRF_STAGE_DUPCACHE_SKIP, i, index,
											-1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
											-1, -1, -1, -1, -1, -1, -1, -1, -1,
											0, 0, 0);
										success_at_larger_interval_size=1;
										continue;
									}
									if (DWIRF_shared_cache_enabled()) {
										if (DWIRF_shared_chain_radius_hit(index,i)) {
											success_at_larger_interval_size=1;
											continue;
										}
										DWIRF_shared_filter_alignin_after++;
									} else {
										if (DWIRF_adaptive_prealign_chain_hit(index,i,NULL)) {
											success_at_larger_interval_size=1;
											continue;
										}
									}

#ifdef IS_ALIGNMENT_PROFILER_ON
	/* alignment profiler */
	AlignmentProfiler.cellsTemp=0;
#endif

									/* try to align in starting from outside */
									Maxscore=0;
									ECstart= index - i;
									EC=SequenceComplement+ECstart;
									dwirf_classlength_before_cap = Classlength;
									dwirf_classlength_after_cap = DWIRF_cap_classlength_for_alignin(g);
									DWIRF_prof_alignin_classlength_total_before += dwirf_classlength_before_cap;
									DWIRF_prof_alignin_classlength_total_after += dwirf_classlength_after_cap;
									if (dwirf_classlength_before_cap > DWIRF_prof_alignin_classlength_max_before) DWIRF_prof_alignin_classlength_max_before = dwirf_classlength_before_cap;
									if (dwirf_classlength_after_cap > DWIRF_prof_alignin_classlength_max_after) DWIRF_prof_alignin_classlength_max_after = dwirf_classlength_after_cap;
									dwirf_alignin_candidate_id = ++DWIRF_alignin_candidate_id;
									dwirf_candidate_logged = 0;
									dwirf_alignin_refinement_attempted = 0;
									dwirf_alignin_refinement_success = 0;
									dwirf_alignin_refined_stop_reason = 0;
									dwirf_alignin_refined_final_row_index = 0;
									dwirf_alignin_refined_final_maxrowscore = 0;
									dwirf_alignin_refined_score = 0;
										dwirf_alignin_refined_classlength = 0;
										dwirf_alignin_rows_added_by_refinement = 0;
										memset(&dwirf_alignin_summary, 0, sizeof(dwirf_alignin_summary));
										DWIRF_support_summary_for_center(g,cindex,h,i,&dwirf_support_summary);
										dwirf_alignout_time = 0.0;
										Classlength = dwirf_classlength_after_cap;
									DWIRF_alignment_row_limit = DWIRF_cap_inward_alignment ? dwirf_classlength_after_cap : 0;
									DWIRF_prof_alignin_calls++;
									if (DWIRF_struct_metrics_enabled && Tuplecode[g] >= 0 && Tuplecode[g] < DWIRF_STRUCT_TUPLE_CODE_COUNT)
										DWIRF_struct_tuple_alignin[Tuplecode[g]]++;
									if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0)
										DWIRF_simcode_alignin_calls[dwirf_simcode_profile_code]++;
									dwirf_t0 = DWIRF_wall_time();
									narrowbandwrap( index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
									dwirf_capped_alignin_time = DWIRF_wall_time() - dwirf_t0;
									DWIRF_prof_alignin_seconds += dwirf_capped_alignin_time;
									dwirf_alignin_stop_reason = DWIRF_last_stop_reason;
									dwirf_alignin_hit_row_limit = DWIRF_last_hit_row_limit;
									dwirf_alignin_final_row_index = DWIRF_last_final_row_index;
									dwirf_alignin_final_maxrowscore = DWIRF_last_final_maxrowscore;
									dwirf_alignin_max_score_seen = DWIRF_last_max_score_seen;
									DWIRF_alignment_row_limit = 0;
									Classlength = dwirf_classlength_before_cap;
									dwirf_capped_score = Maxscore;
									if (dwirf_capped_score >= Reportmin) {
										DWIRF_prof_capped_alignin_score_passes++;
										if (dwirf_alignin_stop_reason == DWIRF_STOP_ROW_LIMIT) {
											DWIRF_prof_capped_alignin_rowlimit_score_passes++;
										}
									}
									if (DWIRF_selective_refinement &&
										DWIRF_refine_inward_on_cap &&
										!DWIRF_refine_require_capped_success &&
										dwirf_alignin_stop_reason == DWIRF_STOP_ROW_LIMIT &&
										dwirf_alignin_final_maxrowscore >= DWIRF_refine_min_terminal_rowscore &&
										(!DWIRF_refine_require_final_score_positive || dwirf_capped_score > 0)) {
										int dwirf_refine_row_limit = DWIRF_refinement_cap_rows;
										dwirf_alignin_refinement_attempted = 1;
										DWIRF_prof_alignin_refinements_attempted++;
										Maxscore = 0;
										ECstart = index - i;
										EC = SequenceComplement + ECstart;
										Classlength = dwirf_classlength_before_cap;
										DWIRF_alignment_row_limit = dwirf_refine_row_limit;
										dwirf_t0 = DWIRF_wall_time();
										narrowbandwrap(index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
										dwirf_full_alignin_time = DWIRF_wall_time() - dwirf_t0;
										DWIRF_prof_alignin_refinement_seconds += dwirf_full_alignin_time;
										DWIRF_alignment_row_limit = 0;
										dwirf_alignin_refined_stop_reason = DWIRF_last_stop_reason;
										dwirf_alignin_refined_final_row_index = DWIRF_last_final_row_index;
										dwirf_alignin_refined_final_maxrowscore = DWIRF_last_final_maxrowscore;
										dwirf_alignin_refined_score = Maxscore;
										dwirf_alignin_refined_classlength = (dwirf_refine_row_limit > 0) ? dwirf_refine_row_limit : dwirf_classlength_before_cap;
										dwirf_alignin_rows_added_by_refinement = DWIRF_last_final_row_index - dwirf_alignin_final_row_index;
										if (Maxscore >= Reportmin) {
											dwirf_alignin_refinement_success = 1;
											DWIRF_prof_alignin_refinements_successful++;
											dwirf_capped_score = Maxscore;
											dwirf_classlength_after_cap = dwirf_alignin_refined_classlength;
											dwirf_alignin_stop_reason = dwirf_alignin_refined_stop_reason;
											dwirf_alignin_hit_row_limit = DWIRF_last_hit_row_limit;
											dwirf_alignin_final_row_index = DWIRF_last_final_row_index;
											dwirf_alignin_final_maxrowscore = DWIRF_last_final_maxrowscore;
											dwirf_alignin_max_score_seen = DWIRF_last_max_score_seen;
										} else {
											Maxscore = 0;
											ECstart = index - i;
											EC = SequenceComplement + ECstart;
											Classlength = DWIRF_cap_classlength_for_alignin(g);
											DWIRF_alignment_row_limit = DWIRF_cap_inward_alignment ? Classlength : 0;
											narrowbandwrap(index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
											DWIRF_alignment_row_limit = 0;
											dwirf_capped_score = Maxscore;
										}
										Classlength = dwirf_classlength_before_cap;
									}
									
									
									//debugmessage("\nindex: %d  i: %d  Classlength: %d\n\n", index, i, Classlength);
									//exit(0);
									
									/* This test is redundant because the narrowbandwrap function above should not have even
									been called if the were so little matches. But let's just make sure we have at least 
									5 matches, else output an error. This should never happen.
									*/
									//if (Maxscore>=Alpha*5) {
									if (Maxscore>=Reportmin) {
										/*
										 * C2 means "Mode A candidate acceptance, then boundary refinement".
										 * Preserve the capped pass-through gate before optional refinement so
										 * refined inward boundaries cannot perturb later center discovery into
										 * an uncapped-like trajectory.
										 */
										if (DWIRF_selective_refinement &&
											DWIRF_refine_inward_on_cap &&
											DWIRF_refine_require_capped_success &&
											DWIRF_c2_preserve_capped_gate) {
											add_to_centerseenlist(index,i,i,dwirf_capped_score,g,h);
											DWIRF_prof_c2_preserved_capped_gate_centers++;
										}
										if (DWIRF_selective_refinement &&
											DWIRF_refine_inward_on_cap &&
											DWIRF_refine_require_capped_success &&
											dwirf_alignin_stop_reason == DWIRF_STOP_ROW_LIMIT &&
											dwirf_alignin_final_maxrowscore >= DWIRF_refine_min_terminal_rowscore &&
											(!DWIRF_refine_require_final_score_positive || dwirf_capped_score > 0)) {
											int dwirf_refine_row_limit = DWIRF_refinement_cap_rows;
											DWIRF_prof_success_gated_refinement_eligible++;
											dwirf_alignin_refinement_attempted = 1;
											DWIRF_prof_alignin_refinements_attempted++;
											Maxscore = 0;
											ECstart = index - i;
											EC = SequenceComplement + ECstart;
											Classlength = dwirf_classlength_before_cap;
											DWIRF_alignment_row_limit = dwirf_refine_row_limit;
											dwirf_t0 = DWIRF_wall_time();
											narrowbandwrap(index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
											dwirf_full_alignin_time = DWIRF_wall_time() - dwirf_t0;
											DWIRF_prof_alignin_refinement_seconds += dwirf_full_alignin_time;
											DWIRF_alignment_row_limit = 0;
											dwirf_alignin_refined_stop_reason = DWIRF_last_stop_reason;
											dwirf_alignin_refined_final_row_index = DWIRF_last_final_row_index;
											dwirf_alignin_refined_final_maxrowscore = DWIRF_last_final_maxrowscore;
											dwirf_alignin_refined_score = Maxscore;
											dwirf_alignin_refined_classlength = (dwirf_refine_row_limit > 0) ? dwirf_refine_row_limit : dwirf_classlength_before_cap;
											dwirf_alignin_rows_added_by_refinement = DWIRF_last_final_row_index - dwirf_alignin_final_row_index;
											if (Maxscore >= Reportmin) {
												dwirf_alignin_refinement_success = 1;
												DWIRF_prof_alignin_refinements_successful++;
												dwirf_capped_score = Maxscore;
												dwirf_classlength_after_cap = dwirf_alignin_refined_classlength;
												dwirf_alignin_stop_reason = dwirf_alignin_refined_stop_reason;
												dwirf_alignin_hit_row_limit = DWIRF_last_hit_row_limit;
												dwirf_alignin_final_row_index = DWIRF_last_final_row_index;
												dwirf_alignin_final_maxrowscore = DWIRF_last_final_maxrowscore;
												dwirf_alignin_max_score_seen = DWIRF_last_max_score_seen;
											} else {
												Maxscore = 0;
												ECstart = index - i;
												EC = SequenceComplement + ECstart;
												Classlength = DWIRF_cap_classlength_for_alignin(g);
												DWIRF_alignment_row_limit = DWIRF_cap_inward_alignment ? Classlength : 0;
												narrowbandwrap(index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
												DWIRF_alignment_row_limit = 0;
												dwirf_capped_score = Maxscore;
											}
											Classlength = dwirf_classlength_before_cap;
										}
										DWIRF_prof_alignin_successes++;
										
										
										
										/* trace back and get the align pair */
										get_narrowband_pair_alignment(max(MINBANDRADIUS,Delta[g]));
										dwirf_alignin_summary = DWIRF_compute_alignment_summary();
										if (DWIRF_compare_capped_vs_full_alignin &&
											DWIRF_compare_alignin_samples < DWIRF_compare_alignin_max_cases) {
											DWIRF_compare_alignin_seen_candidates++;
											if ((DWIRF_compare_alignin_seen_candidates % DWIRF_compare_alignin_sample_rate) == 0) {
												Classlength = dwirf_classlength_before_cap;
												DWIRF_alignment_row_limit = 0;
												Maxscore = 0;
												ECstart = index - i;
												EC = SequenceComplement + ECstart;
												dwirf_t0 = DWIRF_wall_time();
												narrowbandwrap(index, i, max(MINBANDRADIUS,Delta[g]), RECENTERCRITERION, ALIGNIN, Alpha*5,g,h,i);
												dwirf_full_alignin_time = DWIRF_wall_time() - dwirf_t0;
												dwirf_full_score = Maxscore;
												DWIRF_log_compare_alignin_sample(index, i,
													dwirf_classlength_after_cap, dwirf_classlength_before_cap,
													1, dwirf_full_score >= Reportmin,
													dwirf_capped_score, dwirf_full_score,
													dwirf_capped_alignin_time, dwirf_full_alignin_time);
												Maxscore = dwirf_capped_score;
												Classlength = dwirf_classlength_before_cap;
											}
										}
										
										/*{
											// print the pair again 
											int charcounter;
											debugmessage("\nlength: %d\n\n", AlignPair.length);
											
											debugmessage("left sequence: %s\n", &AlignPair.textprime[1]);
											debugmessage("left, first index: %d\n", AlignPair.indexprime[1]);
											debugmessage("left, second index: %d\n\n", AlignPair.indexprime[AlignPair.length]);
											
											debugmessage("right sequence: ");
											for (charcounter=1; charcounter<=AlignPair.length; charcounter++)
												debugmessage("%c",Complementascii[AlignPair.textsecnd[AlignPair.length-charcounter+1]]);
											
											debugmessage("\nright, first index: %d\n", ECstart+AlignPair.indexsecnd[AlignPair.length]);
											debugmessage("right, second index: %d\n\n", ECstart+AlignPair.indexsecnd[1]);
											//exit(0); 
										}*/
										
										/* try to align out starting from the inside */
										Maxscore=0;
                                        Largestjump = 0;
                                        scoreIn=AlignPair.score;
										// startforsecondalignment=ECstart+AlignPair.length-1;
										startforsecondalignment=ECstart+AlignPair.indexsecnd[1];
										Classlength=max(startforsecondalignment,Length-AlignPair.indexprime[1]+1);
										
										/*debugmessage("\n ???: %d ECstart(old): %d AlignPair.length: %d  startforsecondalignment: %d  Classlength: %d\n\n", ECstart+AlignPair.indexsecnd[1],ECstart, AlignPair.length,startforsecondalignment, Classlength);
										{
											int charcounter;
											debugmessage("right sequence: ");
											for (charcounter=1; charcounter<=AlignPair.length; charcounter++)
												debugmessage("%c",Complementascii[AlignPair.textsecnd[AlignPair.length-charcounter+1]]);
										}
										debugmessage("Length: %d  AlignPair.indexprime[1]: %d  Classlength: %d\n",Length,AlignPair.indexprime[1],Classlength); 
										*/
										//exit(0);
										
										ECstart=AlignPair.indexprime[1];
										EC=SequenceComplement+ECstart;
										DWIRF_alignout_candidates_before_suppression[g]++;
										if (DWIRF_should_suppress_alignout(g,index,i)) {
											DWIRF_alignout_suppressed_nearby[g]++;
											add_to_centerseenlist(index,i,i,scoreIn,g,h);
											success_at_larger_interval_size=1;
											continue;
										}
										dwirf_classlength_before_cap = Classlength;
										dwirf_classlength_after_cap = DWIRF_cap_classlength_for_alignout(g);
										DWIRF_prof_alignout_classlength_total_before += dwirf_classlength_before_cap;
										DWIRF_prof_alignout_classlength_total_after += dwirf_classlength_after_cap;
										if (dwirf_classlength_before_cap > DWIRF_prof_alignout_classlength_max_before) DWIRF_prof_alignout_classlength_max_before = dwirf_classlength_before_cap;
										if (dwirf_classlength_after_cap > DWIRF_prof_alignout_classlength_max_after) DWIRF_prof_alignout_classlength_max_after = dwirf_classlength_after_cap;
											DWIRF_prof_alignout_calls++;
											DWIRF_alignout_calls_after_suppression[g]++;
											if (DWIRF_struct_metrics_enabled && Tuplecode[g] >= 0 && Tuplecode[g] < DWIRF_STRUCT_TUPLE_CODE_COUNT)
												DWIRF_struct_tuple_alignout[Tuplecode[g]]++;
											if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0)
												DWIRF_simcode_alignout_calls[dwirf_simcode_profile_code]++;
											dwirf_alignout_call_id = ++DWIRF_alignout_call_id;
										dwirf_alignout_classlength = dwirf_classlength_after_cap;
										dwirf_alignout_logged = 0;
										dwirf_alignout_refinement_attempted = 0;
										dwirf_alignout_refinement_success = 0;
										Classlength = dwirf_classlength_after_cap;
										DWIRF_alignment_row_limit = DWIRF_cap_outward_alignment ? dwirf_classlength_after_cap : 0;
										dwirf_t0 = DWIRF_wall_time();
										narrowbandwrap(index, startforsecondalignment, max(MINBANDRADIUS_OUTER,Delta[g]),RECENTERCRITERION, ALIGNOUT, Reportmin,g,h,i);
										dwirf_alignout_time = DWIRF_wall_time() - dwirf_t0;
										DWIRF_prof_alignout_seconds += dwirf_alignout_time;
										dwirf_alignout_stop_reason = DWIRF_last_stop_reason;
										dwirf_alignout_hit_row_limit = DWIRF_last_hit_row_limit;
										dwirf_alignout_final_row_index = DWIRF_last_final_row_index;
										dwirf_alignout_final_maxrowscore = DWIRF_last_final_maxrowscore;
										dwirf_alignout_max_score_seen = DWIRF_last_max_score_seen;
										DWIRF_alignment_row_limit = 0;
										Classlength = dwirf_classlength_before_cap;
										dwirf_alignout_score = Maxscore;
										if (DWIRF_selective_refinement &&
											DWIRF_refine_outward_on_cap &&
											DWIRF_cap_outward_alignment &&
											dwirf_alignout_stop_reason == DWIRF_STOP_ROW_LIMIT &&
											dwirf_alignout_final_maxrowscore >= DWIRF_refine_min_terminal_rowscore &&
											(!DWIRF_refine_require_final_score_positive || dwirf_alignout_score > 0)) {
											int dwirf_refine_row_limit = DWIRF_refinement_cap_rows;
											dwirf_alignout_refinement_attempted = 1;
											DWIRF_prof_alignout_refinements_attempted++;
											Maxscore = 0;
											ECstart = AlignPair.indexprime[1];
											EC = SequenceComplement + ECstart;
											Classlength = dwirf_classlength_before_cap;
											DWIRF_alignment_row_limit = dwirf_refine_row_limit;
											dwirf_t0 = DWIRF_wall_time();
											narrowbandwrap(index, startforsecondalignment, max(MINBANDRADIUS_OUTER,Delta[g]),RECENTERCRITERION, ALIGNOUT, Reportmin,g,h,i);
											dwirf_full_alignin_time = DWIRF_wall_time() - dwirf_t0;
											dwirf_alignout_time += dwirf_full_alignin_time;
											DWIRF_prof_alignout_refinement_seconds += dwirf_full_alignin_time;
											DWIRF_alignment_row_limit = 0;
											if (Maxscore >= Reportmin) {
												dwirf_alignout_refinement_success = 1;
												DWIRF_prof_alignout_refinements_successful++;
												dwirf_alignout_score = Maxscore;
												dwirf_alignout_stop_reason = DWIRF_last_stop_reason;
												dwirf_alignout_hit_row_limit = DWIRF_last_hit_row_limit;
												dwirf_alignout_final_row_index = DWIRF_last_final_row_index;
												dwirf_alignout_final_maxrowscore = DWIRF_last_final_maxrowscore;
												dwirf_alignout_max_score_seen = DWIRF_last_max_score_seen;
												dwirf_alignout_classlength = (dwirf_refine_row_limit > 0) ? dwirf_refine_row_limit : dwirf_classlength_before_cap;
											}
											Classlength = dwirf_classlength_before_cap;
										}
										


										/* check if the score is high enought to report the repeat */

											if (Maxscore>=Reportmin) {
												DWIRF_prof_alignout_successes++;
												if (DWIRF_struct_metrics_enabled && Tuplecode[g] >= 0 && Tuplecode[g] < DWIRF_STRUCT_TUPLE_CODE_COUNT)
													DWIRF_struct_tuple_final_reports[Tuplecode[g]]++;
											

											/* trace back and get the align pair */
											get_narrowband_pair_alignment(max(MINBANDRADIUS_OUTER,Delta[g]));



                                            /* print the ones that have not reached the starting point, should not happen after the fix
                                               to the alignment routing in v 3.02 */
                                            /*if ((ECstart+AlignPair.indexsecnd[1])<i) {
                                                int _op, c1, c2, c3;
                                                get_3mod_centers(&c1,&c2,&c3);
                                                fprintf(stderr,"\nPremature finish detected at i=%d! (diff: %d) (intervalsize: %d) (oldscore: %d   newscore: %d) (center found: %d   most common centers: %d,%d,%d)",i,i-(ECstart+AlignPair.indexsecnd[1]),intervalsize,scoreIn,AlignPair.score, index, c1, c2, c3); fflush(stderr);
                                                pfd++;
                                                fprintf(stderr,"leftarm: ");
                                                for (_op=1; _op<=AlignPair.length; _op++) {
                                                    fprintf(stderr,"%c",AlignPair.textprime[_op]);
                                                }
                                                fprintf(stderr," rightflank: ");
                                                for (_op=1; _op<=100; _op++) {
                                                    fprintf(stderr,"%c",Sequence[AlignPair.indexprime[AlignPair.length]+_op]);
                                                }
                                            }*/
                                            
#ifdef IRF_THIRD_ALIGNMENT                     
                                        if (paramset.a3) {                                               
                                            /* Third alignment. Because some repeats seem to have incorrect (or unfinished) endpoints near the loop */
                                            /* Changed in v3.03 */
                                            /* Gelfand,  Nov 23, 2004 */  
                                            Maxscore=0;
                                            Largestjump=0;
                                            startforsecondalignment = ECstart+AlignPair.indexsecnd[1]; //ECstart+AlignPair.indexsecnd[1];
                                           	ECstart= AlignPair.indexprime[1];
									        EC=SequenceComplement+ECstart; 
                                            if (paramset.a3==1&&Largestjump!=0)
                                                LJ=min(MINBANDRADIUS_OUTER,Largestjump+5); //This speeds up the program by about 10-20 %
                                            else 
                                                LJ=MINBANDRADIUS_OUTER;
                                            narrowbandwrap(index, startforsecondalignment, LJ,RECENTERCRITERION, ALIGNIN, Reportmin,g,h,i);
                                            get_narrowband_pair_alignment(LJ);
                                            //fix coordinates after the third pass to look like we only did 3 passes
                                            reverse();
                                            ECstart = AlignPair.indexprime[1];
                                        }
#endif



                                            /* check if in the list, do not output if it is */
											{
												double dwirf_postdup_t0 = DWIRF_stage_metrics_enabled ? DWIRF_wall_time() : 0.0;
									        found=search_for_center_match_in_centerseenlist_exact(index,
                                                                                                  ECstart+AlignPair.indexsecnd[AlignPair.length], /* this used to be wrong before, Gelfand Feb 06, 2006*/
                                                                                                  ECstart+AlignPair.indexsecnd[1], g, h);
												if (DWIRF_stage_metrics_enabled)
													DWIRF_stage_post_alignout_duplicate_seconds += DWIRF_wall_time() - dwirf_postdup_t0;
											}
                                            DWIRF_log_centerseen_debug(dwirf_alignin_candidate_id,index,i,History[g][zz].location,d,g,h,
                                                dwirf_pre_centerseen_found,dwirf_pre_centerseen_reason,
                                                dwirf_pre_centerseen_entry_center,dwirf_pre_centerseen_entry_rightstart,
                                                dwirf_pre_centerseen_entry_rightend,dwirf_pre_centerseen_entry_delta,
                                                dwirf_pre_centerseen_entry_g,dwirf_pre_centerseen_entry_h,
                                                dwirf_capped_score,1,dwirf_alignout_score,
                                                ECstart+AlignPair.indexsecnd[AlignPair.length],ECstart+AlignPair.indexsecnd[1],
                                                found,DWIRF_centerseen_last_reason,DWIRF_centerseen_last_entry_center,
                                                DWIRF_centerseen_last_entry_rightstart,DWIRF_centerseen_last_entry_rightend,
                                                DWIRF_centerseen_last_entry_delta,DWIRF_centerseen_last_entry_g,DWIRF_centerseen_last_entry_h,
                                                !found,AlignPair.indexprime[1],AlignPair.indexprime[AlignPair.length],
                                                ECstart+AlignPair.indexsecnd[AlignPair.length],ECstart+AlignPair.indexsecnd[1],
                                                min(AlignPair.indexprime[AlignPair.length]-AlignPair.indexprime[1]+1,
                                                    ECstart+AlignPair.indexsecnd[1]-(ECstart+AlignPair.indexsecnd[AlignPair.length])+1),
                                                ECstart+AlignPair.indexsecnd[AlignPair.length]-AlignPair.indexprime[AlignPair.length]-1);
                                            if (found) {
                                                DWIRF_chain_side_throttle_note_failure();
												if (DWIRF_shared_cache_filters_enabled() &&
                                                    DWIRF_shared_strict_hit_internal(index,i,0,NULL,NULL)) {
                                                    DWIRF_dup_cache_add_suppressed_by_latest_shared_strict_hit++;
                                                    {
                                                        struct DWIRF_shared_ir *dwirf_suppressed_ir = DWIRF_shared_alloc_ir(index,
                                                            AlignPair.indexprime[1],
                                                            AlignPair.indexprime[AlignPair.length],
                                                            ECstart+AlignPair.indexsecnd[AlignPair.length],
                                                            ECstart+AlignPair.indexsecnd[1],
                                                            min(AlignPair.indexprime[AlignPair.length]-AlignPair.indexprime[1]+1,
                                                                ECstart+AlignPair.indexsecnd[1]-(ECstart+AlignPair.indexsecnd[AlignPair.length])+1),
                                                            ECstart+AlignPair.indexsecnd[AlignPair.length]-AlignPair.indexprime[AlignPair.length]-1);
                                                        dwirf_suppressed_ir->active_level1 = 0;
                                                        DWIRF_log_shared_publication("dup_cache_add_suppressed_by_latest_shared_strict_hit", dwirf_suppressed_ir, 0);
                                                    }
                                                } else {
                                                    DWIRF_add_post_alignout_dup_cache(g,h,index,i,d,
                                                        ECstart+AlignPair.indexsecnd[AlignPair.length],
                                                        ECstart+AlignPair.indexsecnd[1]);
                                                }
                                                DWIRF_stage_alignout_duplicate_or_contained++;
                                                DWIRF_stage_sample(DWIRF_STAGE_ALIGNOUT_DUPLICATE_OR_CONTAINED, i, index,
                                                    -1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
                                                    dwirf_capped_score, dwirf_alignout_score,
                                                    AlignPair.indexprime[1], AlignPair.indexprime[AlignPair.length],
                                                    ECstart+AlignPair.indexsecnd[AlignPair.length],
                                                    ECstart+AlignPair.indexsecnd[1],
                                                    AlignPair.indexprime[AlignPair.length]-AlignPair.indexprime[1]+1,
                                                    ECstart+AlignPair.indexsecnd[1]-(ECstart+AlignPair.indexsecnd[AlignPair.length])+1,
                                                    ECstart+AlignPair.indexsecnd[AlignPair.length]-AlignPair.indexprime[AlignPair.length]-1,
                                                    0, 0, 0);
                                            }
                                            if (!found) {
												DWIRF_stage_alignout_nonduplicate++;
												DWIRF_outputs_after_suppression[g]++;
												DWIRF_raw_outputs_before_min_report_arm++;




#ifdef IS_ALIGNMENT_PROFILER_ON
	/* alignment profiler */
	AlignmentProfiler.repeatsBeforeRedundancy[g].interval[h]+=1;
#endif

											    /* change the letters of the second align string to uppercase */
											    for (p=1; p<=AlignPair.length; p++)
												    if (AlignPair.textsecnd[p]>='a'&&AlignPair.textsecnd[p]<='z') AlignPair.textsecnd[p]+=('A'-'a');

											    for (p=1; p<=AlignPair.length; p++)
												    if (AlignPair.textprime[p]>='a'&&AlignPair.textprime[p]<='z') AlignPair.textprime[p]+=('A'-'a');


											    /* output repeat */
											    AlignPair.textprime[AlignPair.length+1]='\0';
											    AlignPair.textsecnd[AlignPair.length+1]='\0';
											    Separation=ECstart+AlignPair.indexsecnd[AlignPair.length]-AlignPair.indexprime[AlignPair.length]-1;
												dwirf_report_left_start = AlignPair.indexprime[1];
												dwirf_report_left_end = AlignPair.indexprime[AlignPair.length];
												dwirf_report_right_start = ECstart+AlignPair.indexsecnd[AlignPair.length];
												dwirf_report_right_end = ECstart+AlignPair.indexsecnd[1];
												dwirf_report_arm_length = min(dwirf_report_left_end-dwirf_report_left_start+1,
													dwirf_report_right_end-dwirf_report_right_start+1);
												dwirf_report_spacer_length = Separation;
												dwirf_emit_report = (DWIRF_min_report_arm <= 0 || dwirf_report_arm_length >= DWIRF_min_report_arm);
												dwirf_output_summary = DWIRF_compute_alignment_summary();
												DWIRF_log_alignout_call(dwirf_alignout_call_id,index,i,dwirf_alignout_time,1,
													dwirf_report_left_start,
													dwirf_report_left_end,
													dwirf_report_right_start,
													dwirf_report_right_end,
													dwirf_report_arm_length,
													dwirf_report_spacer_length, AlignPair.score, g, intervalsize, dwirf_alignout_classlength,
													dwirf_alignout_stop_reason,dwirf_alignout_hit_row_limit,dwirf_alignout_final_row_index,
													dwirf_alignout_final_maxrowscore,dwirf_alignout_max_score_seen);
												dwirf_alignout_logged = 1;
												DWIRF_log_alignin_candidate(dwirf_alignin_candidate_id,pseq->name,g,h,i,History[g][zz].location,d,index,
													im3,TestMaxIntervalSum.matches_in_interval,frequent_center_ratio,&dwirf_support_summary,0,
													dwirf_classlength_before_cap,dwirf_classlength_after_cap,dwirf_capped_score,
													&dwirf_alignin_summary,
													dwirf_alignin_stop_reason,dwirf_alignin_hit_row_limit,dwirf_alignin_final_row_index,
													dwirf_alignin_final_maxrowscore,dwirf_alignin_max_score_seen,
													dwirf_alignin_refinement_attempted,dwirf_alignin_refinement_success,
													dwirf_alignin_refined_stop_reason,dwirf_alignin_refined_final_row_index,
													dwirf_alignin_refined_final_maxrowscore,dwirf_alignin_refined_score,
													dwirf_alignin_refined_classlength,dwirf_alignin_rows_added_by_refinement,1,
													1,1,AlignPair.score,dwirf_emit_report,
													dwirf_alignout_stop_reason,dwirf_alignout_hit_row_limit,dwirf_alignout_final_row_index,
													dwirf_alignout_final_maxrowscore,dwirf_alignout_max_score_seen,
													dwirf_report_left_start,dwirf_report_left_end,dwirf_report_right_start,dwirf_report_right_end,
													&dwirf_output_summary,AlignPair.score,
													dwirf_capped_alignin_time,dwirf_alignout_time);
												dwirf_candidate_logged = 1;
												if (!dwirf_emit_report) {
													DWIRF_outputs_suppressed_min_report_arm++;
                                                    DWIRF_boundary_failure_cache_add_last();
                                                    DWIRF_chain_side_throttle_note_failure();
													DWIRF_stage_alignout_sub_min_arm_strict_anchor++;
													DWIRF_stage_published_strict_anchors_sub_min_arm++;
													DWIRF_stage_sample(DWIRF_STAGE_ALIGNOUT_SUB_MIN_ARM_ANCHOR, i, index,
														-1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
														dwirf_capped_score, AlignPair.score,
														dwirf_report_left_start, dwirf_report_left_end,
														dwirf_report_right_start, dwirf_report_right_end,
														dwirf_report_left_end-dwirf_report_left_start+1,
														dwirf_report_right_end-dwirf_report_right_start+1,
														dwirf_report_spacer_length, 1,
														DWIRF_shared_cache_enabled() ? 1 : 0, 0);
													if (DWIRF_shared_cache_enabled()) {
														struct DWIRF_shared_ir *dwirf_submin_ir;
														double dwirf_publish_t0 = DWIRF_stage_metrics_enabled ? DWIRF_wall_time() : 0.0;
														DWIRF_shared_ir_publish_attempts++;
														dwirf_submin_ir = DWIRF_shared_alloc_ir(index,
															dwirf_report_left_start,dwirf_report_left_end,
															dwirf_report_right_start,dwirf_report_right_end,
															dwirf_report_arm_length,dwirf_report_spacer_length);
														DWIRF_shared_mmap_publish_strict_ir(dwirf_submin_ir);
														DWIRF_shared_ir_inserted_level1++;
														DWIRF_shared_cache_snapshot_version++;
														DWIRF_log_shared_publication("strict_anchor_below_min_arm", dwirf_submin_ir, 0);
														if (DWIRF_stage_metrics_enabled)
															DWIRF_stage_shared_publish_seconds += DWIRF_wall_time() - dwirf_publish_t0;
													}
												} else {
													DWIRF_final_outputs_after_min_report_arm++;
                                                    DWIRF_boundary_failure_cache_clear_last();
                                                    DWIRF_chain_side_throttle_note_output(dwirf_report_left_start,
                                                        dwirf_report_left_end, dwirf_report_right_start,
                                                        dwirf_report_right_end, dwirf_report_arm_length);
													if (DWIRF_simcode_metrics_enabled && dwirf_simcode_profile_code >= 0)
														DWIRF_simcode_final_reports[dwirf_simcode_profile_code]++;
													DWIRF_stage_published_chain_eligible_reports++;
													DWIRF_stage_sample(DWIRF_STAGE_FINAL_REPORT, i, index,
														-1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
														dwirf_capped_score, AlignPair.score,
														dwirf_report_left_start, dwirf_report_left_end,
														dwirf_report_right_start, dwirf_report_right_end,
														dwirf_report_left_end-dwirf_report_left_start+1,
														dwirf_report_right_end-dwirf_report_right_start+1,
														dwirf_report_spacer_length, 0,
														DWIRF_shared_cache_enabled() ? 1 : 0, 1);
													if (DWIRF_shared_cache_enabled()) {
														DWIRF_shared_publish_accepted_ir(index,
															dwirf_report_left_start,dwirf_report_left_end,
															dwirf_report_right_start,dwirf_report_right_end,
															dwirf_report_arm_length,dwirf_report_spacer_length);
													}
													if (!DWIRF_shared_cache_enabled() || DWIRF_adaptive_prealign_chain_filter) {
														DWIRF_update_adaptive_chains_from_report(index,
															dwirf_report_left_start,dwirf_report_left_end,
															dwirf_report_right_start,dwirf_report_right_end,
															dwirf_report_arm_length,dwirf_report_spacer_length);
													}
                                                
                                                if (!paramset.HTMLoff) 
											        fprintf(Fptxt,"\n\n\nFound at i: %d    center: %d    interval size: %d    g: %d",i,index,intervalsize,g);

                                                /* to view the center info, Gelfand, 07/30.2004 */
                                                /*fprintf(Fptxt," tupleindex: %d",TestMaxIntervalSum.tupleindex);
                                                fprintf(Fptxt," intervalindex: %d",TestMaxIntervalSum.intervalindex);
                                                fprintf(Fptxt," matches_in_interval: %d",TestMaxIntervalSum.matches_in_interval);
                                                fprintf(Fptxt," lowcenter: %d",TestMaxIntervalSum.lowcenter);
                                                fprintf(Fptxt," highcenter: %d",TestMaxIntervalSum.highcenter);
                                                fprintf(Fptxt," testcenter: %d",TestMaxIntervalSum.testcenter); */



											    /* next line added by Gary Benson, 12/04/02 for testing */
											    
											   

											    get_statistics();
											    
                                            if (!paramset.HTMLoff) {
                                                // to view the center info, Gelfand, 07/30.2004 
                                                fprintf(Fptxt,"\n:i = %d", i);
                                                fprintf(Fptxt,"\n tupleindex: %d",TestMaxIntervalSum.tupleindex);
                                                fprintf(Fptxt,"\n intervalindex: %d",TestMaxIntervalSum.intervalindex);
                                                fprintf(Fptxt,"\n matches_in_interval: %.4lf",TestMaxIntervalSum.matches_in_interval);
                                                fprintf(Fptxt,"\n lowcenter: %d",TestMaxIntervalSum.lowcenter);
                                                fprintf(Fptxt,"\n highcenter: %d",TestMaxIntervalSum.highcenter);
                                                fprintf(Fptxt,"\n testcenter: %d",TestMaxIntervalSum.testcenter);
                                                fprintf(Fptxt,"\n im3: %.4lf",im3);
                                                fprintf(Fptxt,"\n frequent_center_ratio*rnkp: %.4lf\n",frequent_center_ratio*rnkp);
                                            }
												}
            
                                                

											    //PrintMaxIntervalSum(i);

											    
											    /* print the pair again */
											    /*debugmessage("\nlength: %d\n\n", AlignPair.length);
											    
											    debugmessage("left sequence: %s\n", &AlignPair.textprime[1]);
											    debugmessage("left, first index: %d\n", AlignPair.indexprime[1]);
											    debugmessage("left, second index: %d\n\n", AlignPair.indexprime[AlignPair.length]);
											    
											    debugmessage("right sequence: ");
											    for (charcounter=1; charcounter<=AlignPair.length; charcounter++)
												    debugmessage("%c",Complementascii[AlignPair.textsecnd[AlignPair.length-charcounter+1]]);
											    
											    debugmessage("\nright, first index: %d\n", ECstart+AlignPair.indexsecnd[AlignPair.length]);
											    debugmessage("right, second index: %d\n\n", ECstart+AlignPair.indexsecnd[1]);
											    //exit(0);
											    */

											    /* add to centerseen */
											    add_to_centerseenlist(index,ECstart+AlignPair.indexsecnd[AlignPair.length],ECstart+AlignPair.indexsecnd[1],AlignPair.score,g,h);
										    

                                            }

#ifdef IS_ALIGNMENT_PROFILER_ON
	/* alignment profiler */
	AlignmentProfiler.alignmentSuccessfull[g].interval[h]+=2;
	AlignmentProfiler.cellsSuccessfull[g].interval[h]+=AlignmentProfiler.cellsTemp;
#endif

											/* note that you found something at this interval size */
											success_at_larger_interval_size=1;
										}
										if (!dwirf_alignout_logged) {
											DWIRF_log_alignout_call(dwirf_alignout_call_id,index,i,dwirf_alignout_time,0,
												-1,-1,-1,-1,-1,-1,dwirf_alignout_score,g,intervalsize,dwirf_alignout_classlength,
												dwirf_alignout_stop_reason,dwirf_alignout_hit_row_limit,dwirf_alignout_final_row_index,
												dwirf_alignout_final_maxrowscore,dwirf_alignout_max_score_seen);
										}
										if (!dwirf_candidate_logged) {
											if (dwirf_alignout_score < Reportmin) {
												DWIRF_stage_sample(DWIRF_STAGE_ALIGNIN_PASS_ALIGNOUT_FAIL, i, index,
													-1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
													dwirf_capped_score, dwirf_alignout_score,
													-1, -1, -1, -1, -1, -1, -1,
													0, 0, 0);
											}
											memset(&dwirf_output_summary, 0, sizeof(dwirf_output_summary));
											DWIRF_log_alignin_candidate(dwirf_alignin_candidate_id,pseq->name,g,h,i,History[g][zz].location,d,index,
												im3,TestMaxIntervalSum.matches_in_interval,frequent_center_ratio,&dwirf_support_summary,0,
												dwirf_classlength_before_cap,dwirf_classlength_after_cap,dwirf_capped_score,
												&dwirf_alignin_summary,
												dwirf_alignin_stop_reason,dwirf_alignin_hit_row_limit,dwirf_alignin_final_row_index,
												dwirf_alignin_final_maxrowscore,dwirf_alignin_max_score_seen,
												dwirf_alignin_refinement_attempted,dwirf_alignin_refinement_success,
												dwirf_alignin_refined_stop_reason,dwirf_alignin_refined_final_row_index,
												dwirf_alignin_refined_final_maxrowscore,dwirf_alignin_refined_score,
												dwirf_alignin_refined_classlength,dwirf_alignin_rows_added_by_refinement,1,
												1,(dwirf_alignout_score>=Reportmin),dwirf_alignout_score,0,
												dwirf_alignout_stop_reason,dwirf_alignout_hit_row_limit,dwirf_alignout_final_row_index,
												dwirf_alignout_final_maxrowscore,dwirf_alignout_max_score_seen,
													-1,-1,-1,-1,&dwirf_output_summary,0,
													dwirf_capped_alignin_time,dwirf_alignout_time);
											dwirf_candidate_logged = 1;
                                            DWIRF_boundary_failure_cache_add_last();
                                            DWIRF_chain_side_throttle_note_failure();
										}
										
										
										
									} else {
										DWIRF_stage_sample(DWIRF_STAGE_ALIGNIN_FAIL, i, index,
											-1, -1, -1, -1, -1, 2 * Delta[g], 0, 0,
											dwirf_capped_score, -1,
											-1, -1, -1, -1, -1, -1, -1,
											0, 0, 0);
										memset(&dwirf_output_summary, 0, sizeof(dwirf_output_summary));
										DWIRF_log_alignin_candidate(dwirf_alignin_candidate_id,pseq->name,g,h,i,History[g][zz].location,d,index,
											im3,TestMaxIntervalSum.matches_in_interval,frequent_center_ratio,&dwirf_support_summary,0,
											dwirf_classlength_before_cap,dwirf_classlength_after_cap,dwirf_capped_score,
											&dwirf_alignin_summary,
											dwirf_alignin_stop_reason,dwirf_alignin_hit_row_limit,dwirf_alignin_final_row_index,
											dwirf_alignin_final_maxrowscore,dwirf_alignin_max_score_seen,
											dwirf_alignin_refinement_attempted,dwirf_alignin_refinement_success,
											dwirf_alignin_refined_stop_reason,dwirf_alignin_refined_final_row_index,
											dwirf_alignin_refined_final_maxrowscore,dwirf_alignin_refined_score,
											dwirf_alignin_refined_classlength,dwirf_alignin_rows_added_by_refinement,0,
											0,0,0,0,
											0,0,0,0,0,
												-1,-1,-1,-1,&dwirf_output_summary,0,
												dwirf_capped_alignin_time,0.0);
										dwirf_candidate_logged = 1;
                                        DWIRF_boundary_failure_cache_add_last();
                                        DWIRF_chain_side_throttle_note_failure();
									}
									
									
									
					} /* end of found */
					
					
					//exit(0);
					
					
					
					
					
				} /* end of TestIntervalCriteria3 */
            }


           h--; 
          }  /* end of loop for different interval sizes */
					
			
          
        } /* end of process tuple */

      } /* end of z loop */
      if (DWIRF_simcode_metrics_enabled) {
          DWIRF_simcode_profile_simcode_walk_seconds += DWIRF_wall_time() - dwirf_simcode_profile_walk_t0;
      }
      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_simcode_walk_seconds += DWIRF_wall_time() - dwirf_simcode_t0;
      }

     nsc++;
     } /* end of the loop for "similar GT" tuple matches */



      if (DWIRF_frontend_metrics_enabled) {
          DWIRF_prof_tuple_processing_seconds += DWIRF_wall_time() - dwirf_tuple_loop_t0;
      }
      if (DWIRF_simcode_metrics_enabled) {
          DWIRF_simcode_profile_tuple_processing_seconds += DWIRF_wall_time() - dwirf_simcode_profile_tuple_t0;
      }
      g++;
     } /* end of g loop */
  }
  DWIRF_prof_seed_scan_seconds += DWIRF_wall_time() - dwirf_scan_start;
	

 /*  {
  struct centerlistelement *temp;

  for (temp=Centerseenlist; temp!=NULL; temp=temp->next)
	  fprintf(stderr,"\nindex: %d      rightstart: %d     rightend: %d",temp->index,temp->rightstart,temp->rightend);

	} */
 

#ifdef IS_ALIGNMENT_PROFILER_ON
  /* print the alignment profiler */
  {
	char profilerstring[_MAX_PATH];
	FILE * profile;
    sprintf(profilerstring ,"%s.%s.profiler.xls",paramset.outputprefix,paramstring);
	profile=fopen(profilerstring,"w");
	if (profile==NULL) {
		fprintf(stderr,"Cannot open the profile file for writing. Aborting!");
		exit(-1);
	}
	AlignmentProfiler.sequenceEnded=time(NULL);
	fprintf(profile,"%s\n\n",pseq->name);
	PrintAlignmentProfiler(profile);
	fclose(profile);
  }
#endif 

  /* debug */
  //printf("\ntotal pfd: %d",pfd);

if (!paramset.HTMLoff) {
  dwirf_output_start = DWIRF_wall_time();
  /* close the dat file */
  fprintf(Fptxt,"Done.\n");
  fprintf(Fptxt,"</PRE>"); 
  fprintf(Fptxt,"</BODY>");
  fprintf(Fptxt,"</HTML>");
  fclose(Fptxt);
} else {
  dwirf_output_start = DWIRF_wall_time();
}
  fclose(Fpdat); 

  
  /* this function define on trfclean.h */
  fprintf(stderr,"\nResolving output...");
  fflush(stderr);
  /* DW-IRF intentionally does not expose original IRF MaxLength/MaxLoop as
     sensitivity parameters. Distance admissibility is controlled by D/W, and
     legacy size/loop report filters would silently discard valid DW-IRF calls.
     Keep paramset.maxlength for internal alignment buffer sizing, but disable
     the post-hoc report-size/report-loop cleanup filters here. */
  IRFClean( datstring, htmlstring, txtstring,paramset.datafile,2147483647,2147483647,paramset.maskedfile,maskstring);
  DWIRF_prof_output_seconds += DWIRF_wall_time() - dwirf_output_start;
  DWIRF_stage_total_runtime_seconds = DWIRF_wall_time() - dwirf_process_start;
  DWIRF_write_adaptive_chain_stats();
  DWIRF_write_shared_ir_cache_stats();
  DWIRF_print_profile();
	
}

/***********************************************
*   This routine can act on a multiple-sequence
*   file and calls process_sequence() routine as 
*	many times as it needs to. First, it allocates
*   all program structures and arrays.
************************************************/

int IRFControlRoutine(void) {

  FASTASEQUENCE seq;
  char  line[1000];
  int *stemp;
  FILE *srcfp,*outmfp,*outdfp,*destmfp,*destdfp;
  char  source[_MAX_PATH],prefix[_MAX_PATH],destm[_MAX_PATH],destd[_MAX_PATH],
        desth[_MAX_PATH],paramstring[_MAX_PATH],outh[_MAX_PATH],input[_MAX_PATH],outm[_MAX_PATH],outd[_MAX_PATH];
  int a,i,rc,g,foundsome=0,bufferSize=0;
  FILE  *desthfp;



  /* set algorithm's parameters */
  Alpha = paramset.match;  
  Beta  = -paramset.mismatch;
  DeltaIndel = -paramset.indel;
  if (Beta>0) Beta=-Beta;
  if (DeltaIndel>0) DeltaIndel=-DeltaIndel;
  if (paramset.gtmatchyesno) {
      Gtmatchyesno = 1;
      GTAlpha = paramset.gtmatch;
  } else {
      Gtmatchyesno = 0;
      GTAlpha = Beta;
  }
  if (paramset.mryesno) {
      MRyesno = 1;
  } else {
      MRyesno = 0;
  }
  PM    = paramset.PM;
  PI    = paramset.PI;
  Pindel=(float)PI/100;
  Pmatch=(float)PM/100;
  Reportmin = paramset.minscore;
  GTDetectMatch = 1.0;
#ifdef IRF_GT_MATCH_YES
  if (Gtmatchyesno) {
    //GTDetectMatch = ((double)GTAlpha) / ((double)Alpha);
    GTDetectMatch = ((double)(GTAlpha - Beta))  /  ((double)(Alpha - Beta));
  }
  //GTDetectMatch = .001;
#endif

  /* init some stuff */
  init_complement_ascii();
  init_index();
  init_complement();


  /***********************************************************/
  /******************* load the sequence  ********************/
  /***********************************************************/
  
  /* save names locally so they can be replaced later */
  strcpy(source,paramset.inputfilename);
  strcpy(prefix,paramset.outputprefix);
  
  
  /* open input file for reading */
  srcfp = fopen(source,"rb");
  if(srcfp==NULL)
  {
          sprintf(line,"%s could not be opened: %s",source,strerror(errno));
          fprintf(stderr, "%s", line);
          paramset.endstatus = CTRL_BADFNAME;
          paramset.running = 0;
          return CTRL_BADFNAME;
  }


  /* get file size */
  fseek( srcfp, 0, SEEK_END );
  bufferSize = ftell( srcfp );
  fseek( srcfp, 0, SEEK_SET );


  /* to save memory, let's make sure our maximum stem loop is smaller or equal to the fize size (assuming maximum will occur when only one sequence in a file, the whole sequence is one stemploop split in the middle and are lot of insertions on both sides) */
  MAXWRAPLENGTH = min( MAXWRAPLENGTH, bufferSize );


  fprintf(stderr,"\nLoading sequence...");
  fflush(stderr);
  rc=LoadSequenceFromFile(&seq,srcfp);
  if(rc==-1)
  {
    fprintf(stderr,"\nThe file is not in FASTA format!\n\n");
    paramset.endstatus = CTRL_BADFORMAT; /* ok for now */
    exit(CTRL_BADFORMAT);
  }
  if(rc==-2)
  {
    fprintf(stderr,"\nCould not allocate memory for sequence!\n\n");
    paramset.endstatus = CTRL_BADFORMAT; /* ok for now */
    exit(CTRL_BADFORMAT);
  }
  
  /* set the sequence pointer. more global vars! */ 
  Sequence = seq.sequence-1;					/* start one character before */
  SequenceComplement=seq.sequencecomplement-1;	/* start one character before */
  Length=    seq.length;


  //debug
  /*Sequence[Length+1]=SequenceComplement[Length+1]=0;
  fprintf(stderr,"buffer1: %s\n",Sequence+1);
  fprintf(stderr,"buffer2: %s\n",SequenceComplement+1);
  exit(0);
	*/

  fprintf(stderr,"\nAllocating Memory...");
  fflush(stderr);

  /***********************************************************/
  /***** allocate memory for the scoring matrix  *************/
  /***********************************************************/

  S = (int **) scalloc(MAXWRAPLENGTH+1,sizeof(int *));
  memory_stats_print("\n IRFControlRoutine(S): requesting", (MAXWRAPLENGTH+1) * sizeof(int *) );
/*  if(S==NULL)
  {
      debugerror("Unable to allocate memory for S array");
      exit(0);
  }*/
  stemp = (int *) scalloc((MAXWRAPLENGTH+1)*(2*MAXBANDWIDTH+2),sizeof(int));
  memory_stats_print("\n IRFControlRoutine(stemp): requesting", (MAXWRAPLENGTH+1)*(2*MAXBANDWIDTH+2)*sizeof(int) );
  /*if(stemp==NULL)
  {
      debugerror("Unable to allocate memory for stemp array");
      exit(0);
  }*/
  for(i=0;i<=MAXWRAPLENGTH;i++)
  {
      S[i]= stemp;
      stemp+=2*MAXBANDWIDTH+2;
  }
  S[0][0]=1;


  /***********************************************************/
  /** allocate memory for bandcenter (v3.14 change, Gelfand) */
  /***********************************************************/
  Bandcenter = (int *) scalloc(MAXWRAPLENGTH+1,sizeof(int));
  memory_stats_print("\n IRFControlRoutine(stemp): requesting", (MAXWRAPLENGTH+1)*sizeof(int) );

  /* AlignPair holds the characters and alignments of the current */
  /* primary and secondary sequences  */
  AlignPair.textprime=newAlignPairtext(2*MAXWRAPLENGTH);
  AlignPair.textsecnd=newAlignPairtext(2*MAXWRAPLENGTH);
  AlignPair.indexprime=newAlignPairindex(2*MAXWRAPLENGTH);
  AlignPair.indexsecnd=newAlignPairindex(2*MAXWRAPLENGTH);

  /* new in 3.02 */
#ifdef IRF_GT_MATCH_YES
  init_sm(Alpha,GTAlpha,Beta); 
#endif

  fprintf(stderr,"\nInitializing data structures...");
  fflush(stderr);


  /* v3.02 08/18/04, I had to bring this outside, because I had to move the 
  InitIntervals() function before the InitTuplesizeTuplemaxdistance() function */

  /* Waiting time calculations */
  /* if(PM==80) */
  Tuplesize[0]=0;
  Tuplesize[1]=4;
  Tuplesize[2]=5;
  Tuplesize[3]=7;

   /***********************************************************/
  /*************** initialize intervals info  ****************/
  /***********************************************************/
  
  InitIntervals(); 
  DWIRF_apply_interval_size();

  /***********************************************************/
  /*** initialize tuplesize and tuplemaxdistance info ********/
  /* tuplemaxdistance is how far back a match at tuple size  */
  /* can be tested                                           */
  /***********************************************************/
  
  InitTuplesizeTuplemaxdistance();


  /* changed on 01/28/04 to find repeats with separation that is close to loopsize */
  
  /* overwrite with advanced parameters ,v3.02 08/18/04 */
  if (paramset.t4!=-1) Tuplemaxdistance[1]=paramset.t4+2*Intervals[1].size[Intervals[1].num_intervals];
  if (paramset.t5!=-1) Tuplemaxdistance[2]=paramset.t5+2*Intervals[2].size[Intervals[2].num_intervals];
  if (paramset.t7!=-1) Tuplemaxdistance[3] = paramset.t7 + 2*MAXINTERVALSIZE; 

  /* DW-IRF does not widen Tuplemaxdistance to D+W. Tuple admission is handled
     by lagged D/W history, and DW center retention is patched separately to
     scale with W instead of D. */

  /* debug */
  fprintf(stderr,"\n\nTuples"
    "\n  tupsize index   tuplesize   tuplemaxdistance");
  for(g=1;g<=NTS;g++)
  {
    fprintf(stderr,"\n     %d              %d               %d",g,Tuplesize[g],Tuplemaxdistance[g]);
  }

  /***********************************************************/
  /********** initialize tuplehash and history ***************/
  /* tuplehash holds possible tuple codes                    */
  /* history holds pointers to previous occurrence of same   */
  /* code                                                    */
  /***********************************************************/
  
  
  for(g=1;g<=NTS;g++)
  {
    Tuplehash[g]=(int *)scalloc(four_to_the[Tuplesize[g]],sizeof(int));
    if (DWIRF_tuple_is_windowed(g) && DWIRF_use_full_history_map) {
      Historysize[g]=Length + 1;
      History[g]=DWIRF_attach_full_history_map(g, seq.name);
      DWIRF_full_history_scan_pos[g]=0;
    } else if (DWIRF_tuple_is_windowed(g)) {
      /* DW-IRF lagged-window history stores one possible tuple per active
         position plus a little slack to avoid modulo collision at boundaries. */
      Historysize[g]=DWIRF_history_width + 8;
      History[g]=(struct historyentry *)
        scalloc(Historysize[g], sizeof(struct historyentry));
    } else {
      Historysize[g]=2*(Tuplemaxdistance[g]+1)+2; /* The idea here is that no */
      /* previous history pointer points back */
      /* more than Tuplemaxdistance.  Then, when */
      /* History entry is reused, following */
      /* links from the current will exceed the */
      /* maxdistance before reaching the reused */
      /* entry. */
      History[g]=(struct historyentry *)
        scalloc(Historysize[g], sizeof(struct historyentry));
    }
    Nextfreehistoryindex[g]=1;  /* set all to 1 because 0 indicates */
    /* Tuplehash points to nothing */

    memory_stats_print("\n IRFControlRoutine(Tuplehash[g]): requesting", four_to_the[Tuplesize[g]]* sizeof(int) );
    //if( NULL == Tuplehash[g]) {debugerror("\nUnable to allocate memory to tuplehash[%d]. Aborting!", g ); exit(0); }

    memory_stats_print("\n IRFControlRoutine(History[g]): requesting", Historysize[g] * sizeof(struct historyentry) );
    //if( NULL == History[g]) {debugerror("\nUnable to allocate memory to History[%d]. Aborting!", g ); exit(0); }

  }


  
  /***********************************************************/
  /*************** initialize centerlist info ****************/
  /***********************************************************/
  
  Init_MaxMincenters3();
  //InitCenterlists();
  InitCenterlists3();
  /* Init_links(); */ 
  //Init_Tags();
  Init_centerseenlist();  
  Init_rc_codes();


  /***********************************************************/
  /*** initialize k run sums and random walk values   ********/
  /* k run sums is the number of matches that indicate       */
  /* a repeat.                                               */
  /* random walk indicates drift of center due to indels     */
  /***********************************************************/
  InitK_RunsSumsAndRandomWalk();



  //debugmessage("\nSequence: %s\n", seq.sequence); exit(0);
  //debugmessage("SequenceComplement: %s\n", SequenceComplement);
  //debugmessage("\nLength: %d\n",Length);
  
  
  
  
  
  /* based on number of sequences in file use different approach */
  if(rc==0) /* only one sequence in file */
  {
	  paramset.multisequencefile = 0;
	  paramset.sequenceordinal = 1;
	  /* call trf and return */
	  
	  /* progress */
	  if(paramset.multisequencefile)
	  {
		  sprintf(line,"\nScanning Sequence %d...",
			  paramset.sequenceordinal);
		  fprintf(stderr,"%s", line);
	  }
	  else
	  {
		  fprintf(stderr,"\nScanning...");
	  }
	  fflush(stderr);
	  
	  process_sequence(&seq);
	  sfree(seq.sequence);
      sfree(seq.sequencecomplement);
	  fclose(srcfp);
	  paramset.running = 0;
      i=1;


      /* print the file to stdout */
      if(paramset.ngs && paramset.datafile)
        {

	       fprintf(stdout,"@%s\n",seq.name);

               /* generate the parameter string to be used in file names */
               sprintf(paramstring,"%d.%d.%d.%d.%d.%d.%d.%d",
                  paramset.match,paramset.mismatch,paramset.indel,
                  paramset.PM,paramset.PI,paramset.minscore,paramset.maxlength,paramset.maxloop);

                sprintf(outd,"%s.%s.dat",prefix,paramstring);
                outdfp = fopen(outd,"r");
                if (NULL==outdfp) {fprintf(stderr,"\nUnable to open data file %s. Aborting!",outd); exit(1); }
                while(1)
                 {
                         a = getc(outdfp);
                         if(a==EOF) break;
                         putc(a,stdout);
                }
                fclose(outdfp);
                
                /* remove intermediary file */
                remove(outd);
         }


	paramset.endstatus = CTRL_SUCCESS;
  }
  else if (rc>0)/* multiple sequences in file */
  {


	  paramset.multisequencefile = 1;
	  paramset.sequenceordinal = 1;
	  
	  
	  /*********************************************************
	  *   if there are more files need to produce sumary-style
	  *   output.
	  **********************************************************/
	  
	  /* generate the parameter string to be used in file names */
	  sprintf(paramstring,"%d.%d.%d.%d.%d.%d.%d.%d",
		  paramset.match,paramset.mismatch,paramset.indel,
		  paramset.PM,paramset.PI,paramset.minscore,paramset.maxlength,paramset.maxloop);
	  
	  /* open sumary table file */
if (!paramset.HTMLoff) {
	  sprintf(desth,"%s.%s.summary.html",prefix,paramstring);
	  desthfp = fopen(desth,"w");
             if(desthfp==NULL)
                 {
                          fprintf(stderr,"Unable to open html file for writing in IRFControlRoutine routine!");
                          exit(-1);
                 }

}	  
	  /* open masked file if requested */
	  if(paramset.maskedfile)
	  {
		  sprintf(destm,"%s.%s.mask",prefix,paramstring);
		  destmfp = fopen(destm,"w");
                  if(destmfp==NULL)
                      {
                              fprintf(stderr,"Unable to open mask file for writing in IRFControlRoutine routine!");
                              exit(-1);
                      }
	  }
	  /* open datafile if requested */
	  if(paramset.datafile)
	  {

                   if (paramset.ngs) {
                           destdfp = stdout;
                   } else {
                           sprintf(destd,"%s.%s.dat",prefix,paramstring);
                           destdfp = fopen(destd,"w");
                           if(destdfp==NULL)
                           {
                                   fprintf(stderr,"Unable to open data file for writing in IRFControlRoutine routine!");
                                   exit(-1);
                           }
                   }

	  }

if (!paramset.HTMLoff)  {
	  /* start output of sumary file */
	  fprintf(desthfp,"<HTML>");
	  fprintf(desthfp,"<HEAD>");
	  fprintf(desthfp,"<TITLE>Output Summary</TITLE>");
	  /* fprintf(desthfp,"<BASE TARGET=\"Table\">"); */
	  fprintf(desthfp,"</HEAD>");
	  fprintf(desthfp,"<BODY bgcolor=\"#FBF8BC\">");
	  fprintf(desthfp,"<PRE>");
	  
	  fprintf(desthfp,"\nInverted Repeats Finder Program written by:<CENTER>");
	  fprintf(desthfp,"\nGary Benson");
	  fprintf(desthfp,"\nBioinformatics Program");
	  fprintf(desthfp,"\nBoston University");
	  fprintf(desthfp,"\nVersion %s</CENTER>\n", versionstring);
  	  fprintf(desthfp,"\n\nPlease cite:\nP. E. Warburton, J. Giordano, F. Cheung, Y. Gelfand and G. Benson. \n\"Inverted Repeat Structure of the Human Genome: The X-Chromosome \nContains a Preponderance of Large, Highly Homologous Inverted \nRepeats That Contain Testes Genes\", \nGenome Research, 14:1861-1869, 2004. 10.1101/gr.2542904.\n");
	  
	  
	  fprintf(desthfp,"\n\n<B>Multiple Sequence Summary</B>\n\n");
	  fprintf(desthfp,"Only sequences containing repeats are shown!\n\n");
	  fprintf(desthfp,"Click on sequence description to view repeat table.\n\n");
	  
	  /* print beginning of table */
	  fprintf(desthfp,"<TABLE BORDER=1 CELLSPACING=0 CELLPADDING=0>\n");
	  fprintf(desthfp,"<TR><TD WIDTH=80><CENTER>Sequence\nIndex</CENTER></TD>"
		  "<TD WIDTH=400><CENTER>Sequence\nDescription</CENTER></TD>"
		  "<TD WIDTH=80><CENTER>Number of\nRepeats</CENTER></TD>"
		  "</TR>\n");
}	  
	  
		  /******************************************
		  *   process every sequence in file
	  *******************************************/
	  i=1;
	  for(;;)
	  {

	  //debugmessage("\nSequence: %s\n", seq.sequence); 
	  //debugmessage("\nLength: %d\n",Length);
	  //getch();

		  /* set the prefix to be used for naming of output */
		  sprintf(input,"%s.s%d",prefix,i);
		  strcpy(paramset.inputfilename,input);
		  strcpy(paramset.outputprefix,input);
		  
		  /* progress */
		  if(paramset.multisequencefile)
		  {
			sprintf(line,"\nScanning Sequence %d...",
					paramset.sequenceordinal);
			fprintf(stderr, "%s", line);
		  }
		   else
		  {
			fprintf(stderr,"\nScanning...");
		  }
		 fflush(stderr);

		  /* call the inverted repeats finder routine */
		  process_sequence(&seq);
		  
		  /* append new output to destination files */
		  if(paramset.maskedfile)
		  {
			  /* recreate the name of the masked sequence file */
			  sprintf(outm,"%s.s%d.%s.mask",prefix,i,paramstring);
			  outmfp = fopen(outm,"r");
	                  if (NULL==outmfp) {fprintf(stderr,"\nUnable to open masked file %s. Aborting!",outd); exit(1); }

			  /* copy until end of file */
			  while(1)
			  {
				  a = getc(outmfp);
				  if(a==EOF) break;
				  putc(a,destmfp);
			  }
			  fclose(outmfp);
			  
			  /* remove intermediary file */
			  remove(outm);
		  }
		  if(paramset.datafile)
		  {

			  if (paramset.ngs) { fprintf(destdfp,"@%s\n",seq.name); }

			  sprintf(outd,"%s.s%d.%s.dat",prefix,i,paramstring);
			  outdfp = fopen(outd,"r");
	                  if (NULL==outdfp) {fprintf(stderr,"\nUnable to open data file %s. Aborting!",outd); exit(1); }
        
        // Change by G. Benson 2.14.25
        // added &&(!paramset.ngs)
        // to fix bug with -ngs output for multiple sequences in the same input file. The table entries for the first
        // sequence were reported correctly, but for subsequent sequences, the first 6 entries (or all if there were
        // or fewer) were excluded.  
			  if((i!=1)&&(!paramset.ngs)) /* discard header if not on first sequence, but only if also not ngs */
			  {
				  for(a=0;a<6;a++) fgets(line,256,outdfp);
			  }
			  while(1)
			  {
				  a = getc(outdfp);
				  if(a==EOF) break;
				  putc(a,destdfp);
			  }
			  fclose(outdfp);
			  
			  /* remove intermediary file */
			  remove(outd);
		  }
		  
		  /* print table rows based on repeat count */
		  sprintf(outh,"%s.%s.1.html",input,paramstring);

		  if(paramset.outputcount>0)
		  {
if (!paramset.HTMLoff) {
			  /* print a table raw to the summary table */
			  fprintf(desthfp,"<TR><TD><CENTER>%d</CENTER></TD>"
				  "<TD><CENTER><A TARGET=\"%s\" HREF=\"%s\">%s</A>"
				  "</CENTER></TD><TD><CENTER>%d</CENTER></TD></TR>",
				  i,outh,outh,seq.name,paramset.outputcount);
}
			  foundsome=1;
		  }
		  else
		  {
			  /* remove html files if no output in it */
			  remove(outh);
			  sprintf(line,"%s.%s.1.txt.html",input,paramstring);
			  remove(line);
		  }
		  
		  /* free the data associated with the sequence */
		  sfree(seq.sequence);
		  sfree(seq.sequencecomplement);
		  
		  /* if more sequences load and repeat */
		  if(rc>0)
		  {
			  rc = LoadSequenceFromFile(&seq,srcfp);
			  paramset.sequenceordinal++;
			  i++;
			    
			  /* set the sequence pointer. more global vars! */ 
			  Sequence = seq.sequence-1;					/* start one character before */
			  SequenceComplement=seq.sequencecomplement-1;	/* start one character before */
			  Length=    seq.length;

		  }
		  else
		  {

			  if(rc==-1)
			  {
				  fprintf(stderr,"\nThe file is not in FASTA format!\n\n");
				  exit(0);
			  }
			  if(rc==-2)
			  {
				  fprintf(stderr,"\nCould not allocate memory for sequence!\n\n");
				  exit(0);
			  }

			  break;
		  }
    }

    /* close table and html body */
if (!paramset.HTMLoff) {
    fprintf(desthfp,"\n</TABLE>\n");
    if(!foundsome)
    {
        fprintf(desthfp, "\nNo Repeats Found!<BR>");
    }
    fprintf(desthfp,"\n</BODY></HTML>\n");
}

    /* close files */
	fclose(srcfp);
    if(paramset.maskedfile) fclose(destmfp);
    if(paramset.datafile && !paramset.ngs) fclose(destdfp);

if (!paramset.HTMLoff)
    fclose(desthfp);

    /* set output file name to the summary table */
    strcpy(paramset.outputfilename,desth);

  }
  
  
  
  DWIRF_print_history_stats();
  fprintf(stderr, "\nDW-IRF center diagnostics:\n  centers_passing_interval_tests=%ld\n", DWIRF_centers_passing_interval);
  if (DWIRF_center_csv_fp != NULL) {
    fclose(DWIRF_center_csv_fp);
    DWIRF_center_csv_fp = NULL;
  }

  /* cleanup */
  fprintf(stderr,"\nFreeing Memory...");
  fflush(stderr);

  // There is some memory corruption somewhere in the program that crashes the program during memory release 
  // so we comment for now
  /*
  sfree(S[0]); 
  sfree(S);
  sfree(Bandcenter);

  sfree(AlignPair.textprime);
  sfree(AlignPair.textsecnd);
  sfree(AlignPair.indexprime);
  sfree(AlignPair.indexsecnd);
  free_centerseenlist();
  sfree(Maxcenter3);
  sfree(Mincenter3);
  sfree(Runningmaxcenter3);
  sfree(Runningmincenter3);
  sfree(Oldrunningmaxcenter3);
  sfree(Oldrunningmincenter3);
  ClearCenterlists3();
  for(g=1;g<=NTS;g++) { 
    sfree(Center3[g]);
    sfree(Tuplehash[g]);
    sfree(History[g]);
    sfree(RCcodes);
  }
  sfree(Index);
  sfree(SM);
  sfree(Complement);
  sfree(Complementascii);
*/
  /* finish message */
  fprintf(stderr,"\nDone\n\n");

  /* debug */
#ifdef EASY_LIFE_DEBUG
  sMemorySummary(1);
#endif

  paramset.endstatus = CTRL_SUCCESS;
  return i;

}
/************************************	PrintBanner	*****************************************/
void PrintBanner(void)
{
    fprintf(stderr,"\nInverted Repeats Finder, Version %s", versionstring);
    fprintf(stderr,"\nCopyright (C) Dr. Gary Benson 2002-2025. All rights reserved.\n");

    return;
}

/************************************	GetNamePartAddress	*********************************/
char* GetNamePartAddress(char* name)
{
    int i;
    char *pname;
    #if defined(UNIXCONSOLE)||defined(UNIXGUI)
    char dirsymbol = '/';
    #elif defined(WINDOWSCONSOLE)||defined(WINDOWSGUI)
    char dirsymbol = '\\';
    #endif


    i = strlen(name)-1;
    pname = &name[i];
    while(i>0&&*pname!=dirsymbol)
    {
        pname--;
        i--;
    }
    if(*pname==dirsymbol) pname++;
    return pname;
}

#define COMMAND_PARSE(a) \
        if(!stricmp(av[a],"-t4")) {\
            if (ac>(a+1)) {\
              paramset.t4 = atoi(av[a+1]);\
              if (paramset.t4==0&&av[a+1][0]!='0') ac=100; {/* to force error message */\
                if (paramset.t4<0) paramset.t4=0;\
                /*if (paramset.t4>10000) paramset.t4=10000;*/\
              }\
            } else ac=100; /* to force error message */\
        }\
        else\
        if(!stricmp(av[a],"-t5")) {\
            if (ac>(a+1)) {\
              paramset.t5 = atoi(av[a+1]);\
              if (paramset.t5==0&&av[a+1][0]!='0') ac=100; {/* to force error message */\
                if (paramset.t5<0) paramset.t5=0;\
                /*if (paramset.t5>10000) paramset.t5=10000;*/\
              }\
            } else ac=100; /* to force error message */\
        }\
        else\
        if(!stricmp(av[a],"-t7")) {\
            if (ac>(a+1)) {\
              paramset.t7 = atoi(av[a+1]);\
              if (paramset.t7==0&&av[a+1][0]!='0') ac=100; {/* to force error message */\
                if (paramset.t7<0) paramset.t7=0;\
                /*if (paramset.t7>500000) paramset.t7=500000;*/\
              }\
            } else ac=100; /* to force error message */\
        }\
        else\
        if(!stricmp(av[a],"-i1")) paramset.intcheck=1;\
        else\
        if(!stricmp(av[a],"-i2")) paramset.intcheck=2;\
        else\
        if(!stricmp(av[a],"-a3")) paramset.a3=1;\
        else\
        if(!stricmp(av[a],"-a4")) paramset.a3=2;\
        else\
        if(!stricmp(av[a],"-r0")) paramset.redalg=0;\
        else\
        if(!stricmp(av[a],"-r2")) paramset.redalg=2;\
        else\
        if(!stricmp(av[a],"-h")) paramset.HTMLoff=1;\
        else\
        if(!stricmp(av[a],"-m")) paramset.maskedfile=1;\
        else\
        if(!stricmp(av[a],"-f")) paramset.flankingsequence=1;\
        else\
        if(!stricmp(av[a],"-d")) paramset.datafile=1;\
        else\
        if(!stricmp(av[a],"-l")) paramset.lowercase=1;\
        else\
        if(!stricmp(av[a],"-la")) paramset.la=1;\
        else\
        if(!stricmp(av[a],"-mr")) paramset.mryesno=1;\
        else\
	if(!strcmp(av[a],"-ngs") || !strcmp(av[a],"-Ngs") || !strcmp(av[a],"-NGS") || !strcmp(av[a],"-N") || !strcmp(av[a],"-n")) paramset.ngs=1;\
        else\
        if(!stricmp(av[a],"-gt")) {\
            paramset.gtmatchyesno=1;\
            if (ac>(a+1)) {\
              paramset.gtmatch = atoi(av[a+1]);\
              if (paramset.gtmatch==0&&av[a+1][0]!='0') ac=100; /* to force error message */\
            } else ac=100; /* to force error message */\
        }\
        else\
        if(!stricmp(av[a],"-r")) {\
            if (ac>(a+1)) {\
              paramset.redident = (double)atoi(av[a+1])/100.0;\
                if (paramset.redident<.6) paramset.redident=.6;\
                if (paramset.redident>1.0) paramset.redident=1.0;\
            } else ac=100; /* to force error message */\
        }\
        else \
        if (atoi(av[a])!=0||av[a][0]=='0') /* OK, number field*/\
            {} /* OK */\
        else\
            ac=100; /* to force error message */

int DWIRF_is_integer_arg(char *s)
{
    int i;
    if (s==NULL || s[0]=='\0') return 0;
    i = 0;
    if (s[0]=='-' || s[0]=='+') {
        if (s[1]=='\0') return 0;
        i = 1;
    }
    while(s[i]!='\0') {
        if (s[i]<'0' || s[i]>'9') return 0;
        i++;
    }
    return 1;
}
        

/************************************	main	*********************************************/
int main(int ac, char** av)

{
    int i;
    int option_start;
    int legacy_length_loop_args;
    char *pname;

    PrintBanner();

    paramset.datafile = 0;
    paramset.maskedfile = 0;
    paramset.flankingsequence = 0;
	paramset.lowercase = 0;
    paramset.gtmatchyesno = 0;
    paramset.mryesno = 0;
    paramset.flankinglength = 500;
    paramset.t4=-1;
    paramset.t5=-1;
    paramset.t7=-1;
    paramset.HTMLoff = 0;
    paramset.redident = .9;
    paramset.redalg = 1;
    paramset.a3 = 0;
    paramset.la = 0;
    paramset.intcheck = 0;
    paramset.parameters[0]='\0';
    paramset.ngs=0;

    legacy_length_loop_args = (ac>=10 && DWIRF_is_integer_arg(av[8]) && DWIRF_is_integer_arg(av[9]));
    option_start = legacy_length_loop_args ? 10 : 8;

    if (ac>=option_start+1 && ac <=99)
        for (i=option_start; i<ac; i++) {
            COMMAND_PARSE(i);
            /* forced from inside the macro */
            if (ac==100) break;
        }


#if (defined(UNIXGUI)+defined(UNIXCONSOLE))<1
        paramset.ngs = 0; /* this is for unix systems only */
#endif


    if  (paramset.ngs == 1) {
                paramset.datafile=1;
    }

    if (ac<8||ac>99)
    {
        fprintf(stderr,"\n\nPlease use: %s File Match Mismatch Delta PM PI Minscore [options]\n", av[0]);
        fprintf(stderr,"\nWhere: (all weights, penalties, and scores are positive)");
        fprintf(stderr,"\n  File = sequences input file");
        fprintf(stderr,"\n  Match  = matching weight"); 
        fprintf(stderr,"\n  Mismatch  = mismatching penalty"); 
        fprintf(stderr,"\n  Delta = indel penalty");
        fprintf(stderr,"\n  PM = match probability (whole number)");
        fprintf(stderr,"\n  PI = indel probability (whole number)");
        fprintf(stderr,"\n  Minscore = minimum alignment score to report");
        fprintf(stderr,"\n  DW-IRF no longer exposes legacy MaxLength/MaxLoop as user parameters.");
        fprintf(stderr,"\n  For backward compatibility only, old raw invocations with MaxLength MaxLoop are still accepted.");
        fprintf(stderr,"\n  [options] = one or more of the following :");
        fprintf(stderr,"\n               -m    masked sequence file");
        fprintf(stderr,"\n               -f    flanking sequence");
        fprintf(stderr,"\n               -d    data file");
        fprintf(stderr,"\n               -h    suppress HTML output\n");

	fprintf(stderr,"\n               -l    lowercase letters do not participate in a k-tuple match, but can be part of an alignment");
        fprintf(stderr,"\n               -gt   allow the GT match (gt matching weight must follow immediately after the switch)");
        fprintf(stderr,"\n               -mr   target is mirror repeats");
        fprintf(stderr,"\n               -r    set the identity value of the redundancy algorithm (value 60 to 100 must follow immediately after the switch)\n");

        fprintf(stderr,"\n               -la   lookahead test enabled. Results are slightly different as a repeat might be found at a different interval. Faster.");
        fprintf(stderr,"\n               -a3   perform a third alignment going inward. Produces longer or better alignments. Slower.");
        fprintf(stderr,"\n               -a4   same as a3 but alignment is of maximum narrowband width. Slightly better results than a3. Much slower.");    
        fprintf(stderr,"\n               -i1   Do not stop once a repeat is found at a certain interval and try larger intervals at nearby centers. Better(?) results. Slower.");
        fprintf(stderr,"\n               -i2   Do not stop once a repeat is found at a certain interval and try all intervals at same and nearby centers. Better(?) results. Much slower.");
        fprintf(stderr,"\n               -r0   do not eliminate redundancy from the output");
        fprintf(stderr,"\n               -r2   modified redundancy algorithm, does not remove stuff which is redundant to redundant. Slower and not good for TA repeat regions, would not leave the largest, but a whole bunch.\n");

        fprintf(stderr,"\n               -t4   set the maximum loop separation for tuple of length4 (default 154, separation <=1,000 must follow)");
        fprintf(stderr,"\n               -t5   set the maximum loop separation for tuple of length5 (default 813, separation <=10,000 must follow)");
        fprintf(stderr,"\n               -t7   set the maximum loop separation for tuple of length7 (default 14800, limited by your system's memory, make sure you increase maxloop to the same value)");
#if (defined(UNIXGUI)+defined(UNIXCONSOLE))>=1
        fprintf(stderr,"\n               -ngs  more compact .dat output on multisequence files, returns 0 on success. ");
#endif
        fprintf(stderr,"\n");
        fprintf(stderr,"\nNote the sequence file should be in FASTA format:");
        fprintf(stderr,"\n");
        fprintf(stderr,"\n>Name of sequence");
        fprintf(stderr,"\n   aggaaacctg ccatggcctc ctggtgagct gtcctcatcc actgctcgct gcctctccag");
        fprintf(stderr,"\n   atactctgac ccatggatcc cctgggtgca gccaagccac aatggccatg gcgccgctgt");
        fprintf(stderr,"\n   actcccaccc gccccaccct cctgatcctg ctatggacat ggcctttcca catccctgtg");
        fprintf(stderr,"\n");

        return (ac == 1 || (ac == 2 &&
                (!strcmp(av[1], "--help") || !strcmp(av[1], "-h")))) ? 0 : 2;
    }


    /* store the parameter string */
    size_t parameters_length = 0;
    for (i=2; i<ac; i++)
        parameters_length += strlen(av[i]) + 1;
    if (parameters_length >= sizeof(paramset.parameters)) {
        fprintf(stderr,"\nInput argument list is too long.\n");
        return 2;
    }
    for (i=2; i<ac; i++) {
        strcat(paramset.parameters,av[i]); 
        strcat(paramset.parameters," ");
    }


    /* using these two options together is: 1. confusing  2. does not display correct output */
    /* disallow for now */
    if (paramset.gtmatchyesno && paramset.mryesno) {
        fprintf(stderr,"\n\nSorry, you cannot use -mr and -gt options together.");
        return 2;
    }

    /* get other input parameters */
    if (av[1][0] == '\0') {
        fprintf(stderr,"\nAn input FASTA path is required.\n");
        return 2;
    }
    pname = GetNamePartAddress(av[1]);
    /* Generated filenames include numeric parameters and a sequence suffix. */
    if (pname[0] == '\0' || strlen(av[1]) >= _MAX_PATH || strlen(pname) >= _MAX_PATH - 128) {
        fprintf(stderr,"\nInput FASTA path must have a filename and fit the native output buffers.\n");
        return 2;
    }
    for (i=2; i<option_start; i++) {
        errno = 0;
        long value = strtol(av[i], NULL, 10);
        if (!DWIRF_is_integer_arg(av[i]) || errno == ERANGE || value < INT_MIN || value > INT_MAX) {
            fprintf(stderr,"\nExpected an integer parameter in range, got '%s'.\n", av[i]);
            return 2;
        }
    }
    strcpy(paramset.inputfilename,av[1]);
    strcpy(paramset.outputprefix,pname);
    paramset.match    = atoi(av[2]);
    paramset.mismatch = atoi(av[3]);
    paramset.indel    = atoi(av[4]);
    paramset.PM = atoi(av[5]);
    paramset.PI = atoi(av[6]);
    paramset.minscore = atoi(av[7]);
    paramset.maxlength = 2000000; /* internal alignment buffer default, not a DW-IRF biological filter */
    paramset.maxloop = 2147483647; /* legacy report-loop filter is disabled in DW-IRF cleanup */
    if (legacy_length_loop_args) {
        paramset.maxlength = atoi(av[8]);
        paramset.maxloop = atoi(av[9]);
    }
    paramset.guihandle=0;


    /* set the matrix length*/
    if (paramset.maxlength<10000) paramset.maxlength=10000;
    MAXWRAPLENGTH = paramset.maxlength;
    /* Note1: we do another check inside the control routine to make sure MAXWRAPLENGTH 
       is not lorger then the sequence length, might save us memory */
    /* Note2: there might be multiple sequence so we'll use the file size instead */

    /* loop must be larger than 10,000 */
    //paramset.maxloop = max(10000,paramset.maxloop);
    //paramset.maxloop = min(100000,paramset.maxloop);

    /* call the fuction that controls execution */
    if (paramset.ngs) {

            int rc = IRFControlRoutine();
            DWIRF_shared_mmap_unregister_worker();

            if (DWIRF_runtime_limit_reached)
                    return 124;

            if (rc>=1)
                    return 0;
            if (rc==0)
                    return CTRL_NOTHINGPROCESSED;
            else
                    return rc;
    } else {
            int rc = IRFControlRoutine();
            DWIRF_shared_mmap_unregister_worker();
            if (DWIRF_runtime_limit_reached)
                    return 124;
            return rc;
    }


}
