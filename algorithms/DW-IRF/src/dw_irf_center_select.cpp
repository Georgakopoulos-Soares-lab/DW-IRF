// Distance-Windowed IRF center-gate diagnostic scanner.
//
// This is not the full IRF executable. It reproduces the DW-IRF t=7 center
// nomination/gating experiment used in our analyses: reverse-complement tuple
// matches are counted only when their displacement d is in [D-W, D+W], then
// IRF-style center interval evidence is scored around center2 = i + j + t.
//
// Use algorithms/DW-IRF/full_source for the editable full DW-IRF run
// with IRF elongation.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <sys/resource.h>
#include <unordered_map>
#include <vector>

#include "../full_source/krunsums2Anewt.h"

// =============================================================================
// CENTER-SCANNER PARAMETERS
// =============================================================================
// K: tuple length. Our DW-IRF experiments use t=7, which is IRF tuple index 3.
constexpr int K = 7;

// NUM_CODES: number of packed DNA k-mers for K using 2-bit encoding.
constexpr int NUM_CODES = 1 << (2 * K);

// PMATCH_FOR_RNKP: IRF-style expected match probability used for the RNKP
// threshold calculation. Keep at 0.80 to match our prior IRF experiments.
constexpr double PMATCH_FOR_RNKP = 0.80;

// PINDEL_FOR_DELTA: indel probability used in IRF's center drift tolerance.
// The curated chrY IR3 validation has indel_fraction ~= 0.093, so the
// DW-IRF chrY default is now 0.10 rather than the earlier synthetic 0.01.
constexpr double PINDEL_FOR_DELTA = 0.10;

// DISTANCE WINDOW: supplied at runtime as --D and --W. A reverse-complement
// tuple match between current position i and historical position j is counted
// only when: i - j in [D - W, D + W].
//
// INTERVAL SIZE: supplied at runtime as --interval-size. In many experiments we
// set interval_size = W, but this scanner exposes it separately because IRF's
// interval size affects RNKP/delta/center scoring, while W affects which seed
// pairs are enumerated. The faithful full DW-IRF runner leaves IRF interval
// behavior inside original IRF.
// =============================================================================

struct Args {
    std::string fasta;
    std::string out_csv;
    std::string details_csv;
    int D = 0;
    int W = 0;
    int interval_size = 0;
};

struct IntervalParams {
    int interval_size;
    int delta;
    int rnkp;
};

struct SuspectDetail {
    int center2;
    int found_at;
    int mate_pos;
    int exact_center_matches;
    int matches_in_interval;
};

double now_seconds() {
    using clock = std::chrono::steady_clock;
    static const auto start = clock::now();
    return std::chrono::duration<double>(clock::now() - start).count();
}

double max_rss_mb() {
    struct rusage usage {};
    getrusage(RUSAGE_SELF, &usage);
    if (usage.ru_maxrss > 10000000) return static_cast<double>(usage.ru_maxrss) / (1024.0 * 1024.0);
    return static_cast<double>(usage.ru_maxrss) / 1024.0;
}

void usage(const char *prog) {
    std::cerr << "usage: " << prog
              << " --fasta input.fa --out-csv out.csv --D N --W N"
              << " [--interval-size N] [--details-csv details.csv]\n";
}

Args parse_args(int argc, char **argv) {
    Args args;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argc) {
                usage(argv[0]);
                std::exit(2);
            }
            return argv[++i];
        };
        if (key == "--fasta") args.fasta = value();
        else if (key == "--out-csv") args.out_csv = value();
        else if (key == "--details-csv") args.details_csv = value();
        else if (key == "--D") args.D = std::stoi(value());
        else if (key == "--W") args.W = std::stoi(value());
        else if (key == "--interval-size") args.interval_size = std::stoi(value());
        else {
            usage(argv[0]);
            std::exit(2);
        }
    }
    if (args.fasta.empty() || args.out_csv.empty() || args.D <= 0 || args.W < 0) {
        usage(argv[0]);
        std::exit(2);
    }
    if (args.interval_size <= 0) args.interval_size = args.W > 0 ? args.W : 1;
    return args;
}

std::string read_fasta(const std::string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("could not open FASTA: " + path);
    std::string seq, line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '>') continue;
        for (char c : line) {
            if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
            seq.push_back(c);
        }
    }
    return seq;
}

int base_value(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

std::vector<int16_t> encode_sequence(const std::string &seq) {
    std::vector<int16_t> codes(seq.size() >= K ? seq.size() - K + 1 : 0, -1);
    int code = 0;
    int valid = 0;
    const int mask = NUM_CODES - 1;
    for (size_t pos = 0; pos < seq.size(); ++pos) {
        int value = base_value(seq[pos]);
        if (value < 0) {
            code = 0;
            valid = 0;
            continue;
        }
        code = ((code << 2) | value) & mask;
        ++valid;
        if (valid >= K) codes[pos - K + 1] = static_cast<int16_t>(code);
    }
    return codes;
}

int rc_code(int code) {
    int out = 0;
    for (int i = 0; i < K; ++i) {
        out = (out << 2) | (3 - (code & 3));
        code >>= 2;
    }
    return out;
}

IntervalParams interval_params(int interval_size) {
    distribution_parameters dist = distribution_k_run_sums_version4(PMATCH_FOR_RNKP, interval_size, K);
    int rnkp = static_cast<int>(dist.exp - 1.65 * std::sqrt(dist.var));
    int delta = static_cast<int>(std::floor(2.3 * std::sqrt(PINDEL_FOR_DELTA * interval_size)));
    return {interval_size, delta, rnkp};
}

int main(int argc, char **argv) {
    try {
        Args args = parse_args(argc, argv);
        double start = now_seconds();
        std::string seq = read_fasta(args.fasta);
        std::vector<int16_t> codes = encode_sequence(seq);
        std::vector<int> rc(NUM_CODES);
        for (int code = 0; code < NUM_CODES; ++code) rc[code] = rc_code(code);
        std::vector<std::vector<int>> positions(NUM_CODES);
        for (int pos = 0; pos < static_cast<int>(codes.size()); ++pos) {
            int code = codes[pos];
            if (code >= 0) positions[code].push_back(pos);
        }

        IntervalParams params = interval_params(args.interval_size);
        int d_min = std::max(1, args.D - args.W);
        int d_max = args.D + args.W;

        std::deque<std::pair<int, int>> active_events;  // found_at, center2
        std::unordered_map<int, int> active_center_counts;
        std::unordered_map<int, SuspectDetail> selected_centers;
        active_center_counts.reserve(1 << 20);
        selected_centers.reserve(1 << 20);

        int64_t total_seed_pairs = 0;
        int64_t tested_candidates = 0;
        int64_t passing_events = 0;
        int max_active_events = 0;

        for (int i = 0; i < static_cast<int>(codes.size()); ++i) {
            int expire_before = i - params.interval_size + 1;
            while (!active_events.empty() && active_events.front().first < expire_before) {
                int center2 = active_events.front().second;
                active_events.pop_front();
                auto found = active_center_counts.find(center2);
                if (found != active_center_counts.end()) {
                    found->second -= 1;
                    if (found->second <= 0) active_center_counts.erase(found);
                }
            }

            int code = codes[i];
            if (code < 0) continue;
            const auto &prior = positions[rc[code]];
            int j_min = std::max(0, i - d_max);
            int j_max = i - d_min;
            if (j_max < 0) continue;
            auto left = std::lower_bound(prior.begin(), prior.end(), j_min);
            auto right = std::upper_bound(prior.begin(), prior.end(), j_max);
            for (auto it = left; it != right; ++it) {
                int center2 = i + *it + K;
                ++total_seed_pairs;
                active_events.emplace_back(i, center2);
                int exact = ++active_center_counts[center2];
                max_active_events = std::max(max_active_events, static_cast<int>(active_events.size()));

                if (2 * i - center2 < 2 * params.rnkp) continue;
                ++tested_candidates;
                int sum = 0;
                bool best_center = true;
                for (int c = center2 - 2 * params.delta; c <= center2 + 2 * params.delta; ++c) {
                    int m = 0;
                    auto found = active_center_counts.find(c);
                    if (found != active_center_counts.end()) m = found->second;
                    if (m > exact) {
                        best_center = false;
                        break;
                    }
                    sum += m;
                }
                if (best_center && sum >= params.rnkp) {
                    ++passing_events;
                    int mate_pos = center2 - i - K;
                    auto current = selected_centers.find(center2);
                    if (current == selected_centers.end() || sum > current->second.matches_in_interval) {
                        selected_centers[center2] = {center2, i, mate_pos, exact, sum};
                    }
                }
            }
        }

        if (!args.details_csv.empty()) {
            std::ofstream details(args.details_csv);
            if (!details) throw std::runtime_error("could not write details CSV: " + args.details_csv);
            details << "D,W,interval_size,tuple,Pindel,delta,rnkp,center2,center_bp,found_at,mate_pos,"
                       "left_seed_start,left_seed_end,right_seed_start,right_seed_end,exact_center_matches,"
                       "matches_in_interval\n";
            std::vector<int> centers;
            centers.reserve(selected_centers.size());
            for (const auto &entry : selected_centers) centers.push_back(entry.first);
            std::sort(centers.begin(), centers.end());
            for (int center2 : centers) {
                const auto &detail = selected_centers[center2];
                int left_seed_start = detail.mate_pos;
                int left_seed_end = detail.mate_pos + K;
                int right_seed_start = detail.found_at;
                int right_seed_end = detail.found_at + K;
                details << args.D << ',' << args.W << ',' << params.interval_size << ','
                        << K << ',' << PINDEL_FOR_DELTA << ',' << params.delta << ',' << params.rnkp << ','
                        << detail.center2 << ',' << (detail.center2 / 2.0) << ','
                        << detail.found_at << ',' << detail.mate_pos << ','
                        << left_seed_start << ',' << left_seed_end << ','
                        << right_seed_start << ',' << right_seed_end << ','
                        << detail.exact_center_matches << ',' << detail.matches_in_interval << '\n';
            }
        }

        std::ofstream out(args.out_csv);
        if (!out) throw std::runtime_error("could not write output CSV: " + args.out_csv);
        out << "D,W,interval_size,tuple,Pindel,delta,rnkp,passed_centers,passing_events,"
               "tested_candidates,total_seed_pairs,max_active_events,runtime_seconds,max_rss_mb,error\n";
        out << args.D << ',' << args.W << ',' << params.interval_size << ','
            << K << ',' << PINDEL_FOR_DELTA << ',' << params.delta << ',' << params.rnkp << ','
            << selected_centers.size() << ',' << passing_events << ',' << tested_candidates << ','
            << total_seed_pairs << ',' << max_active_events << ','
            << (now_seconds() - start) << ',' << max_rss_mb() << ",\n";
        std::cerr << "D=" << args.D << " W=" << args.W
                  << " interval_size=" << params.interval_size
                  << " passed_centers=" << selected_centers.size()
                  << " total_seed_pairs=" << total_seed_pairs
                  << " runtime=" << (now_seconds() - start)
                  << " max_rss_mb=" << max_rss_mb() << "\n";
    } catch (const std::exception &exc) {
        std::cerr << "error: " << exc.what() << "\n";
        return 1;
    }
}
