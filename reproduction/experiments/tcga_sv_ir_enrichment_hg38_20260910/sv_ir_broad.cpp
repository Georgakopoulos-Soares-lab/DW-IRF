#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using std::string;

static const std::vector<string> CHROMS = {
    "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12",
    "chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22","chrX","chrY"
};
static const std::vector<string> STRATA = {
    "all", "++", "+-", "-+", "--", "interchromosomal", "unknown"
};
static const std::array<string, 4> METRICS = {
    "any_arm_breakpoint", "neither_breakpoint_in_arm", "exactly_one_breakpoint_in_arm", "both_breakpoints_in_arms"
};

struct Callset {
    int tumor = -1;
    std::array<long long, 7> denominators{};
};

struct Event {
    int callset = -1;
    int chrom1 = -1;
    int pos1 = 0;
    int chrom2 = -1;
    int pos2 = 0;
    int stratum = 0;
};

struct UnionIndex {
    std::vector<int> starts;
    std::vector<int> ends;

    bool contains(int pos) const {
        auto it = std::upper_bound(starts.begin(), starts.end(), pos);
        if (it == starts.begin()) return false;
        size_t i = static_cast<size_t>((it - starts.begin()) - 1);
        return pos <= ends[i];
    }
};

static std::vector<string> split_tab(const string& line) {
    std::vector<string> out;
    size_t start = 0;
    while (true) {
        size_t pos = line.find('\t', start);
        if (pos == string::npos) {
            out.push_back(line.substr(start));
            return out;
        }
        out.push_back(line.substr(start, pos - start));
        start = pos + 1;
    }
}

static std::unordered_map<string, int> header_map(const string& line) {
    std::unordered_map<string, int> out;
    auto fields = split_tab(line);
    for (int i = 0; i < static_cast<int>(fields.size()); ++i) out[fields[i]] = i;
    return out;
}

static int chrom_index(const string& chrom) {
    for (int i = 0; i < static_cast<int>(CHROMS.size()); ++i) if (CHROMS[i] == chrom) return i;
    return -1;
}

static int stratum_index(const string& value) {
    for (int i = 0; i < static_cast<int>(STRATA.size()); ++i) if (STRATA[i] == value) return i;
    return -1;
}

static uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static int offset_for(uint64_t seed, int callset, int chrom, int chrom_size) {
    uint64_t key = seed ^ (static_cast<uint64_t>(callset + 1) * 0xd6e8feb86659fd93ULL)
                        ^ (static_cast<uint64_t>(chrom + 1) * 0xa5a3564e27f8862fULL);
    return static_cast<int>(splitmix64(key) % static_cast<uint64_t>(chrom_size));
}

static int shift_pos(int pos, int offset, int chrom_size) {
    return static_cast<int>(((static_cast<long long>(pos) - 1 + offset) % chrom_size) + 1);
}

static std::vector<int> read_chrom_sizes(const string& path) {
    std::vector<int> sizes(CHROMS.size(), 0);
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open chromosome sizes: " + path);
    string chrom;
    int size = 0;
    while (in >> chrom >> size) {
        int i = chrom_index(chrom);
        if (i >= 0) sizes[i] = size;
    }
    for (int i = 0; i < static_cast<int>(sizes.size()); ++i) {
        if (sizes[i] <= 0) throw std::runtime_error("Missing chromosome size for " + CHROMS[i]);
    }
    return sizes;
}

static std::vector<UnionIndex> read_unions(const string& dir) {
    std::vector<UnionIndex> indexes(CHROMS.size());
    for (int c = 0; c < static_cast<int>(CHROMS.size()); ++c) {
        std::ifstream in(dir + "/" + CHROMS[c] + ".ir_arm_union.tsv");
        if (!in) throw std::runtime_error("Cannot open IR union for " + CHROMS[c]);
        string line;
        std::getline(in, line);
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            auto f = split_tab(line);
            if (f.size() < 3) continue;
            indexes[c].starts.push_back(std::stoi(f[1]));
            indexes[c].ends.push_back(std::stoi(f[2]));
        }
    }
    return indexes;
}

static std::vector<Callset> read_callsets(const string& path, int& tumor_count) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open callsets: " + path);
    string line;
    std::getline(in, line);
    auto h = header_map(line);
    std::vector<Callset> out;
    tumor_count = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto f = split_tab(line);
        int idx = std::stoi(f[h.at("callset_index")]);
        if (idx != static_cast<int>(out.size())) throw std::runtime_error("Callset indices are not dense");
        Callset cs;
        cs.tumor = std::stoi(f[h.at("tumor_index")]);
        tumor_count = std::max(tumor_count, cs.tumor + 1);
        cs.denominators[0] = std::stoll(f[h.at("events_all")]);
        for (int s = 1; s <= 4; ++s) cs.denominators[s] = std::stoll(f[h.at("events_intra_" + STRATA[s])]);
        for (const auto& orientation : {"++", "+-", "-+", "--", "unknown"}) {
            cs.denominators[5] += std::stoll(f[h.at("events_inter_" + string(orientation))]);
        }
        cs.denominators[6] = std::stoll(f[h.at("events_intra_unknown")]);
        out.push_back(cs);
    }
    return out;
}

static std::vector<Event> read_events(const string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open events: " + path);
    string line;
    std::getline(in, line);
    auto h = header_map(line);
    std::vector<Event> out;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto f = split_tab(line);
        string stratum = f[h.at("chrom_relation")] == "inter" ? "interchromosomal" : f[h.at("orientation")];
        int si = stratum_index(stratum);
        int c1 = chrom_index(f[h.at("chrom1")]);
        int c2 = chrom_index(f[h.at("chrom2")]);
        if (si < 0 || c1 < 0 || c2 < 0) throw std::runtime_error("Unexpected event stratum or chromosome");
        out.push_back({
            std::stoi(f[h.at("callset_index")]), c1, std::stoi(f[h.at("pos1")]),
            c2, std::stoi(f[h.at("pos2")]), si
        });
    }
    return out;
}

static void write_scope(
    std::ofstream& out,
    const string& model,
    int iteration,
    uint64_t seed,
    const string& scope,
    const string& population,
    bool include_orientation_strata,
    const std::vector<Callset>& callsets,
    int tumor_count,
    const std::vector<std::array<long long, 7>>& denominators,
    const std::vector<std::vector<int>>& numerators
) {
    for (int metric = 0; metric < 4; ++metric) {
        int stratum_count = include_orientation_strata ? static_cast<int>(STRATA.size()) : 1;
        for (int s = 0; s < stratum_count; ++s) {
            std::vector<double> tumor_sum(tumor_count, 0.0);
            std::vector<int> tumor_evaluable_callsets(tumor_count, 0);
            long long pooled_positive = 0;
            long long pooled_total = 0;
            for (int c = 0; c < static_cast<int>(callsets.size()); ++c) {
                long long denom = denominators[c][s];
                if (denom <= 0) continue;
                int n = numerators[metric * STRATA.size() + s][c];
                tumor_sum[callsets[c].tumor] += static_cast<double>(n) / static_cast<double>(denom);
                tumor_evaluable_callsets[callsets[c].tumor]++;
                pooled_positive += n;
                pooled_total += denom;
            }
            double cohort_sum = 0.0;
            int evaluable_tumors = 0;
            for (int t = 0; t < tumor_count; ++t) {
                if (tumor_evaluable_callsets[t] == 0) continue;
                cohort_sum += tumor_sum[t] / tumor_evaluable_callsets[t];
                evaluable_tumors++;
            }
            double cohort = evaluable_tumors ? cohort_sum / evaluable_tumors : std::numeric_limits<double>::quiet_NaN();
            out << model << '\t' << iteration << '\t' << seed << '\t' << scope << '\t' << population << '\t'
                << STRATA[s] << '\t'
                << METRICS[metric] << '\t' << cohort << '\t' << evaluable_tumors << '\t'
                << pooled_positive << '\t' << pooled_total << '\n';
        }
    }
}

int main(int argc, char** argv) {
    string events_path, callsets_path, union_dir, chrom_sizes_path, out_path, file_observed_path;
    int iteration_start = 0;
    int iteration_end = 0;
    uint64_t seed_base = 20260910ULL;
    bool observed = false;
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--events") events_path = argv[++i];
        else if (arg == "--callsets") callsets_path = argv[++i];
        else if (arg == "--union-dir") union_dir = argv[++i];
        else if (arg == "--chrom-sizes") chrom_sizes_path = argv[++i];
        else if (arg == "--out") out_path = argv[++i];
        else if (arg == "--file-observed-out") file_observed_path = argv[++i];
        else if (arg == "--iteration-start") iteration_start = std::stoi(argv[++i]);
        else if (arg == "--iteration-end") iteration_end = std::stoi(argv[++i]);
        else if (arg == "--seed-base") seed_base = std::stoull(argv[++i]);
        else if (arg == "--observed") observed = true;
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (events_path.empty() || callsets_path.empty() || union_dir.empty() || chrom_sizes_path.empty() || out_path.empty()) {
        throw std::runtime_error("Missing required arguments");
    }
    const auto chrom_sizes = read_chrom_sizes(chrom_sizes_path);
    const auto indexes = read_unions(union_dir);
    int tumor_count = 0;
    const auto callsets = read_callsets(callsets_path, tumor_count);
    const auto events = read_events(events_path);
    std::vector<std::array<long long, 7>> global_denoms(callsets.size());
    for (int c = 0; c < static_cast<int>(callsets.size()); ++c) global_denoms[c] = callsets[c].denominators;
    std::vector<std::vector<std::array<long long, 7>>> chrom_denoms(
        CHROMS.size(), std::vector<std::array<long long, 7>>(callsets.size())
    );
    for (const auto& ev : events) {
        if (ev.chrom1 != ev.chrom2) continue;
        chrom_denoms[ev.chrom1][ev.callset][0]++;
        chrom_denoms[ev.chrom1][ev.callset][ev.stratum]++;
    }
    std::cerr << "[sv_ir_broad] callsets=" << callsets.size() << " tumors=" << tumor_count
              << " events=" << events.size() << "\n";

    std::ofstream out(out_path);
    out << "model\titeration\tseed\tscope\tscope_population\torientation_stratum\tmetric\ttumor_weighted_value\t"
           "evaluable_tumors\tpooled_positive_events\tpooled_total_events\n";

    auto run = [&](const string& model, int iteration, uint64_t seed, bool shift) {
        std::vector<std::vector<int>> numerators(4 * STRATA.size(), std::vector<int>(callsets.size(), 0));
        std::vector<std::vector<std::vector<int>>> chrom_numerators(
            CHROMS.size(),
            std::vector<std::vector<int>>(4 * STRATA.size(), std::vector<int>(callsets.size(), 0))
        );
        long long separation_failures = 0;
        for (const auto& ev : events) {
            int p1 = ev.pos1;
            int p2 = ev.pos2;
            if (shift) {
                int off1 = offset_for(seed, ev.callset, ev.chrom1, chrom_sizes[ev.chrom1]);
                int off2 = offset_for(seed, ev.callset, ev.chrom2, chrom_sizes[ev.chrom2]);
                p1 = shift_pos(p1, off1, chrom_sizes[ev.chrom1]);
                p2 = shift_pos(p2, off2, chrom_sizes[ev.chrom2]);
                if (ev.chrom1 == ev.chrom2) {
                    long long before = (static_cast<long long>(ev.pos2) - ev.pos1 + chrom_sizes[ev.chrom1]) % chrom_sizes[ev.chrom1];
                    long long after = (static_cast<long long>(p2) - p1 + chrom_sizes[ev.chrom1]) % chrom_sizes[ev.chrom1];
                    if (before != after) separation_failures++;
                }
            }
            bool hit1 = indexes[ev.chrom1].contains(p1);
            bool hit2 = indexes[ev.chrom2].contains(p2);
            std::array<int, 4> positive = {hit1 || hit2, !hit1 && !hit2, hit1 != hit2, hit1 && hit2};
            for (int metric = 0; metric < 4; ++metric) {
                if (!positive[metric]) continue;
                numerators[metric * STRATA.size()][ev.callset]++;
                numerators[metric * STRATA.size() + ev.stratum][ev.callset]++;
                if (ev.chrom1 == ev.chrom2) {
                    chrom_numerators[ev.chrom1][metric * STRATA.size()][ev.callset]++;
                    chrom_numerators[ev.chrom1][metric * STRATA.size() + ev.stratum][ev.callset]++;
                }
            }
        }
        if (separation_failures) throw std::runtime_error("Intrachromosomal separation validation failed");
        write_scope(out, model, iteration, seed, "genome", "all_sv_events", true, callsets, tumor_count, global_denoms, numerators);
        for (int chrom_i = 0; chrom_i < static_cast<int>(CHROMS.size()); ++chrom_i) {
            write_scope(
                out, model, iteration, seed, CHROMS[chrom_i], "intrachromosomal_events_on_scope_chromosome",
                false, callsets, tumor_count, chrom_denoms[chrom_i], chrom_numerators[chrom_i]
            );
        }

        if (!file_observed_path.empty() && !shift) {
            std::ofstream file_out(file_observed_path);
            file_out << "callset_index\torientation_stratum\tmetric\tpositive_events\ttotal_events\tevent_rate\n";
            for (int c = 0; c < static_cast<int>(callsets.size()); ++c) {
                for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) {
                    long long denom = global_denoms[c][s];
                    if (denom <= 0) continue;
                    for (int metric = 0; metric < 4; ++metric) {
                        int n = numerators[metric * STRATA.size() + s][c];
                        file_out << c << '\t' << STRATA[s] << '\t' << METRICS[metric] << '\t'
                                 << n << '\t' << denom << '\t' << static_cast<double>(n) / denom << '\n';
                    }
                }
            }
        }
    };

    if (observed) run("observed", 0, seed_base, false);
    for (int iteration = iteration_start; iteration <= iteration_end && iteration_start > 0; ++iteration) {
        uint64_t seed = seed_base + static_cast<uint64_t>(iteration);
        run("circular_shift_null", iteration, seed, true);
        if (iteration == iteration_start || iteration == iteration_end || iteration % 10 == 0) {
            std::cerr << "[sv_ir_broad] iteration " << iteration << "/" << iteration_end << "\n";
        }
    }
    return 0;
}
