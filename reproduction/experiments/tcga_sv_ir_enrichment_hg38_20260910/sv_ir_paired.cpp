#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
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
static const std::array<string, 6> STRATA = {"all", "++", "+-", "-+", "--", "unknown"};
enum ArmPart { LEFT = 1, RIGHT = 2 };

struct Callset {
    int tumor = -1;
    std::array<long long, 6> denominators{};
};

struct Event {
    long long event_index = -1;
    int callset = -1;
    int source_line = 0;
    int p1 = 0;
    int p2 = 0;
    int stratum = 0;
    string strand1;
    string strand2;
    string alt1;
    string alt2;
};

struct IR {
    string catalog_id;
    int ls = 0;
    int le = 0;
    int rs = 0;
    int re = 0;
};

struct Arm {
    int s = 0;
    int e = 0;
    int ir = -1;
    int part = 0;
};

struct PairHit {
    int left_ir = -1;
    int right_ir = -1;
    int b_left = 0;
    int b_right = 0;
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

static int local_stratum_index(const string& orientation) {
    if (orientation == "++") return 1;
    if (orientation == "+-") return 2;
    if (orientation == "-+") return 3;
    if (orientation == "--") return 4;
    return 5;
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

static int coarse_log2_bin(int value) {
    if (value <= 0) return 0;
    int lg = 0;
    while (value > 1) {
        value >>= 1;
        ++lg;
    }
    return lg / 2;
}

static string find_ir_path(const string& root, const string& chrom) {
    const std::vector<string> candidates = {
        root + "/dup_cache_only/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
        root + "/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
        root + "/data/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
    };
    for (const auto& path : candidates) {
        std::ifstream in(path);
        if (in) return path;
    }
    throw std::runtime_error("Cannot find IR table for " + chrom);
}

class ArmIndex {
public:
    explicit ArmIndex(int chrom_size) : bins_((chrom_size + bin_size_ - 1) / bin_size_ + 1) {}

    void load(const string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open IR table: " + path);
        string line;
        if (!std::getline(in, line)) throw std::runtime_error("Empty IR table");
        auto h = header_map(line);
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            auto f = split_tab(line);
            IR ir{
                f[h.at("raw_call_id")],
                std::stoi(f[h.at("left_start")]), std::stoi(f[h.at("left_end")]),
                std::stoi(f[h.at("right_start")]), std::stoi(f[h.at("right_end")])
            };
            if (ir.rs < ir.ls) {
                std::swap(ir.ls, ir.rs);
                std::swap(ir.le, ir.re);
            }
            int id = static_cast<int>(irs.size());
            irs.push_back(ir);
            add_arm(ir.ls, ir.le, id, LEFT);
            add_arm(ir.rs, ir.re, id, RIGHT);
        }
    }

    std::vector<Arm> hits(int pos) const {
        std::vector<Arm> out;
        int bin = (pos - 1) / bin_size_;
        if (bin < 0 || bin >= static_cast<int>(bins_.size())) return out;
        for (const auto& arm : bins_[bin]) {
            if (arm.s <= pos && pos <= arm.e) out.push_back(arm);
        }
        return out;
    }

    std::vector<IR> irs;

private:
    static constexpr int bin_size_ = 100000;
    std::vector<std::vector<Arm>> bins_;

    void add_arm(int start, int end, int ir, int part) {
        Arm arm{start, end, ir, part};
        int first = std::max(0, (start - 1) / bin_size_);
        int last = std::min(static_cast<int>(bins_.size()) - 1, (end - 1) / bin_size_);
        for (int bin = first; bin <= last; ++bin) bins_[bin].push_back(arm);
    }
};

class PairingCandidates {
public:
    explicit PairingCandidates(const ArmIndex& index) : index_(index) {
        for (int i = 0; i < static_cast<int>(index_.irs.size()); ++i) {
            const IR& ir = index_.irs[i];
            by_right_len_[coarse_log2_bin(ir.re - ir.rs + 1)].push_back({ir.rs, i});
        }
        for (auto& entry : by_right_len_) std::sort(entry.second.begin(), entry.second.end());
    }

    int partner_for(int left_ir, uint64_t seed) const {
        const IR& left = index_.irs[left_ir];
        int right_bin = coarse_log2_bin(left.re - left.rs + 1);
        int spacer_bin = coarse_log2_bin(std::max(1, left.rs - left.le));
        auto found = by_right_len_.find(right_bin);
        if (found == by_right_len_.end()) return -1;
        const auto& bucket = found->second;
        long long low_sep = 1LL << std::min(30, 2 * spacer_bin);
        long long high_sep = (1LL << std::min(31, 2 * spacer_bin + 2)) - 1;
        int low_pos = static_cast<int>(std::min<long long>(std::numeric_limits<int>::max(), static_cast<long long>(left.le) + low_sep));
        int high_pos = static_cast<int>(std::min<long long>(std::numeric_limits<int>::max(), static_cast<long long>(left.le) + high_sep));
        auto lo = std::lower_bound(bucket.begin(), bucket.end(), std::make_pair(low_pos, -1));
        auto hi = std::upper_bound(bucket.begin(), bucket.end(), std::make_pair(high_pos, std::numeric_limits<int>::max()));
        long long n = hi - lo;
        if (n <= 0) return -1;
        uint64_t key = splitmix64(seed ^ (static_cast<uint64_t>(left_ir + 1) * 0x94d049bb133111ebULL));
        long long pick = static_cast<long long>(key % static_cast<uint64_t>(n));
        int candidate = (lo + pick)->second;
        return candidate;
    }

private:
    const ArmIndex& index_;
    std::map<int, std::vector<std::pair<int, int>>> by_right_len_;
};

static double homology_d(const IR& left, const IR& right, int b_left, int b_right) {
    double u_left = static_cast<double>(b_left - left.ls) / static_cast<double>(left.le - left.ls + 1);
    double u_right = static_cast<double>(right.re - b_right) / static_cast<double>(right.re - right.rs + 1);
    return std::abs(u_left - u_right);
}

static std::vector<PairHit> actual_pairs(const std::vector<Arm>& h1, const std::vector<Arm>& h2, int p1, int p2) {
    std::vector<PairHit> out;
    for (const auto& a : h1) {
        for (const auto& b : h2) {
            if (a.ir != b.ir || a.part == b.part) continue;
            if (a.part == LEFT) out.push_back({a.ir, b.ir, p1, p2});
            else out.push_back({b.ir, a.ir, p2, p1});
        }
    }
    return out;
}

static std::vector<PairHit> randomized_pairs(
    const std::vector<Arm>& h1,
    const std::vector<Arm>& h2,
    int p1,
    int p2,
    const PairingCandidates& candidates,
    uint64_t seed
) {
    std::vector<PairHit> out;
    for (const auto& a : h1) {
        for (const auto& b : h2) {
            if (a.part == LEFT && b.part == RIGHT && candidates.partner_for(a.ir, seed) == b.ir) {
                out.push_back({a.ir, b.ir, p1, p2});
            } else if (a.part == RIGHT && b.part == LEFT && candidates.partner_for(b.ir, seed) == a.ir) {
                out.push_back({b.ir, a.ir, p2, p1});
            }
        }
    }
    return out;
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
        for (int s = 1; s < static_cast<int>(STRATA.size()); ++s) {
            cs.denominators[s] = std::stoll(f[h.at("events_intra_" + STRATA[s])]);
        }
        out.push_back(cs);
    }
    return out;
}

static std::vector<Event> read_events(const string& path, const string& chrom) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open events: " + path);
    string line;
    std::getline(in, line);
    auto h = header_map(line);
    std::vector<Event> out;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto f = split_tab(line);
        if (f[h.at("chrom1")] != chrom || f[h.at("chrom2")] != chrom) throw std::runtime_error("Wrong chromosome in event shard");
        int si = local_stratum_index(f[h.at("orientation")]);
        if (si < 0) continue;
        out.push_back({
            std::stoll(f[h.at("event_index")]), std::stoi(f[h.at("callset_index")]),
            std::stoi(f[h.at("source_line")]), std::stoi(f[h.at("pos1")]), std::stoi(f[h.at("pos2")]),
            si, f[h.at("strand1")], f[h.at("strand2")], f[h.at("alt1")], f[h.at("alt2")]
        });
    }
    return out;
}

static int read_chrom_size(const string& path, const string& chrom) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open chromosome sizes: " + path);
    string c;
    int size = 0;
    while (in >> c >> size) if (c == chrom) return size;
    throw std::runtime_error("Missing chromosome size for " + chrom);
}

struct WeightInfo {
    std::array<int, 6> evaluable_tumors{};
    std::vector<std::array<int, 6>> evaluable_callsets_by_tumor;
};

static WeightInfo make_global_weights(const std::vector<Callset>& callsets, int tumor_count) {
    WeightInfo info;
    info.evaluable_callsets_by_tumor.resize(tumor_count);
    for (const auto& cs : callsets) {
        for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) if (cs.denominators[s] > 0) info.evaluable_callsets_by_tumor[cs.tumor][s]++;
    }
    for (int t = 0; t < tumor_count; ++t) {
        for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) if (info.evaluable_callsets_by_tumor[t][s] > 0) info.evaluable_tumors[s]++;
    }
    return info;
}

static WeightInfo make_local_weights(
    const std::vector<Callset>& callsets,
    int tumor_count,
    const std::vector<std::array<long long, 6>>& local_denoms
) {
    WeightInfo info;
    info.evaluable_callsets_by_tumor.resize(tumor_count);
    for (int c = 0; c < static_cast<int>(callsets.size()); ++c) {
        for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) if (local_denoms[c][s] > 0) info.evaluable_callsets_by_tumor[callsets[c].tumor][s]++;
    }
    for (int t = 0; t < tumor_count; ++t) {
        for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) if (info.evaluable_callsets_by_tumor[t][s] > 0) info.evaluable_tumors[s]++;
    }
    return info;
}

int main(int argc, char** argv) {
    string events_path, callsets_path, ir_root, chrom_sizes_path, chrom, stats_path, d_path, mapping_path, file_observed_path;
    int iteration_start = 0;
    int iteration_end = 0;
    int pairing_start = 0;
    int pairing_end = 0;
    uint64_t seed_base = 20260910ULL;
    bool observed = false;
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--events") events_path = argv[++i];
        else if (arg == "--callsets") callsets_path = argv[++i];
        else if (arg == "--ir-root") ir_root = argv[++i];
        else if (arg == "--chrom-sizes") chrom_sizes_path = argv[++i];
        else if (arg == "--chrom") chrom = argv[++i];
        else if (arg == "--stats-out") stats_path = argv[++i];
        else if (arg == "--d-out") d_path = argv[++i];
        else if (arg == "--mapping-out") mapping_path = argv[++i];
        else if (arg == "--file-observed-out") file_observed_path = argv[++i];
        else if (arg == "--iteration-start") iteration_start = std::stoi(argv[++i]);
        else if (arg == "--iteration-end") iteration_end = std::stoi(argv[++i]);
        else if (arg == "--pairing-start") pairing_start = std::stoi(argv[++i]);
        else if (arg == "--pairing-end") pairing_end = std::stoi(argv[++i]);
        else if (arg == "--seed-base") seed_base = std::stoull(argv[++i]);
        else if (arg == "--observed") observed = true;
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (events_path.empty() || callsets_path.empty() || ir_root.empty() || chrom_sizes_path.empty()
        || chrom.empty() || stats_path.empty() || d_path.empty()) {
        throw std::runtime_error("Missing required arguments");
    }
    int cidx = chrom_index(chrom);
    if (cidx < 0) throw std::runtime_error("Unexpected chromosome: " + chrom);
    int chrom_size = read_chrom_size(chrom_sizes_path, chrom);
    int tumor_count = 0;
    auto callsets = read_callsets(callsets_path, tumor_count);
    auto events = read_events(events_path, chrom);
    for (const auto& ev : events) {
        if (ev.p1 < 1 || ev.p1 > chrom_size || ev.p2 < 1 || ev.p2 > chrom_size) {
            throw std::runtime_error("Breakpoint outside chromosome bounds");
        }
    }
    ArmIndex index(chrom_size);
    index.load(find_ir_path(ir_root, chrom));
    PairingCandidates candidates(index);
    std::cerr << "[sv_ir_paired] " << chrom << " IRs=" << index.irs.size()
              << " events=" << events.size() << " callsets=" << callsets.size() << " tumors=" << tumor_count << "\n";

    std::vector<std::array<long long, 6>> local_denoms(callsets.size());
    for (const auto& ev : events) {
        local_denoms[ev.callset][0]++;
        if (ev.stratum != 0) local_denoms[ev.callset][ev.stratum]++;
    }
    WeightInfo global_weights = make_global_weights(callsets, tumor_count);
    WeightInfo local_weights = make_local_weights(callsets, tumor_count, local_denoms);

    std::ofstream stats(stats_path);
    std::ofstream d_out(d_path);
    stats << "model\titeration\tseed\tchrom\torientation_stratum\tmetric\t"
             "tumor_weighted_genome_contribution\ttumor_weighted_chrom_value\t"
             "evaluable_tumors_genome\tevaluable_tumors_chrom\tpooled_positive_events\t"
             "pooled_total_events_global\tpooled_total_events_chrom\n";
    d_out << "model\titeration\tseed\tchrom\tevent_index\tcallset_index\torientation_stratum\td_homology_min\n";

    auto run = [&](const string& model, int iteration, uint64_t seed, bool circular, bool pairing) {
        std::vector<std::array<int, 6>> positive(callsets.size());
        long long separation_failures = 0;
        for (const auto& ev : events) {
            int p1 = ev.p1;
            int p2 = ev.p2;
            if (circular) {
                int offset = offset_for(seed, ev.callset, cidx, chrom_size);
                p1 = shift_pos(p1, offset, chrom_size);
                p2 = shift_pos(p2, offset, chrom_size);
                long long before = (static_cast<long long>(ev.p2) - ev.p1 + chrom_size) % chrom_size;
                long long after = (static_cast<long long>(p2) - p1 + chrom_size) % chrom_size;
                if (before != after) separation_failures++;
            }
            auto h1 = index.hits(p1);
            auto h2 = index.hits(p2);
            auto pairs = pairing ? randomized_pairs(h1, h2, p1, p2, candidates, seed)
                                 : actual_pairs(h1, h2, p1, p2);
            if (pairs.empty()) continue;
            positive[ev.callset][0]++;
            if (ev.stratum != 0) positive[ev.callset][ev.stratum]++;
            double best = std::numeric_limits<double>::infinity();
            for (const auto& pair : pairs) {
                best = std::min(best, homology_d(index.irs[pair.left_ir], index.irs[pair.right_ir], pair.b_left, pair.b_right));
            }
            d_out << model << '\t' << iteration << '\t' << seed << '\t' << chrom << '\t'
                  << ev.event_index << '\t' << ev.callset << '\t' << STRATA[ev.stratum] << '\t' << best << '\n';
        }
        if (separation_failures) throw std::runtime_error("Intrachromosomal separation validation failed");

        for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) {
            double genome_contribution = 0.0;
            double chrom_value = 0.0;
            long long pooled_positive = 0;
            long long pooled_global = 0;
            long long pooled_local = 0;
            for (int c = 0; c < static_cast<int>(callsets.size()); ++c) {
                int n = positive[c][s];
                pooled_positive += n;
                pooled_global += callsets[c].denominators[s];
                pooled_local += local_denoms[c][s];
                int tumor = callsets[c].tumor;
                if (callsets[c].denominators[s] > 0 && global_weights.evaluable_tumors[s] > 0) {
                    genome_contribution += static_cast<double>(n) / callsets[c].denominators[s]
                        / global_weights.evaluable_callsets_by_tumor[tumor][s]
                        / global_weights.evaluable_tumors[s];
                }
                if (local_denoms[c][s] > 0 && local_weights.evaluable_tumors[s] > 0) {
                    chrom_value += static_cast<double>(n) / local_denoms[c][s]
                        / local_weights.evaluable_callsets_by_tumor[tumor][s]
                        / local_weights.evaluable_tumors[s];
                }
            }
            stats << model << '\t' << iteration << '\t' << seed << '\t' << chrom << '\t' << STRATA[s]
                  << "\tsame_ir_paired_arm_breakpoint\t" << genome_contribution << '\t' << chrom_value << '\t'
                  << global_weights.evaluable_tumors[s] << '\t' << local_weights.evaluable_tumors[s] << '\t'
                  << pooled_positive << '\t' << pooled_global << '\t' << pooled_local << '\n';
        }

        if (!file_observed_path.empty() && !circular && !pairing) {
            std::ofstream file_out(file_observed_path);
            file_out << "chrom\tcallset_index\torientation_stratum\tpaired_events\ttotal_events_chrom\n";
            for (int c = 0; c < static_cast<int>(callsets.size()); ++c) {
                for (int s = 0; s < static_cast<int>(STRATA.size()); ++s) {
                    if (local_denoms[c][s] == 0 && positive[c][s] == 0) continue;
                    file_out << chrom << '\t' << c << '\t' << STRATA[s] << '\t'
                             << positive[c][s] << '\t' << local_denoms[c][s] << '\n';
                }
            }
        }
    };

    if (observed) {
        run("observed", 0, seed_base, false, false);
        if (!mapping_path.empty()) {
            std::ofstream mapping(mapping_path);
            mapping << "chrom\tevent_index\tcallset_index\tsource_line\tstrand1\tstrand2\talt1\talt2\t"
                       "ir_index\tir_catalog_id\t"
                       "left_start\tleft_end\tright_start\tright_end\tleft_breakpoint\tright_breakpoint\t"
                       "u_left\tu_right_reversed\td_homology\tis_min_for_event\n";
            for (const auto& ev : events) {
                auto h1 = index.hits(ev.p1);
                auto h2 = index.hits(ev.p2);
                auto pairs = actual_pairs(h1, h2, ev.p1, ev.p2);
                double best = std::numeric_limits<double>::infinity();
                std::vector<double> ds;
                for (const auto& pair : pairs) {
                    double d = homology_d(index.irs[pair.left_ir], index.irs[pair.right_ir], pair.b_left, pair.b_right);
                    ds.push_back(d);
                    best = std::min(best, d);
                }
                for (int i = 0; i < static_cast<int>(pairs.size()); ++i) {
                    const auto& pair = pairs[i];
                    const IR& left = index.irs[pair.left_ir];
                    const IR& right = index.irs[pair.right_ir];
                    double u_left = static_cast<double>(pair.b_left - left.ls) / (left.le - left.ls + 1);
                    double u_right = static_cast<double>(right.re - pair.b_right) / (right.re - right.rs + 1);
                    mapping << chrom << '\t' << ev.event_index << '\t' << ev.callset << '\t' << ev.source_line << '\t'
                            << ev.strand1 << '\t' << ev.strand2 << '\t' << ev.alt1 << '\t' << ev.alt2 << '\t'
                            << pair.left_ir << '\t' << left.catalog_id << '\t'
                            << left.ls << '\t' << left.le << '\t' << right.rs << '\t' << right.re << '\t'
                            << pair.b_left << '\t' << pair.b_right << '\t' << u_left << '\t' << u_right << '\t'
                            << ds[i] << '\t' << (ds[i] == best ? 1 : 0) << '\n';
                }
            }
        }
    }
    for (int iteration = iteration_start; iteration <= iteration_end && iteration_start > 0; ++iteration) {
        uint64_t seed = seed_base + static_cast<uint64_t>(iteration);
        run("circular_shift_null", iteration, seed, true, false);
        if (iteration == iteration_start || iteration == iteration_end || iteration % 10 == 0) {
            std::cerr << "[sv_ir_paired] " << chrom << " circular " << iteration << "/" << iteration_end << "\n";
        }
    }
    for (int iteration = pairing_start; iteration <= pairing_end && pairing_start > 0; ++iteration) {
        uint64_t seed = seed_base + 900000000ULL + static_cast<uint64_t>(cidx) * 1000003ULL + static_cast<uint64_t>(iteration);
        run("ir_pairing_null", iteration, seed, false, true);
        if (iteration == pairing_start || iteration == pairing_end || iteration % 10 == 0) {
            std::cerr << "[sv_ir_paired] " << chrom << " pairing " << iteration << "/" << pairing_end << "\n";
        }
    }
    return 0;
}
