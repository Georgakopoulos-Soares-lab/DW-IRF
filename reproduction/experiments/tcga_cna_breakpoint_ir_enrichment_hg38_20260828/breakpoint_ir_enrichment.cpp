#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using std::string;

static const std::vector<string> CHROMS = {
    "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12",
    "chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22","chrX","chrY"
};
static const std::array<string, 3> CNA_TYPES = {"all", "gain", "loss"};
static const std::array<string, 6> LEN_BINS = {"all_lengths", "lt_100kb", "100kb_1Mb", "1Mb_10Mb", "10Mb_50Mb", "gt_50Mb"};
static const std::array<string, 5> DIST_BINS = {"inside_arm", "0_1kb", "1_10kb", "10_50kb", "50_100kb"};
static const std::array<string, 4> BOUNDARY_TYPES = {"left_outer", "left_inner", "right_inner", "right_outer"};

enum CnaType { ALL=0, GAIN=1, LOSS=2 };
enum ArmPart { LEFT=1, RIGHT=2 };
enum BoundaryType { LEFT_OUTER=0, LEFT_INNER=1, RIGHT_INNER=2, RIGHT_OUTER=3 };

struct Event {
    string event_id;
    string sample;
    int start = 0;
    int end = 0;
    int len = 0;
    int typ = 0;
    int len_bin = 0;
};

struct Group {
    string sample;
    std::vector<int> event_indices;
};

struct Arm {
    int s = 0;
    int e = 0;
    int ir = 0;
    int part = 0;
};

struct IR {
    int ls = 0;
    int le = 0;
    int rs = 0;
    int re = 0;
};

struct BoundaryPoint {
    int pos = 0;
    int boundary_type = 0;
    int arm_s = 0;
    int arm_e = 0;
};

struct PairedHit {
    int left_ir = 0;
    int right_ir = 0;
    int b_left = 0;
    int b_right = 0;
};

struct Pairing {
    std::vector<int> right_for_left_ir;
    uint64_t seed = 0;
};

static int coarse_log2_bin(int x);

struct CountPack {
    long long total_events[3][6]{};
    long long total_breakpoints[3][6]{};
    long long any_arm[3][6]{};
    long long exactly_one_arm_bp[3][6]{};
    long long both_bp_in_arms[3][6]{};
    long long paired_same_ir[3][6]{};
    long long single_arm_outside_same_ir[3][6]{};
    long long homology_count[3][6]{};
    long long homology_le_005[3][6]{};
    long long homology_le_010[3][6]{};
    long long homology_le_020[3][6]{};
    long long homology_hist[3][6][100]{};
    long long boundary_counts[3][6][4][5]{};
};

static std::vector<string> split_tab(const string& line) {
    std::vector<string> out;
    size_t start = 0;
    while (true) {
        size_t pos = line.find('\t', start);
        if (pos == string::npos) {
            out.push_back(line.substr(start));
            break;
        }
        out.push_back(line.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

static int chrom_index(const string& chrom) {
    for (int i = 0; i < (int)CHROMS.size(); ++i) {
        if (CHROMS[i] == chrom) return i;
    }
    return -1;
}

static int cna_type_index(const string& alt) {
    if (alt == "gain") return GAIN;
    if (alt == "loss") return LOSS;
    return -1;
}

static int length_bin(int len) {
    if (len < 100000) return 1;
    if (len <= 1000000) return 2;
    if (len <= 10000000) return 3;
    if (len <= 50000000) return 4;
    return 5;
}

static int shift_pos(int pos, int offset, int chrom_size) {
    return (int)(((long long)pos - 1 + offset) % chrom_size) + 1;
}

static int circular_len(int start, int end, int chrom_size) {
    if (start <= end) return end - start + 1;
    return chrom_size - start + 1 + end;
}

static int read_chrom_size(const string& chrom_dir, const string& chrom_sizes_path, const string& chrom) {
    if (!chrom_sizes_path.empty()) {
        std::ifstream in(chrom_sizes_path);
        if (!in) throw std::runtime_error("Cannot open chrom sizes: " + chrom_sizes_path);
        string c;
        int n = 0;
        while (in >> c >> n) {
            if (c == chrom) return n;
        }
        throw std::runtime_error("Chromosome not found in chrom sizes: " + chrom);
    }
    std::vector<string> candidates = {
        chrom_dir + "/" + chrom + ".hs1.fa.fai",
        chrom_dir + "/" + chrom + ".hg38.fa.fai",
        chrom_dir + "/" + chrom + ".fa.fai",
    };
    for (const auto& path : candidates) {
        std::ifstream in(path);
        if (!in) continue;
        string name;
        int size = 0;
        in >> name >> size;
        if (size > 0) return size;
    }
    throw std::runtime_error("Cannot find FAI for " + chrom + " under " + chrom_dir);
}

static string find_ir_path(const string& ir_root, const string& chrom) {
    std::vector<string> candidates = {
        ir_root + "/dup_cache_only/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
        ir_root + "/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
        ir_root + "/data/" + chrom + "/tables/all_arm1000_contained_filtered_compact.tsv",
    };
    for (const auto& path : candidates) {
        std::ifstream in(path);
        if (in) return path;
    }
    throw std::runtime_error("Cannot find IR table for " + chrom + " under " + ir_root);
}

struct ArmIndex {
    int chrom_size = 0;
    int bin_size = 100000;
    std::vector<IR> irs;
    std::vector<std::vector<Arm>> bins;
    std::vector<BoundaryPoint> boundaries[4];

    ArmIndex(int chrom_size_) : chrom_size(chrom_size_) {
        bins.resize((chrom_size + bin_size - 1) / bin_size + 2);
    }

    void add_arm(int s, int e, int ir, int part) {
        Arm a{s, e, ir, part};
        int b0 = std::max(0, (s - 1) / bin_size);
        int b1 = std::min((int)bins.size() - 1, (e - 1) / bin_size);
        for (int b = b0; b <= b1; ++b) bins[b].push_back(a);
    }

    void load(const string& ir_path) {
        std::ifstream in(ir_path);
        if (!in) throw std::runtime_error("Cannot open IR table: " + ir_path);
        string line;
        std::getline(in, line);
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            auto f = split_tab(line);
            if (f.size() < 9) continue;
            IR ir;
            ir.ls = std::stoi(f[5]);
            ir.le = std::stoi(f[6]);
            ir.rs = std::stoi(f[7]);
            ir.re = std::stoi(f[8]);
            if (ir.rs < ir.ls) {
                std::swap(ir.ls, ir.rs);
                std::swap(ir.le, ir.re);
            }
            int id = (int)irs.size();
            irs.push_back(ir);
            add_arm(ir.ls, ir.le, id, LEFT);
            add_arm(ir.rs, ir.re, id, RIGHT);
            boundaries[LEFT_OUTER].push_back({ir.ls, LEFT_OUTER, ir.ls, ir.le});
            boundaries[LEFT_INNER].push_back({ir.le, LEFT_INNER, ir.ls, ir.le});
            boundaries[RIGHT_INNER].push_back({ir.rs, RIGHT_INNER, ir.rs, ir.re});
            boundaries[RIGHT_OUTER].push_back({ir.re, RIGHT_OUTER, ir.rs, ir.re});
        }
        for (auto& xs : boundaries) {
            std::sort(xs.begin(), xs.end(), [](const BoundaryPoint& a, const BoundaryPoint& b) {
                return a.pos < b.pos;
            });
        }
    }

    std::vector<Arm> arm_hits(int pos) const {
        std::vector<Arm> out;
        int b = (pos - 1) / bin_size;
        if (b < 0 || b >= (int)bins.size()) return out;
        for (const auto& arm : bins[b]) {
            if (arm.s <= pos && pos <= arm.e) out.push_back(arm);
        }
        return out;
    }

    int distance_bin_for_boundary(int pos, int boundary_type) const {
        const auto& xs = boundaries[boundary_type];
        if (xs.empty()) return -1;
        int best_dist = std::numeric_limits<int>::max();
        auto eval = [&](const BoundaryPoint& bp) {
            int d = std::abs(pos - bp.pos);
            if (d < best_dist) best_dist = d;
        };
        BoundaryPoint key;
        key.pos = pos;
        auto it = std::lower_bound(xs.begin(), xs.end(), key, [](const BoundaryPoint& a, const BoundaryPoint& b) {
            return a.pos < b.pos;
        });
        for (int k = -3; k <= 3; ++k) {
            auto jt = it;
            if (k < 0) {
                int back = -k;
                if ((int)(jt - xs.begin()) < back) continue;
                jt -= back;
            } else {
                jt += k;
                if (jt >= xs.end()) continue;
            }
            eval(*jt);
        }
        if (best_dist <= 1000) return 1;
        if (best_dist <= 10000) return 2;
        if (best_dist <= 50000) return 3;
        if (best_dist <= 100000) return 4;
        return -1;
    }
};

struct PairingCandidateIndex {
    std::map<int, std::vector<std::pair<int, int>>> right_start_by_len_bin;

    explicit PairingCandidateIndex(const ArmIndex& index) {
        for (int i = 0; i < (int)index.irs.size(); ++i) {
            const IR& ir = index.irs[i];
            int r_bin = coarse_log2_bin(ir.re - ir.rs + 1);
            right_start_by_len_bin[r_bin].push_back({ir.rs, i});
        }
        for (auto& kv : right_start_by_len_bin) {
            std::sort(kv.second.begin(), kv.second.end());
        }
    }
};

static std::vector<Event> read_events(const string& cnv_path, long long& duplicate_rows, long long& neutral_rows, int max_events) {
    std::ifstream in(cnv_path);
    if (!in) throw std::runtime_error("Cannot open CNA table: " + cnv_path);
    string line;
    std::getline(in, line);
    std::vector<Event> events;
    events.reserve(max_events > 0 ? max_events : 1000000);
    std::unordered_set<string> seen;
    seen.reserve(max_events > 0 ? max_events * 2 : 2000000);
    duplicate_rows = 0;
    neutral_rows = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto f = split_tab(line);
        if (f.size() < 10) continue;
        string key = f[2] + "\t" + f[3] + "\t" + f[4] + "\t" + f[5] + "\t" + f[7] + "\t" + f[8] + "\t" + f[9];
        if (!seen.insert(key).second) {
            duplicate_rows++;
            continue;
        }
        int typ = cna_type_index(f[9]);
        if (typ < 0) {
            neutral_rows++;
            continue;
        }
        int start = std::stoi(f[4]);
        int end = std::stoi(f[5]);
        int len = end - start + 1;
        events.push_back({f[0], f[2], start, end, len, typ, length_bin(len)});
        if (max_events > 0 && (int)events.size() >= max_events) break;
    }
    std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
        if (a.sample != b.sample) return a.sample < b.sample;
        if (a.start != b.start) return a.start < b.start;
        return a.end < b.end;
    });
    return events;
}

static std::vector<Group> make_groups(const std::vector<Event>& events) {
    std::vector<Group> groups;
    for (int i = 0; i < (int)events.size(); ++i) {
        if (groups.empty() || groups.back().sample != events[i].sample) {
            groups.push_back({events[i].sample, {}});
        }
        groups.back().event_indices.push_back(i);
    }
    return groups;
}

static void add_by_type_len(long long arr[3][6], int typ, int len_bin, long long value=1) {
    arr[ALL][0] += value;
    arr[ALL][len_bin] += value;
    arr[typ][0] += value;
    arr[typ][len_bin] += value;
}

static void add_boundary(CountPack& counts, int typ, int len_bin, int boundary_type, int dist_bin) {
    if (dist_bin < 0) return;
    counts.boundary_counts[ALL][0][boundary_type][dist_bin]++;
    counts.boundary_counts[ALL][len_bin][boundary_type][dist_bin]++;
    counts.boundary_counts[typ][0][boundary_type][dist_bin]++;
    counts.boundary_counts[typ][len_bin][boundary_type][dist_bin]++;
}

static void add_homology(CountPack& counts, int typ, int len_bin, double d) {
    int bin = (int)std::floor(d * 100.0);
    if (bin < 0) bin = 0;
    if (bin > 99) bin = 99;
    for (auto key : std::array<std::pair<int,int>, 4>{{{ALL,0}, {ALL,len_bin}, {typ,0}, {typ,len_bin}}}) {
        int t = key.first;
        int lb = key.second;
        counts.homology_count[t][lb]++;
        if (d <= 0.05) counts.homology_le_005[t][lb]++;
        if (d <= 0.10) counts.homology_le_010[t][lb]++;
        if (d <= 0.20) counts.homology_le_020[t][lb]++;
        counts.homology_hist[t][lb][bin]++;
    }
}

static double homology_d(const IR& left_ir, const IR& right_ir, int b_left, int b_right) {
    double l_len = (double)(left_ir.le - left_ir.ls + 1);
    double r_len = (double)(right_ir.re - right_ir.rs + 1);
    double u_l = ((double)b_left - (double)left_ir.ls) / l_len;
    double u_r = ((double)right_ir.re - (double)b_right) / r_len;
    return std::abs(u_l - u_r);
}

static std::vector<PairedHit> paired_hits_for_arms(const std::vector<Arm>& h1, const std::vector<Arm>& h2, const ArmIndex& index, const Pairing* pairing, int p1, int p2) {
    std::vector<PairedHit> out;
    if (!pairing) {
        for (const auto& a : h1) {
            for (const auto& b : h2) {
                if (a.ir == b.ir && a.part != b.part) {
                    if (a.part == LEFT) out.push_back({a.ir, b.ir, p1, p2});
                    else out.push_back({b.ir, a.ir, p2, p1});
                }
            }
        }
        return out;
    }
    for (const auto& a : h1) {
        for (const auto& b : h2) {
            if (a.part == LEFT && b.part == RIGHT && pairing->right_for_left_ir[a.ir] == b.ir) {
                out.push_back({a.ir, b.ir, p1, p2});
            } else if (a.part == RIGHT && b.part == LEFT && pairing->right_for_left_ir[b.ir] == a.ir) {
                out.push_back({b.ir, a.ir, p2, p1});
            }
        }
    }
    (void)index;
    return out;
}

static bool single_arm_outside_same_ir(const std::vector<Arm>& h1, const std::vector<Arm>& h2, int p1, int p2, const ArmIndex& index) {
    for (const auto& a : h1) {
        const IR& ir = index.irs[a.ir];
        if (p2 < ir.ls || p2 > ir.re) return true;
    }
    for (const auto& a : h2) {
        const IR& ir = index.irs[a.ir];
        if (p1 < ir.ls || p1 > ir.re) return true;
    }
    return false;
}

static bool has_part(const std::vector<Arm>& hits, int part) {
    for (const auto& hit : hits) {
        if (hit.part == part) return true;
    }
    return false;
}

static void add_boundary_for_pos(CountPack& counts, const ArmIndex& index, int pos, int typ, int len_bin, const std::vector<Arm>& hits) {
    bool in_left = has_part(hits, LEFT);
    bool in_right = has_part(hits, RIGHT);
    add_boundary(counts, typ, len_bin, LEFT_OUTER, in_left ? 0 : index.distance_bin_for_boundary(pos, LEFT_OUTER));
    add_boundary(counts, typ, len_bin, LEFT_INNER, in_left ? 0 : index.distance_bin_for_boundary(pos, LEFT_INNER));
    add_boundary(counts, typ, len_bin, RIGHT_INNER, in_right ? 0 : index.distance_bin_for_boundary(pos, RIGHT_INNER));
    add_boundary(counts, typ, len_bin, RIGHT_OUTER, in_right ? 0 : index.distance_bin_for_boundary(pos, RIGHT_OUTER));
}

static void analyze_event(CountPack& counts, const ArmIndex& index, int p1, int p2, int typ, int len_bin, const Pairing* pairing=nullptr) {
    auto h1 = index.arm_hits(p1);
    auto h2 = index.arm_hits(p2);
    bool hit1 = !h1.empty();
    bool hit2 = !h2.empty();
    add_by_type_len(counts.total_events, typ, len_bin);
    add_by_type_len(counts.total_breakpoints, typ, len_bin, 2);
    if (hit1 || hit2) add_by_type_len(counts.any_arm, typ, len_bin);
    if (hit1 != hit2) add_by_type_len(counts.exactly_one_arm_bp, typ, len_bin);
    if (hit1 && hit2) add_by_type_len(counts.both_bp_in_arms, typ, len_bin);
    if (!pairing && single_arm_outside_same_ir(h1, h2, p1, p2, index)) {
        add_by_type_len(counts.single_arm_outside_same_ir, typ, len_bin);
    }
    auto paired = paired_hits_for_arms(h1, h2, index, pairing, p1, p2);
    if (!paired.empty()) {
        add_by_type_len(counts.paired_same_ir, typ, len_bin);
        double best = std::numeric_limits<double>::infinity();
        for (const auto& ph : paired) {
            const IR& left_ir = index.irs[ph.left_ir];
            const IR& right_ir = index.irs[ph.right_ir];
            best = std::min(best, homology_d(left_ir, right_ir, ph.b_left, ph.b_right));
        }
        if (std::isfinite(best)) add_homology(counts, typ, len_bin, best);
    }
    if (!pairing) {
        add_boundary_for_pos(counts, index, p1, typ, len_bin, h1);
        add_boundary_for_pos(counts, index, p2, typ, len_bin, h2);
    }
}

static void write_observed_paired_mapping_rows(std::ofstream& out, const string& chrom, const std::vector<Event>& events, const ArmIndex& index) {
    for (const auto& ev : events) {
        auto h1 = index.arm_hits(ev.start);
        auto h2 = index.arm_hits(ev.end);
        auto paired = paired_hits_for_arms(h1, h2, index, nullptr, ev.start, ev.end);
        double best = std::numeric_limits<double>::infinity();
        std::vector<double> ds;
        ds.reserve(paired.size());
        for (const auto& ph : paired) {
            const IR& left_ir = index.irs[ph.left_ir];
            const IR& right_ir = index.irs[ph.right_ir];
            double d = homology_d(left_ir, right_ir, ph.b_left, ph.b_right);
            ds.push_back(d);
            best = std::min(best, d);
        }
        for (int i = 0; i < (int)paired.size(); ++i) {
            const PairedHit& ph = paired[i];
            const IR& left_ir = index.irs[ph.left_ir];
            const IR& right_ir = index.irs[ph.right_ir];
            double l_len = (double)(left_ir.le - left_ir.ls + 1);
            double r_len = (double)(right_ir.re - right_ir.rs + 1);
            double u_l = ((double)ph.b_left - (double)left_ir.ls) / l_len;
            double u_r = ((double)right_ir.re - (double)ph.b_right) / r_len;
            out << chrom << "\t" << ev.event_id << "\t" << ev.sample << "\t"
                << CNA_TYPES[ev.typ] << "\t" << LEN_BINS[ev.len_bin] << "\t"
                << ev.start << "\t" << ev.end << "\t" << ev.len << "\t"
                << ph.left_ir << "\t" << left_ir.ls << "\t" << left_ir.le << "\t" << right_ir.rs << "\t" << right_ir.re << "\t"
                << ph.b_left << "\t" << ph.b_right << "\t"
                << u_l << "\t" << u_r << "\t" << ds[i] << "\t" << (ds[i] == best ? 1 : 0) << "\n";
        }
    }
}

static int coarse_log2_bin(int x) {
    if (x <= 0) return 0;
    int lg = 0;
    while (x > 1) {
        x >>= 1;
        lg++;
    }
    return lg / 2;
}

static Pairing make_pairing_null(const ArmIndex& index, const PairingCandidateIndex& candidate_index, uint64_t seed) {
    Pairing pairing;
    pairing.right_for_left_ir.resize(index.irs.size());
    for (int i = 0; i < (int)index.irs.size(); ++i) pairing.right_for_left_ir[i] = i;
    std::mt19937_64 rng(seed);
    for (int i = 0; i < (int)index.irs.size(); ++i) {
        const IR& left_ir = index.irs[i];
        int wanted_r_bin = coarse_log2_bin(left_ir.re - left_ir.rs + 1);
        int wanted_sep_bin = coarse_log2_bin(std::max(0, left_ir.rs - left_ir.le - 1) + 1);
        auto bucket_it = candidate_index.right_start_by_len_bin.find(wanted_r_bin);
        if (bucket_it == candidate_index.right_start_by_len_bin.end()) continue;
        const auto& bucket = bucket_it->second;
        long long sep_low = 1LL << std::min(30, 2 * wanted_sep_bin);
        long long sep_high = (1LL << std::min(31, 2 * wanted_sep_bin + 2)) - 1;
        int low_pos = (int)std::min<long long>(std::numeric_limits<int>::max(), (long long)left_ir.le + sep_low);
        int high_pos = (int)std::min<long long>(std::numeric_limits<int>::max(), (long long)left_ir.le + sep_high);
        auto lo = std::lower_bound(bucket.begin(), bucket.end(), std::make_pair(low_pos, -1));
        auto hi = std::upper_bound(bucket.begin(), bucket.end(), std::make_pair(high_pos, std::numeric_limits<int>::max()));
        long long n = hi - lo;
        if (n <= 0) continue;
        std::uniform_int_distribution<long long> pick(0, n - 1);
        for (int attempt = 0; attempt < 8; ++attempt) {
            int candidate = (lo + pick(rng))->second;
            if (candidate != i) {
                pairing.right_for_left_ir[i] = candidate;
                break;
            }
        }
        if (pairing.right_for_left_ir[i] == i && n > 1) {
            int first = lo->second;
            pairing.right_for_left_ir[i] = first == i ? (lo + 1)->second : first;
        }
    }
    pairing.seed = seed;
    return pairing;
}

static void write_count_rows(
    std::ofstream& out,
    const string& chrom,
    const string& model,
    int iteration,
    uint64_t seed,
    const CountPack& c,
    bool include_nonpair_metrics
) {
    std::array<std::pair<string, const long long (*)[6]>, 5> metrics = {{
        {"any_arm_breakpoint", c.any_arm},
        {"exactly_one_breakpoint_in_arm", c.exactly_one_arm_bp},
        {"both_breakpoints_in_arms", c.both_bp_in_arms},
        {"same_ir_paired_arm_breakpoint", c.paired_same_ir},
        {"single_arm_breakpoint_outside_same_ir", c.single_arm_outside_same_ir},
    }};
    for (const auto& metric : metrics) {
        if (!include_nonpair_metrics && metric.first != "same_ir_paired_arm_breakpoint") continue;
        for (int typ = 0; typ < 3; ++typ) {
            for (int lb = 0; lb < 6; ++lb) {
                long long total = c.total_events[typ][lb];
                long long n = metric.second[typ][lb];
                double value = total ? (double)n / (double)total : std::numeric_limits<double>::quiet_NaN();
                out << chrom << "\t" << model << "\t" << iteration << "\t" << seed << "\t"
                    << CNA_TYPES[typ] << "\t" << LEN_BINS[lb] << "\t" << metric.first << "\t"
                    << n << "\t" << total << "\t" << value << "\n";
            }
        }
    }
}

static void write_homology_rows(std::ofstream& stats, std::ofstream& hist, const string& chrom, const string& model, int iteration, uint64_t seed, const CountPack& c) {
    for (int typ = 0; typ < 3; ++typ) {
        for (int lb = 0; lb < 6; ++lb) {
            long long n = c.homology_count[typ][lb];
            double f05 = n ? (double)c.homology_le_005[typ][lb] / (double)n : NAN;
            double f10 = n ? (double)c.homology_le_010[typ][lb] / (double)n : NAN;
            double f20 = n ? (double)c.homology_le_020[typ][lb] / (double)n : NAN;
            stats << chrom << "\t" << model << "\t" << iteration << "\t" << seed << "\t"
                  << CNA_TYPES[typ] << "\t" << LEN_BINS[lb] << "\t" << n << "\t"
                  << c.homology_le_005[typ][lb] << "\t" << c.homology_le_010[typ][lb] << "\t"
                  << c.homology_le_020[typ][lb] << "\t" << f05 << "\t" << f10 << "\t" << f20 << "\n";
            for (int b = 0; b < 100; ++b) {
                long long count = c.homology_hist[typ][lb][b];
                if (!count) continue;
                hist << chrom << "\t" << model << "\t" << iteration << "\t" << seed << "\t"
                     << CNA_TYPES[typ] << "\t" << LEN_BINS[lb] << "\t"
                     << (double)b / 100.0 << "\t" << (double)(b + 1) / 100.0 << "\t" << count << "\n";
            }
        }
    }
}

static void write_boundary_rows(std::ofstream& out, const string& chrom, const string& model, int iteration, uint64_t seed, const CountPack& c) {
    for (int typ = 0; typ < 3; ++typ) {
        for (int lb = 0; lb < 6; ++lb) {
            long long total = c.total_breakpoints[typ][lb];
            for (int bt = 0; bt < 4; ++bt) {
                for (int db = 0; db < 5; ++db) {
                    long long n = c.boundary_counts[typ][lb][bt][db];
                    double value = total ? (double)n / (double)total : NAN;
                    out << chrom << "\t" << model << "\t" << iteration << "\t" << seed << "\t"
                        << CNA_TYPES[typ] << "\t" << LEN_BINS[lb] << "\t"
                        << BOUNDARY_TYPES[bt] << "\t" << DIST_BINS[db] << "\t"
                        << n << "\t" << total << "\t" << value << "\n";
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    string out_dir, cnv_dir, ir_root, chrom_dir, chrom_sizes_path, chrom;
    int iterations = 1000;
    int pairing_iterations = 1000;
    int max_events = 0;
    uint64_t seed_base = 20260828ULL;
    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--out-dir") out_dir = argv[++i];
        else if (a == "--cnv-dir") cnv_dir = argv[++i];
        else if (a == "--ir-root") ir_root = argv[++i];
        else if (a == "--chrom-dir") chrom_dir = argv[++i];
        else if (a == "--chrom-sizes") chrom_sizes_path = argv[++i];
        else if (a == "--chrom") chrom = argv[++i];
        else if (a == "--iterations") iterations = std::stoi(argv[++i]);
        else if (a == "--pairing-iterations") pairing_iterations = std::stoi(argv[++i]);
        else if (a == "--seed-base") seed_base = std::stoull(argv[++i]);
        else if (a == "--max-events") max_events = std::stoi(argv[++i]);
        else throw std::runtime_error("Unknown argument: " + a);
    }
    if (out_dir.empty() || cnv_dir.empty() || ir_root.empty() || chrom.empty()) {
        throw std::runtime_error("Missing required arguments");
    }
    int cidx = chrom_index(chrom);
    if (cidx < 0) cidx = 0;
    int chrom_size = read_chrom_size(chrom_dir, chrom_sizes_path, chrom);
    string ir_path = find_ir_path(ir_root, chrom);
    string cnv_path = cnv_dir + "/" + chrom + ".cnv_segments.tsv";

    ArmIndex index(chrom_size);
    index.load(ir_path);
    PairingCandidateIndex pairing_candidate_index(index);
    long long duplicate_rows = 0, neutral_rows = 0;
    auto events = read_events(cnv_path, duplicate_rows, neutral_rows, max_events);
    auto groups = make_groups(events);
    std::cerr << "[breakpoint_ir] " << chrom << ": " << index.irs.size() << " IRs, "
              << events.size() << " gain/loss CNAs, " << groups.size() << " sample groups\n";

    string mkdir_cmd = "mkdir -p '" + out_dir + "/results/by_chrom' '" + out_dir + "/metadata'";
    if (system(mkdir_cmd.c_str()) != 0) throw std::runtime_error("mkdir failed");
    string prefix = out_dir + "/results/by_chrom/" + chrom;
    std::ofstream counts_out(prefix + ".breakpoint_counts.tsv");
    std::ofstream hom_stats_out(prefix + ".homologous_offset_stats.tsv");
    std::ofstream hom_hist_out(prefix + ".homologous_offset_hist.tsv");
    std::ofstream boundary_out(prefix + ".boundary_distance_counts.tsv");
    std::ofstream paired_detail_out(prefix + ".paired_homology_mappings.tsv");
    counts_out << "chrom\tmodel\titeration\tseed\tcna_type\tlength_stratum\tmetric\tevent_count\ttotal_cna_count\tevent_fraction\n";
    hom_stats_out << "chrom\tmodel\titeration\tseed\tcna_type\tlength_stratum\tpaired_cna_count\td_le_005_count\td_le_010_count\td_le_020_count\tfrac_d_le_005\tfrac_d_le_010\tfrac_d_le_020\n";
    hom_hist_out << "chrom\tmodel\titeration\tseed\tcna_type\tlength_stratum\td_bin_start\td_bin_end\tcount\n";
    boundary_out << "chrom\tmodel\titeration\tseed\tcna_type\tlength_stratum\tboundary_type\tdistance_bin\tbreakpoint_count\ttotal_breakpoints\tbreakpoint_fraction\n";
    paired_detail_out << "chrom\tevent_id\taliquot_id\tcna_type\tlength_stratum\tcna_start\tcna_end\tcna_length_bp\tir_index\tleft_start\tleft_end\tright_start\tright_end\tleft_breakpoint\tright_breakpoint\tu_left\tu_right_reversed\td_homology\tis_min_for_cna\n";

    CountPack observed;
    for (const auto& ev : events) analyze_event(observed, index, ev.start, ev.end, ev.typ, ev.len_bin);
    write_count_rows(counts_out, chrom, "observed", 0, seed_base + cidx, observed, true);
    write_homology_rows(hom_stats_out, hom_hist_out, chrom, "observed", 0, seed_base + cidx, observed);
    write_boundary_rows(boundary_out, chrom, "observed", 0, seed_base + cidx, observed);
    write_observed_paired_mapping_rows(paired_detail_out, chrom, events, index);

    long long length_validation_failures = 0;
    for (int it = 1; it <= iterations; ++it) {
        uint64_t seed = seed_base + (uint64_t)cidx * 1000003ULL + (uint64_t)it;
        std::mt19937_64 rng(seed);
        std::uniform_int_distribution<int> dist(0, chrom_size - 1);
        CountPack null_counts;
        for (const auto& group : groups) {
            int offset = dist(rng);
            for (int event_i : group.event_indices) {
                const Event& ev = events[event_i];
                int ns = shift_pos(ev.start, offset, chrom_size);
                int ne = shift_pos(ev.end, offset, chrom_size);
                if (circular_len(ns, ne, chrom_size) != ev.len) length_validation_failures++;
                analyze_event(null_counts, index, ns, ne, ev.typ, ev.len_bin);
            }
        }
        write_count_rows(counts_out, chrom, "circular_shift_null", it, seed, null_counts, true);
        write_homology_rows(hom_stats_out, hom_hist_out, chrom, "circular_shift_null", it, seed, null_counts);
        write_boundary_rows(boundary_out, chrom, "circular_shift_null", it, seed, null_counts);
        if (it == 1 || it % 100 == 0 || it == iterations) {
            std::cerr << "[breakpoint_ir] " << chrom << " circular iteration " << it << "/" << iterations << "\n";
        }
    }

    for (int it = 1; it <= pairing_iterations; ++it) {
        uint64_t seed = seed_base + 900000000ULL + (uint64_t)cidx * 1000003ULL + (uint64_t)it;
        Pairing pairing = make_pairing_null(index, pairing_candidate_index, seed);
        CountPack pair_counts;
        for (const auto& ev : events) analyze_event(pair_counts, index, ev.start, ev.end, ev.typ, ev.len_bin, &pairing);
        write_count_rows(counts_out, chrom, "ir_pairing_null", it, seed, pair_counts, false);
        write_homology_rows(hom_stats_out, hom_hist_out, chrom, "ir_pairing_null", it, seed, pair_counts);
        if (it == 1 || it % 100 == 0 || it == pairing_iterations) {
            std::cerr << "[breakpoint_ir] " << chrom << " pairing iteration " << it << "/" << pairing_iterations << "\n";
        }
    }

    std::ofstream meta(out_dir + "/metadata/" + chrom + ".validation.json");
    meta << "{\n"
         << "  \"chrom\": \"" << chrom << "\",\n"
         << "  \"chrom_size\": " << chrom_size << ",\n"
         << "  \"ir_calls\": " << index.irs.size() << ",\n"
         << "  \"gain_loss_cna_events_after_dedup\": " << events.size() << ",\n"
         << "  \"sample_chrom_groups\": " << groups.size() << ",\n"
         << "  \"exact_within_sample_duplicate_rows_removed\": " << duplicate_rows << ",\n"
         << "  \"neutral_rows_excluded\": " << neutral_rows << ",\n"
         << "  \"circular_shift_iterations\": " << iterations << ",\n"
         << "  \"pairing_null_iterations\": " << pairing_iterations << ",\n"
         << "  \"length_validation_failures\": " << length_validation_failures << ",\n"
         << "  \"chromosome_preserved_by_construction\": true,\n"
         << "  \"gain_loss_labels_preserved_by_construction\": true,\n"
         << "  \"sample_chrom_counts_preserved_by_construction\": true,\n"
         << "  \"within_sample_chrom_relative_spacing_preserved_by_single_offset\": true,\n"
         << "  \"same_ir_paired_events_require_catalogued_left_right_pair\": true,\n"
         << "  \"right_arm_homologous_offset_reversed\": true,\n"
         << "  \"cna_counted_once_per_event_level_category\": true,\n"
         << "  \"pairing_null_preserves_arm_coordinates\": true\n"
         << "}\n";
    return 0;
}
