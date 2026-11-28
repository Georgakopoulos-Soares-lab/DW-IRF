#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using std::string;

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

static int column(const std::vector<string>& header, const string& name) {
    for (int i = 0; i < static_cast<int>(header.size()); ++i) {
        if (header[i] == name) return i;
    }
    throw std::runtime_error("Missing IR column: " + name);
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

int main(int argc, char** argv) {
    string ir_root, chrom, out_path;
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--ir-root") ir_root = argv[++i];
        else if (arg == "--chrom") chrom = argv[++i];
        else if (arg == "--out") out_path = argv[++i];
        else throw std::runtime_error("Unknown argument: " + arg);
    }
    if (ir_root.empty() || chrom.empty() || out_path.empty()) {
        throw std::runtime_error("Required: --ir-root --chrom --out");
    }

    const string ir_path = find_ir_path(ir_root, chrom);
    std::ifstream in(ir_path);
    string line;
    if (!std::getline(in, line)) throw std::runtime_error("Empty IR table: " + ir_path);
    const auto header = split_tab(line);
    const int ils = column(header, "left_start");
    const int ile = column(header, "left_end");
    const int irs = column(header, "right_start");
    const int ire = column(header, "right_end");
    const int max_col = std::max(std::max(ils, ile), std::max(irs, ire));

    std::vector<std::pair<int, int>> intervals;
    long long ir_count = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto fields = split_tab(line);
        if (static_cast<int>(fields.size()) <= max_col) continue;
        int ls = std::stoi(fields[ils]);
        int le = std::stoi(fields[ile]);
        int rs = std::stoi(fields[irs]);
        int re = std::stoi(fields[ire]);
        if (le < ls || re < rs) throw std::runtime_error("Invalid IR coordinates");
        intervals.push_back({ls, le});
        intervals.push_back({rs, re});
        ++ir_count;
    }
    std::sort(intervals.begin(), intervals.end());

    std::ofstream out(out_path);
    if (!out) throw std::runtime_error("Cannot write " + out_path);
    out << "chrom\tstart\tend\n";
    long long union_bp = 0;
    long long merged_count = 0;
    if (!intervals.empty()) {
        int start = intervals[0].first;
        int end = intervals[0].second;
        for (size_t i = 1; i < intervals.size(); ++i) {
            if (intervals[i].first <= end + 1) {
                end = std::max(end, intervals[i].second);
            } else {
                out << chrom << '\t' << start << '\t' << end << '\n';
                union_bp += static_cast<long long>(end) - start + 1;
                ++merged_count;
                start = intervals[i].first;
                end = intervals[i].second;
            }
        }
        out << chrom << '\t' << start << '\t' << end << '\n';
        union_bp += static_cast<long long>(end) - start + 1;
        ++merged_count;
    }
    std::cerr << "[ir_union] " << chrom << " IRs=" << ir_count
              << " merged_intervals=" << merged_count << " union_bp=" << union_bp << "\n";
    return 0;
}
