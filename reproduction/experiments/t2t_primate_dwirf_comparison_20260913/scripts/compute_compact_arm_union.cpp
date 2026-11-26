#include <algorithm>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using i64 = std::int64_t;

static std::vector<std::string_view> split_tabs(const std::string &line) {
    std::vector<std::string_view> fields;
    std::size_t start = 0;
    for (std::size_t pos = 0; pos <= line.size(); ++pos) {
        if (pos == line.size() || line[pos] == '\t') {
            fields.emplace_back(line.data() + start, pos - start);
            start = pos + 1;
        }
    }
    return fields;
}

static i64 parse_i64(std::string_view value, const char *label) {
    i64 parsed = 0;
    const char *begin = value.data();
    const char *end = begin + value.size();
    auto result = std::from_chars(begin, end, parsed);
    if (result.ec != std::errc() || result.ptr != end) {
        throw std::runtime_error(std::string("invalid integer for ") + label + ": " + std::string(value));
    }
    return parsed;
}

static double exact_median(std::vector<i64> &values) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const std::size_t mid = values.size() / 2;
    if (values.size() % 2) return static_cast<double>(values[mid]);
    return (static_cast<double>(values[mid - 1]) + static_cast<double>(values[mid])) / 2.0;
}

int main(int argc, char **argv) {
    if (argc != 6) {
        std::cerr << "usage: compute_compact_arm_union CATALOGUE METADATA SPECIES SUMMARY_TSV CHROM_TSV\n";
        return 2;
    }
    const std::string catalogue_path = argv[1];
    const std::string metadata_path = argv[2];
    const std::string species = argv[3];
    const std::string summary_path = argv[4];
    const std::string chrom_path = argv[5];

    std::ifstream metadata(metadata_path);
    if (!metadata) throw std::runtime_error("cannot open metadata: " + metadata_path);
    std::string line;
    std::getline(metadata, line);
    auto meta_header = split_tabs(line);
    std::unordered_map<std::string, std::size_t> meta_col;
    for (std::size_t i = 0; i < meta_header.size(); ++i) meta_col[std::string(meta_header[i])] = i;
    for (const char *name : {"species", "assembly_version", "chromosome", "chromosome_length"}) {
        if (!meta_col.count(name)) throw std::runtime_error(std::string("missing metadata column: ") + name);
    }

    std::unordered_map<std::string, i64> chrom_lengths;
    std::string assembly;
    i64 genome_bp = 0;
    while (std::getline(metadata, line)) {
        auto fields = split_tabs(line);
        if (fields.size() < meta_header.size()) continue;
        if (fields[meta_col["species"]] != species) continue;
        const std::string chrom(fields[meta_col["chromosome"]]);
        const i64 length = parse_i64(fields[meta_col["chromosome_length"]], "chromosome_length");
        assembly = std::string(fields[meta_col["assembly_version"]]);
        if (!chrom_lengths.emplace(chrom, length).second) throw std::runtime_error("duplicate chromosome: " + chrom);
        genome_bp += length;
    }
    if (chrom_lengths.empty()) throw std::runtime_error("no metadata rows for species: " + species);

    std::ifstream catalogue(catalogue_path);
    if (!catalogue) throw std::runtime_error("cannot open catalogue: " + catalogue_path);
    std::getline(catalogue, line);
    auto header = split_tabs(line);
    std::unordered_map<std::string, std::size_t> col;
    for (std::size_t i = 0; i < header.size(); ++i) col[std::string(header[i])] = i;
    for (const char *name : {"chrom", "left_start", "left_end", "right_start", "right_end", "min_arm_len", "spacer_len"}) {
        if (!col.count(name)) throw std::runtime_error(std::string("missing catalogue column: ") + name);
    }

    std::ofstream chrom_out(chrom_path);
    if (!chrom_out) throw std::runtime_error("cannot write: " + chrom_path);
    chrom_out << "species\tchromosome\tchromosome_length\tarm_union_bp\tarm_coverage_fraction\n";

    std::string current_chrom;
    std::unordered_set<std::string> flushed;
    std::vector<std::pair<i64, i64>> intervals;
    std::vector<i64> arm_lengths;
    std::vector<i64> spacer_lengths;
    i64 arm_union_bp = 0;
    i64 n_calls = 0;
    i64 max_arm = 0;
    i64 max_spacer = 0;

    auto flush_chrom = [&]() {
        if (current_chrom.empty()) return;
        auto length_it = chrom_lengths.find(current_chrom);
        if (length_it == chrom_lengths.end()) throw std::runtime_error("catalogue chromosome absent from metadata: " + current_chrom);
        std::sort(intervals.begin(), intervals.end());
        i64 union_bp = 0;
        i64 merged_start = 0;
        i64 merged_end = -1;
        for (const auto &[start, end] : intervals) {
            if (start < 1 || end < start || end > length_it->second) {
                throw std::runtime_error("out-of-bounds arm interval on " + current_chrom);
            }
            if (merged_end < 0 || start > merged_end + 1) {
                if (merged_end >= merged_start) union_bp += merged_end - merged_start + 1;
                merged_start = start;
                merged_end = end;
            } else if (end > merged_end) {
                merged_end = end;
            }
        }
        if (merged_end >= merged_start) union_bp += merged_end - merged_start + 1;
        arm_union_bp += union_bp;
        chrom_out << species << '\t' << current_chrom << '\t' << length_it->second << '\t' << union_bp << '\t'
                  << std::setprecision(12) << static_cast<double>(union_bp) / static_cast<double>(length_it->second) << '\n';
        flushed.insert(current_chrom);
        intervals.clear();
    };

    while (std::getline(catalogue, line)) {
        auto fields = split_tabs(line);
        if (fields.size() < header.size()) throw std::runtime_error("short catalogue row");
        const std::string chrom(fields[col["chrom"]]);
        if (current_chrom.empty()) current_chrom = chrom;
        if (chrom != current_chrom) {
            flush_chrom();
            if (flushed.count(chrom)) throw std::runtime_error("catalogue is not grouped by chromosome: " + chrom);
            current_chrom = chrom;
        }
        const i64 left_start = parse_i64(fields[col["left_start"]], "left_start");
        const i64 left_end = parse_i64(fields[col["left_end"]], "left_end");
        const i64 right_start = parse_i64(fields[col["right_start"]], "right_start");
        const i64 right_end = parse_i64(fields[col["right_end"]], "right_end");
        const i64 min_arm = parse_i64(fields[col["min_arm_len"]], "min_arm_len");
        const i64 spacer = parse_i64(fields[col["spacer_len"]], "spacer_len");
        intervals.emplace_back(left_start, left_end);
        intervals.emplace_back(right_start, right_end);
        arm_lengths.push_back(min_arm);
        spacer_lengths.push_back(spacer);
        max_arm = std::max(max_arm, min_arm);
        max_spacer = std::max(max_spacer, spacer);
        ++n_calls;
    }
    flush_chrom();

    const double median_arm = exact_median(arm_lengths);
    const double median_spacer = exact_median(spacer_lengths);
    const double calls_per_gb = static_cast<double>(n_calls) * 1.0e9 / static_cast<double>(genome_bp);
    const double coverage = static_cast<double>(arm_union_bp) / static_cast<double>(genome_bp);

    std::ofstream summary(summary_path);
    if (!summary) throw std::runtime_error("cannot write: " + summary_path);
    summary << "species\tassembly\tgenome_bp\tN_IRs\tIRs_per_Gb\tarm_union_bp\tarm_coverage_fraction"
               "\tmedian_arm_bp\tmax_arm_bp\tmedian_spacer_bp\tmax_spacer_bp\n";
    summary << species << '\t' << assembly << '\t' << genome_bp << '\t' << n_calls << '\t'
            << std::setprecision(12) << calls_per_gb << '\t' << arm_union_bp << '\t' << coverage << '\t'
            << median_arm << '\t' << max_arm << '\t' << median_spacer << '\t' << max_spacer << '\n';
    std::cout << summary.rdbuf();
    return 0;
}
