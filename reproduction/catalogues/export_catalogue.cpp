/* Stream a native DW-IRF TSV to BED12 and calculate unique arm coverage. */
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using Coord = std::int64_t;

Coord integer(std::string_view field) {
    Coord value{};
    const auto result = std::from_chars(field.data(), field.data() + field.size(), value);
    if (result.ec != std::errc{} || result.ptr != field.data() + field.size()) {
        throw std::runtime_error("invalid integer field");
    }
    return value;
}

void split_fields(const std::string &line, std::vector<std::string_view> &result) {
    result.clear();
    std::string_view rest(line);
    if (!rest.empty() && rest.back() == '\r') rest.remove_suffix(1);
    while (true) {
        const auto tab = rest.find('\t');
        result.push_back(rest.substr(0, tab));
        if (tab == std::string_view::npos) return;
        rest.remove_prefix(tab + 1);
    }
}

struct Chromosome {
    Coord size;
    Coord calls = 0;
    Coord min_d = std::numeric_limits<Coord>::max();
    Coord max_d = 0;
    std::map<Coord, Coord> arms;

    void add_arm(Coord start, Coord end) {
        auto next = arms.upper_bound(start);
        if (next != arms.begin()) {
            auto previous = std::prev(next);
            if (previous->second >= end) return;
            if (previous->second >= start) {
                start = previous->first;
                next = arms.erase(previous);
            }
        }
        while (next != arms.end() && next->first <= end) {
            end = std::max(end, next->second);
            next = arms.erase(next);
        }
        arms.emplace_hint(next, start, end);
    }
};

template<class T>
void report_range(const std::map<T, Coord> &values, const char *label) {
    for (const auto &[value, count] : values) {
        std::cerr << label << '\t' << value << '\t' << count << '\n';
    }
}

int main(int argc, char **argv) {
    if (argc != 6) {
        std::cerr << "Usage: export_catalogue CHROM_SIZES MERGED_BED STATS.tsv "
                     "MIN_ARM_BP ORIENTATION < native.tsv > calls.bed\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Coord row = 0;
    try {
        const auto min_arm = integer(argv[4]);
        const std::string orientation = argv[5];
        std::ifstream bounds(argv[1]);
        std::ofstream merged(argv[2]), stats(argv[3]);
        if (!bounds || !merged || !stats) throw std::runtime_error("open failed");
        std::map<std::string, Chromosome, std::less<>> chromosomes;
        std::vector<std::string> order;
        std::string line;
        while (std::getline(bounds, line)) {
            std::istringstream input(line);
            std::string chrom, remainder;
            Coord length;
            if (!(input >> chrom >> length) || length <= 0 || input >> remainder ||
                !chromosomes.emplace(chrom, Chromosome{length, 0, std::numeric_limits<Coord>::max(), 0, {}}).second) {
                throw std::runtime_error("invalid chromosome sizes");
            }
            order.push_back(chrom);
        }
        if (chromosomes.empty() || !std::getline(std::cin, line)) throw std::runtime_error("empty input");
        const auto header = line;
        std::vector<std::string_view> names;
        split_fields(header, names);
        std::map<std::string_view, std::size_t> column;
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (!column.emplace(names[i], i).second) throw std::runtime_error("duplicate column");
        }
        const auto i_chrom = column.at("chrom"), i_ls = column.at("left_start");
        const auto i_le = column.at("left_end"), i_rs = column.at("right_start");
        const auto i_re = column.at("right_end"), i_identity = column.at("identity");
        const auto i_al = column.at("arm_len_left"), i_ar = column.at("arm_len_right");
        const auto i_spacer = column.at("spacer_len");
        const bool native = column.count("D") != 0;
        const auto i_id = column.at(native ? "raw_call_id" : "ir_id");
        const auto i_orientation = native ? column.at("orientation") : 0;
        const auto i_status = native ? column.at("contained_filter_status") : 0;
        const auto i_d = native ? column.at("D") : 0;
        const auto i_w = native ? column.at("W") : 0;
        const auto i_interval = native ? column.at("interval_size") : 0;
        const auto i_source = native ? column.at("source_run") : 0;
        std::map<Coord, Coord> widths, intervals;
        std::vector<std::string_view> f;
        f.reserve(names.size());
        while (std::getline(std::cin, line)) {
            ++row;
            split_fields(line, f);
            if (f.size() != names.size()) throw std::runtime_error("unexpected column count");
            const auto chrom = chromosomes.find(f[i_chrom]);
            if (chrom == chromosomes.end()) throw std::runtime_error("unknown chromosome");
            auto &c = chrom->second;
            const Coord left = integer(f[i_ls]), left_end = integer(f[i_le]);
            const Coord right = integer(f[i_rs]), right_end = integer(f[i_re]);
            const Coord len_left = left_end - left + 1, len_right = right_end - right + 1;
            if (left < 1 || left_end >= right || right_end > c.size ||
                len_left < min_arm || len_right < min_arm ||
                len_left != integer(f[i_al]) || len_right != integer(f[i_ar]) ||
                right - left_end - 1 != integer(f[i_spacer])) {
                throw std::runtime_error("coordinate, arm-length or spacer discrepancy");
            }
            if (f[i_id].empty() || f[i_id].find_first_not_of(
                    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.:+|-") != std::string_view::npos) {
                throw std::runtime_error("invalid call identifier");
            }
            if (native) {
                if (f[i_orientation] != orientation || f[i_status] != "kept") {
                    throw std::runtime_error("unexpected orientation or filtering status");
                }
                if (f[i_source].empty() || f[i_source].find_first_not_of(
                        "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.:-") != std::string_view::npos) {
                    throw std::runtime_error("unexpected run provenance");
                }
                const auto d = integer(f[i_d]);
                c.min_d = std::min(c.min_d, d);
                c.max_d = std::max(c.max_d, d);
                ++widths[integer(f[i_w])];
                ++intervals[integer(f[i_interval])];
            }
            const std::string identity_text(f[i_identity]);
            std::size_t parsed = 0;
            const double identity = std::stod(identity_text, &parsed);
            if (parsed != identity_text.size() || !std::isfinite(identity) || identity < 0 || identity > 100) {
                throw std::runtime_error("invalid identity");
            }
            const int bed_score = static_cast<int>(std::nearbyint(identity * 10));
            std::cout << f[i_chrom] << '\t' << left - 1 << '\t' << right_end << '\t';
            if (native) std::cout << f[i_chrom] << '|';
            std::cout << f[i_id] << '\t' << bed_score << "\t.\t" << left - 1 << '\t'
                      << right_end << "\t0\t2\t" << len_left << ',' << len_right
                      << "\t0," << right - left << '\n';
            c.add_arm(left - 1, left_end);
            c.add_arm(right - 1, right_end);
            ++c.calls;
        }
        if (!std::cin.eof() || row == 0) throw std::runtime_error("incomplete input");
        stats << "chrom\tchrom_length_bp\tcalls\tarm_union_bp\tmerged_intervals\t"
                 "minimum_retained_D_bp\tmaximum_retained_D_bp\n";
        for (const auto &chrom : order) {
            const auto &c = chromosomes.at(chrom);
            Coord covered = 0;
            for (const auto &[start, end] : c.arms) {
                merged << chrom << '\t' << start << '\t' << end << '\n';
                covered += end - start;
            }
            stats << chrom << '\t' << c.size << '\t' << c.calls << '\t' << covered << '\t'
                  << c.arms.size() << '\t';
            if (native && c.calls) stats << c.min_d << '\t' << c.max_d;
            else stats << "NA\tNA";
            stats << '\n';
        }
        report_range(widths, "W_bp");
        report_range(intervals, "evidence_interval_bp");
        if (!std::cout.flush() || !merged.flush() || !stats.flush()) {
            throw std::runtime_error("write failed");
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Catalogue row " << row << ": " << e.what() << '\n';
        return 1;
    }
}
