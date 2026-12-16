// COMPILATION: `g++ -O2 -std=c++17 cgview_json_generator_for_vcf.cpp -o cgview_gen`
// Make sure json.hpp package from nlohmann is available in this directory or in your include path.

#include <algorithm>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "json.hpp"
using json = nlohmann::json;

// Maximum annotations to include in output (diversified across chromosomes)
static constexpr long long MAX_ANNOTATIONS = 100000;

// Human chromosome order for sorting
static const std::vector<std::string> HUMAN_CHROMS = {
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
    "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
    "chr20", "chr21", "chr22", "chrX", "chrY", "chrM",
    // Also support without "chr" prefix
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10",
    "11", "12", "13", "14", "15", "16", "17", "18", "19",
    "20", "21", "22", "X", "Y", "M", "MT"
};

// GRCh38.p14 reference chromosome lengths
// Source: GCF_000001405.40 (GRCh38.p14)
static const std::unordered_map<std::string, long long> GRCH38_CHROM_LENGTHS = {
    {"chr1", 248956422}, {"chr2", 242193529}, {"chr3", 198295559},
    {"chr4", 190214555}, {"chr5", 181538259}, {"chr6", 170805979},
    {"chr7", 159345973}, {"chr8", 145138636}, {"chr9", 138394717},
    {"chr10", 133797422}, {"chr11", 135086622}, {"chr12", 133275309},
    {"chr13", 114364328}, {"chr14", 107043718}, {"chr15", 101991189},
    {"chr16", 90338345}, {"chr17", 83257441}, {"chr18", 80373285},
    {"chr19", 58617616}, {"chr20", 64444167}, {"chr21", 46709983},
    {"chr22", 50818468}, {"chrX", 156040895}, {"chrY", 57227415},
    {"chrM", 16569},
    // Without "chr" prefix
    {"1", 248956422}, {"2", 242193529}, {"3", 198295559},
    {"4", 190214555}, {"5", 181538259}, {"6", 170805979},
    {"7", 159345973}, {"8", 145138636}, {"9", 138394717},
    {"10", 133797422}, {"11", 135086622}, {"12", 133275309},
    {"13", 114364328}, {"14", 107043718}, {"15", 101991189},
    {"16", 90338345}, {"17", 83257441}, {"18", 80373285},
    {"19", 58617616}, {"20", 64444167}, {"21", 46709983},
    {"22", 50818468}, {"X", 156040895}, {"Y", 57227415},
    {"M", 16569}, {"MT", 16569}
};

// Normalize chromosome name to canonical "chrN" form
static std::string normalize_chrom(const std::string& chrom) {
    // Already has "chr" prefix
    if (chrom.size() > 3 && chrom.substr(0, 3) == "chr") return chrom;
    // Map bare names to chr-prefixed
    if (chrom == "MT") return "chrM";
    return "chr" + chrom;
}

// Get chromosome length: use GRCh38 if known, otherwise fall back to max observed position
static long long get_chrom_length(const std::string& chrom, long long max_observed_pos) {
    auto it = GRCH38_CHROM_LENGTHS.find(chrom);
    if (it != GRCH38_CHROM_LENGTHS.end()) return it->second;
    // Unknown chromosome: use max observed position + padding
    return std::max(max_observed_pos + 1000, 1LL);
}

// -------- utils --------
static std::string utc_now_string() {
    std::time_t t = std::time(nullptr);
    std::tm gmt{};
#if defined(_WIN32)
    gmtime_s(&gmt, &t);
#else
    gmt = *std::gmtime(&t);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", &gmt);
    return std::string(buf);
}

static bool ends_with(const std::string& s, const std::string& suffix) {
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static std::string stem_like(const std::string& path) {
    auto slash = path.find_last_of("/\\");
    std::string filename = (slash == std::string::npos) ? path : path.substr(slash + 1);
    auto dot = filename.find_last_of('.');
    return (dot == std::string::npos) ? filename : filename.substr(0, dot);
}

static std::string infer_variant_type(const std::string& ref, const std::string& alt) {
    if (ref.size() > alt.size()) return "DEL";
    if (ref.size() < alt.size()) return "INS";
    return "SNP";
}

// Get chromosome sort order (lower = earlier in genome)
static int get_chrom_order(const std::string& chrom) {
    for (size_t i = 0; i < HUMAN_CHROMS.size(); ++i) {
        if (chrom == HUMAN_CHROMS[i]) return static_cast<int>(i);
    }
    return static_cast<int>(HUMAN_CHROMS.size()); // Unknown chroms go last
}

// Structure to hold variant info for sampling
struct VariantRecord {
    std::string chrom;
    long long pos;
    std::string ref;
    std::string alt;
};

static void print_usage(const char* prog) {
    std::cerr
        << "Usage:\n"
        << "  " << prog << " --in <records.txt> --out <cgview.json> --ref <reference_name>\n\n"
        << "Input format per line (whitespace separated):\n"
        << "  chrom pos ref alt\n"
        << "Example:\n"
        << "  chr1 12345 A G\n"
        << "Generates a CGView JSON file representing variants from the input and compatible with our CGView.js importer on the frontend.\n";
}

// -------- main generator --------
static int generate(const std::string& in_path,
                    const std::string& out_path,
                    const std::string& reference_name) {
    // color map similar to your FEATURES_COLOR_MAP
    const std::unordered_map<std::string, std::string> color_map{
        {"SNP", "rgba(0,150,0,0.75)"},
        {"INS", "rgba(0,120,215,0.75)"},
        {"DEL", "rgba(220,20,60,0.75)"},
        {"INDEL", "rgba(0,0,150,0.75)"},
        {"DUP", "rgba(255,140,0,0.75)"},
        {"INV", "rgba(138,43,226,0.75)"},
        {"SV", "rgba(75,0,130,0.75)"},
        {"COMPLEX", "rgba(0,0,0,0.75)"},
    };
    auto get_color = [&](const std::string& t) -> std::string {
        auto it = color_map.find(t);
        return (it != color_map.end()) ? it->second : "rgba(150,150,150,0.75)";
    };

    // ========== PASS 1: Count variants per chromosome ==========
    std::cerr << "Pass 1: Counting variants per chromosome...\n";
    std::map<std::string, long long> chrom_counts;
    std::map<std::string, long long> chrom_max_pos;  // Track max position per chrom
    std::map<std::string, long long> type_counts;    // Track counts per variant type
    long long total_variants = 0;

    {
        std::ifstream in(in_path);
        if (!in) {
            std::cerr << "ERROR: cannot open input: " << in_path << "\n";
            return 2;
        }

        std::string line;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string chrom, pos_str, ref, alt;
            if (!(iss >> chrom >> pos_str >> ref >> alt)) continue;
            chrom_counts[chrom]++;
            total_variants++;

            // Track max position per chromosome
            try {
                long long pos = std::stoll(pos_str);
                long long end = pos + static_cast<long long>(std::max(ref.size(), alt.size())) - 1;
                if (end > chrom_max_pos[chrom]) chrom_max_pos[chrom] = end;
            } catch (...) {}

            // Track variant type counts
            std::string vtype = infer_variant_type(ref, alt);
            type_counts[vtype]++;
        }
    }

    std::cerr << "Total variants found: " << total_variants << "\n";
    std::cerr << "Chromosomes found: " << chrom_counts.size() << "\n";

    // ========== Calculate sampling quota per chromosome ==========
    // Proportional allocation: each chromosome gets a share proportional to its count
    std::map<std::string, long long> chrom_quota;
    std::map<std::string, long long> chrom_step;  // Take every Nth variant

    if (total_variants <= MAX_ANNOTATIONS) {
        // No sampling needed - take all
        for (const auto& [chrom, count] : chrom_counts) {
            chrom_quota[chrom] = count;
            chrom_step[chrom] = 1;
        }
        std::cerr << "Total variants (" << total_variants << ") <= cap (" << MAX_ANNOTATIONS << "), taking all.\n";
    } else {
        // Proportional allocation with minimum guarantee per chromosome
        long long min_per_chrom = 100;  // Ensure at least 100 from each chromosome if available
        long long num_chroms = static_cast<long long>(chrom_counts.size());
        long long reserved = std::min(min_per_chrom * num_chroms, MAX_ANNOTATIONS / 2);
        long long remaining_quota = MAX_ANNOTATIONS - reserved;

        for (const auto& [chrom, count] : chrom_counts) {
            // Base allocation: minimum guarantee
            long long base = std::min(min_per_chrom, count);
            // Proportional share of remaining quota
            double proportion = static_cast<double>(count) / static_cast<double>(total_variants);
            long long proportional = static_cast<long long>(proportion * remaining_quota);
            chrom_quota[chrom] = std::min(count, base + proportional);

            // Calculate step: take every Nth variant for uniform distribution
            if (chrom_quota[chrom] > 0 && count > 0) {
                chrom_step[chrom] = std::max(1LL, count / chrom_quota[chrom]);
            } else {
                chrom_step[chrom] = 1;
            }

            std::cerr << "  " << chrom << ": " << count << " variants, quota: " 
                      << chrom_quota[chrom] << ", step: " << chrom_step[chrom] << "\n";
        }
    }

    // ========== PASS 2: Sample variants using calculated quotas ==========
    std::cerr << "Pass 2: Sampling variants...\n";

    // base JSON (mirrors your Python object)
    json cgv;
    cgv["version"] = "1.1.0";
    cgv["created"] = utc_now_string();
    cgv["id"] = stem_like(in_path);
    cgv["name"] = reference_name;
    cgv["geneticCode"] = "1";

    cgv["settings"] = {{"backgroundColor", "white"}, {"showShading", true}, {"arrowHeadLength", 0.3}};
    cgv["backbone"] = {{"thickness", 5},
                       {"color", "grey"},
                       {"colorAlternate", "rgb(200, 200, 200)"},
                       {"decoration", "arrow"}};
    cgv["ruler"] = {{"font", "sans-serif, plain, 10"}, {"color", "black"}};
    cgv["dividers"] = {{"slot", {{"thickness", 1}, {"color", "black"}, {"spacing", 1}}},
                       {"track", {{"thickness", 1}, {"color", "black"}, {"spacing", 1}}}};
    cgv["annotation"] = {{"font", "sans-serif, plain, 12"}, {"onlyDrawFavorites", false}};

    cgv["captions"] = json::array({
        {{"name", reference_name},
         {"position", "top-left"},
         {"font", "mako, plain, 24"},
         {"fontColor", "black"},
         {"backgroundColor", "rgba(200,200,200,0.75)"}}
    });

    cgv["legend"] = {
        {"position", "bottom-right"},
        {"textAlignment", "left"},
        {"defaultFont", "mako, plain, 14"},
        {"defaultFontColor", "black"},
        {"backgroundColor", "rgba(200,200,200,0.75)"},
        {"items",
         json::array({
             {{"name", "Unknown / Missing"}, {"swatchColor", "rgba(150,150,150,0.75)"}},
             {{"name", "SNP"}, {"swatchColor", "rgba(0,150,0,0.75)"}},
             {{"name", "Insertion (INS)"}, {"swatchColor", "rgba(0,120,215,0.75)"}},
             {{"name", "Deletion (DEL)"}, {"swatchColor", "rgba(220,20,60,0.75)"}},
             {{"name", "INDEL (generic)"}, {"swatchColor", "rgba(0,0,150,0.75)"}},
             {{"name", "Duplication (DUP)"}, {"swatchColor", "rgba(255,140,0,0.75)"}},
             {{"name", "Inversion (INV)"}, {"swatchColor", "rgba(138,43,226,0.75)"}},
             {{"name", "Structural Variant (SV)"}, {"swatchColor", "rgba(75,0,130,0.75)"}},
             {{"name", "Complex / Multi-allelic"}, {"swatchColor", "rgba(0,0,0,0.75)"}},
         })}};

    // ========== Build sequence.contigs from chromosomes found in pass 1 ==========
    // Sort chromosomes in human genome order
    std::vector<std::string> sorted_chroms;
    sorted_chroms.reserve(chrom_counts.size());
    for (const auto& [chrom, _] : chrom_counts) {
        sorted_chroms.push_back(chrom);
    }
    std::sort(sorted_chroms.begin(), sorted_chroms.end(),
              [](const std::string& a, const std::string& b) {
                  return get_chrom_order(a) < get_chrom_order(b);
              });

    json contigs_array = json::array();
    // Track which standard chromosomes we see (for meta)
    long long standard_chrom_variants = 0;
    for (const auto& chrom : sorted_chroms) {
        std::string canonical = normalize_chrom(chrom);
        long long length = get_chrom_length(chrom, chrom_max_pos[chrom]);
        contigs_array.push_back({
            {"id", canonical},
            {"name", canonical},
            {"length", length}
        });
        // Count variants on standard human chromosomes
        auto it = GRCH38_CHROM_LENGTHS.find(chrom);
        if (it != GRCH38_CHROM_LENGTHS.end()) {
            standard_chrom_variants += chrom_counts[chrom];
        }
    }

    cgv["sequence"] = {
        {"font", "sans-serif, plain, 14"},
        {"color", "black"},
        {"contigs", contigs_array}
    };

    // Meta block with full (pre-sampling) counts for accurate frontend summary
    json counts_obj = json::object();
    for (const auto& [vtype, cnt] : type_counts) {
        counts_obj[vtype] = cnt;
    }
    cgv["meta"] = {
        {"totalVariants", total_variants},
        {"standardChromVariants", standard_chrom_variants},
        {"sampledVariants", 0},  // Will be updated after pass 2
        {"counts", counts_obj},
        {"chromosomeCount", static_cast<long long>(sorted_chroms.size())}
    };

    cgv["tracks"] = json::array({
        {{"name", "Variants"},
         {"separateFeaturesBy", "none"},
         {"position", "outside"},
         {"dataType", "feature"},
         {"dataMethod", "source"},
         {"dataKeys", json::array({"variant"})}}
    });
    cgv["features"] = json::array();

    // Track per-chromosome counters for sampling
    std::map<std::string, long long> chrom_index;      // Current index within chromosome
    std::map<std::string, long long> chrom_selected;   // How many selected so far

    for (const auto& [chrom, _] : chrom_counts) {
        chrom_index[chrom] = 0;
        chrom_selected[chrom] = 0;
    }

    // Second pass: read and sample
    std::ifstream in(in_path);
    if (!in) {
        std::cerr << "ERROR: cannot open input for pass 2: " << in_path << "\n";
        return 2;
    }

    std::string line;
    long long selected_total = 0;

    while (std::getline(in, line)) {
        if (line.empty()) continue;

        std::istringstream iss(line);
        std::string chrom, pos_str, ref, alt;
        if (!(iss >> chrom >> pos_str >> ref >> alt)) continue;

        long long pos = 0;
        try {
            pos = std::stoll(pos_str);
        } catch (...) {
            continue;
        }

        // Check if we should include this variant
        long long idx = chrom_index[chrom]++;
        long long step = chrom_step[chrom];
        long long quota = chrom_quota[chrom];

        // Include if: (idx % step == 0) AND we haven't exceeded quota
        if (chrom_selected[chrom] >= quota) continue;
        if (idx % step != 0) continue;

        // Include this variant
        chrom_selected[chrom]++;
        selected_total++;

        std::string variant_type = infer_variant_type(ref, alt);
        long long end_pos = pos + static_cast<long long>(std::max(ref.size(), alt.size())) - 1;
        std::string canonical_chrom = normalize_chrom(chrom);

        json feature = {
            {"name", canonical_chrom + "_" + pos_str + "_" + variant_type},
            {"source", "variant"},
            {"type", variant_type},
            {"contig", canonical_chrom},
            {"start", pos},
            {"end", end_pos},
            {"color", get_color(variant_type)},
            {"meta", {{"ref", ref}, {"alt", alt}}}
        };

        cgv["features"].push_back(feature);

        // Early exit if we've hit the total cap
        if (selected_total >= MAX_ANNOTATIONS) break;
    }

    std::cerr << "Selected " << selected_total << " variants (cap: " << MAX_ANNOTATIONS << ")\n";
    std::cerr << "Per-chromosome breakdown:\n";
    for (const auto& [chrom, count] : chrom_selected) {
        if (count > 0) {
            std::cerr << "  " << chrom << ": " << count << " / " << chrom_counts[chrom] << "\n";
        }
    }

    // Update meta with actual sampled count
    cgv["meta"]["sampledVariants"] = selected_total;

    // wrap under top-level "cgview"
    json root;
    root["cgview"] = cgv;

    // write output
    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "ERROR: cannot open output: " << out_path << "\n";
        return 3;
    }
    out << std::setw(2) << root << "\n";
    return 0;
}

// -------- CLI parsing --------
int main(int argc, char** argv) {
    std::string in_path, out_path, ref_name;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need_value = [&](const char* flag) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "ERROR: missing value for " << flag << "\n";
                std::exit(1);
            }
            return std::string(argv[++i]);
        };

        if (a == "--in") in_path = need_value("--in");
        else if (a == "--out") out_path = need_value("--out");
        else if (a == "--ref") ref_name = need_value("--ref");
        else if (a == "-h" || a == "--help") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "ERROR: unknown arg: " << a << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    if (in_path.empty() || out_path.empty() || ref_name.empty()) {
        print_usage(argv[0]);
        return 1;
    }

    return generate(in_path, out_path, ref_name);
}
