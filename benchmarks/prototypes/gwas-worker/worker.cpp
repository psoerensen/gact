// GenomeDK prototype for the verified Pan-UK Biobank final_hg38 format.
#include <zlib.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using std::string;
using std::string_view;
using Key = uint64_t;
constexpr uint64_t magic = 0x4741435450414e31ULL;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
constexpr int missing_integer = std::numeric_limits<int>::min();
constexpr std::array<string_view, 9> raw_fields = {
    "rsID", "chr", "position", "N_sample_size", "effect_allele", "non_effect_allele",
    "effect_size", "effect_se", "pvalue"
};

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

class Gzip {
    gzFile file;
public:
    Gzip(const char* path, const char* mode) : file(gzopen(path, mode)) {
        require(file != nullptr, "Cannot open gzip file");
        require(gzbuffer(file, 1 << 20) == 0, "Cannot allocate gzip buffer");
    }
    ~Gzip() { if (file) gzclose(file); }
    bool read(string& line) {
        line.clear();
        char buffer[4096];
        while (gzgets(file, buffer, sizeof buffer)) {
            line.append(buffer);
            if (line.back() == '\n') {
                line.pop_back();
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            }
        }
        int error;
        gzerror(file, &error);
        require(error == Z_OK || error == Z_STREAM_END, "Invalid or truncated gzip input");
        return !line.empty();
    }
    void write(string_view value) {
        require(gzwrite(file, value.data(), value.size()) == static_cast<int>(value.size()),
                "Cannot write gzip output");
    }
    void finish() {
        int result = gzclose(file);
        file = nullptr;
        require(result == Z_OK, "Cannot close gzip output");
    }
    Gzip(const Gzip&) = delete;
};

template <size_t N>
std::array<string_view, N> fields(string_view line, char delim) {
    std::array<string_view, N> result;
    for (size_t i = 0; i + 1 < N; ++i) {
        auto end = line.find(delim);
        require(end != string_view::npos, "Input row has too few fields");
        result[i] = line.substr(0, end);
        line.remove_prefix(end + 1);
    }
    require(line.find(delim) == string_view::npos, "Input row has too many fields");
    result.back() = line;
    return result;
}

int integer(string_view field) {
    int value;
    auto result = std::from_chars(field.data(), field.data() + field.size(), value);
    return result.ec == std::errc() && result.ptr == field.data() + field.size()
        ? value : missing_integer;
}

int chromosome(string_view field) {
    if (field.size() >= 3 && (field[0] == 'c' || field[0] == 'C') &&
        (field[1] == 'h' || field[1] == 'H') && (field[2] == 'r' || field[2] == 'R'))
        field.remove_prefix(3);
    if (field == "X" || field == "x") return 23;
    if (field == "Y" || field == "y") return 24;
    if (field == "M" || field == "m" || field == "MT" || field == "mt") return 25;
    return integer(field);
}

bool absent(string_view value) { return value.empty() || value == "NA"; }

double real(string_view value) {
    if (absent(value)) return missing;
    char* end;
    double result = std::strtod(value.data(), &end);
    require(end == value.data() + value.size() && std::isfinite(result),
            "Non-finite or invalid summary statistic");
    return result;
}

int allele(string_view value) {
    if (value.size() != 1) return -1;
    switch (value[0]) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

Key key(int chr, int pos, int effect, int other) {
    return (Key(chr) << 35) | (Key(pos) << 4) | (effect << 2) | other;
}

struct Header { uint64_t signature, size, pool_size; };
struct Marker {
    Key key;
    double eaf;
    uint32_t id;
    uint32_t shared;
};
struct Lookup { Key key; uint32_t row; uint32_t unused; };
static_assert(sizeof(Header) == 24 && sizeof(Marker) == 24 && sizeof(Lookup) == 16);

void index(const char* markers, const char* cpra, const char* output) {
    Gzip input(markers, "rb");
    Gzip keys(cpra, "rb");
    string line, cpra_line, pool;
    std::vector<Marker> catalog;
    std::vector<Lookup> lookup;
    require(input.read(line) && line == "rsids,chr,pos,ea,nea,eaf", "Unsupported marker header");
    bool has_key = keys.read(cpra_line);
    if (has_key && cpra_line == "cpra") has_key = keys.read(cpra_line);
    while (input.read(line)) {
        auto col = fields<6>(line, ',');
        int chr = chromosome(col[1]), pos = integer(col[2]);
        int effect = allele(col[3]), other = allele(col[4]);
        require(chr > 0 && chr <= 25 && pos > 0 && effect >= 0 && other >= 0,
                "Catalog must contain single-base alleles on chromosomes 1–25");
        string expected = string(col[1]) + "_" + string(col[2]) + "_" + string(col[3]) + "_" + string(col[4]);
        require(has_key && cpra_line == expected, "CPRA and marker catalog disagree");
        require(!absent(col[0]) && pool.size() + col[0].size() < UINT32_MAX &&
                catalog.size() < UINT32_MAX, "Invalid or oversized marker ID table");
        Key variant = key(chr, pos, effect, other);
        lookup.push_back({variant, static_cast<uint32_t>(catalog.size()), 0});
        catalog.push_back({variant, real(col[5]), static_cast<uint32_t>(pool.size()), 0});
        pool.append(col[0]);
        pool.push_back('\0');
        has_key = keys.read(cpra_line);
    }
    require(!has_key && !catalog.empty(), "CPRA and catalog row counts disagree");
    std::vector<uint32_t> ids(catalog.size());
    std::iota(ids.begin(), ids.end(), 0);
    auto id = [&](uint32_t i) { return string_view(pool.c_str() + catalog[i].id); };
    std::sort(ids.begin(), ids.end(), [&](uint32_t a, uint32_t b) { return id(a) < id(b); });
    for (size_t i = 1; i < ids.size(); ++i) {
        if (id(ids[i - 1]) == id(ids[i])) catalog[ids[i - 1]].shared = catalog[ids[i]].shared = 1;
    }
    std::sort(lookup.begin(), lookup.end(), [](const auto& a, const auto& b) { return a.key < b.key; });
    std::ofstream out(output, std::ios::binary);
    Header header{magic, catalog.size(), pool.size()};
    out.write(reinterpret_cast<const char*>(&header), sizeof header);
    out.write(reinterpret_cast<const char*>(catalog.data()), sizeof(Marker) * catalog.size());
    out.write(reinterpret_cast<const char*>(lookup.data()), sizeof(Lookup) * lookup.size());
    out.write(pool.data(), pool.size());
    out.close();
    require(out.good(), "Cannot write marker index");
}

class Catalog {
    void* mapping;
    size_t bytes;
    const Lookup* lookup;
    const char* pool;
public:
    const Marker* marker;
    size_t size;
    explicit Catalog(const char* path) {
        int fd = open(path, O_RDONLY);
        require(fd >= 0, "Cannot open marker index");
        struct stat info;
        if (fstat(fd, &info) != 0 || info.st_size < static_cast<off_t>(sizeof(Header))) {
            close(fd);
            throw std::runtime_error("Invalid marker index size");
        }
        bytes = info.st_size;
        mapping = mmap(nullptr, bytes, PROT_READ, MAP_SHARED, fd, 0);
        close(fd);
        require(mapping != MAP_FAILED, "Cannot memory-map marker index");
        auto h = static_cast<const Header*>(mapping);
        require(h->signature == magic && h->size < UINT32_MAX && h->pool_size < UINT32_MAX &&
                bytes == sizeof(Header) + h->size * (sizeof(Marker) + sizeof(Lookup)) + h->pool_size,
                "Invalid marker index");
        size = h->size;
        marker = reinterpret_cast<const Marker*>(h + 1);
        lookup = reinterpret_cast<const Lookup*>(marker + size);
        pool = reinterpret_cast<const char*>(lookup + size);
    }
    ~Catalog() { munmap(mapping, bytes); }
    Catalog(const Catalog&) = delete;
    const Lookup* find(Key variant) const {
        auto end = lookup + size;
        auto hit = std::lower_bound(lookup, end, variant,
            [](const Lookup& row, Key target) { return row.key < target; });
        return hit != end && hit->key == variant ? hit : nullptr;
    }
    bool duplicate(const Lookup* hit) const {
        return hit && hit + 1 < lookup + size && hit[1].key == hit->key;
    }
    const char* id(uint32_t row) const { return pool + marker[row].id; }
};

enum Drop { Missing, Unsplit, Strand, Unmatched, Ambiguous, Shared, Conflict, Redundant, Maf, Drops };
enum State : uint32_t { Empty, Direct, Flipped, Conflicting };
struct Result { double beta, se, p; State state; };

bool equal(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

struct Recipe {
    string heading;
    std::array<size_t, raw_fields.size()> column;
    explicit Recipe(const char* path) {
        std::ifstream in(path);
        string protocol, mapping, extra;
        require(in.good() && bool(std::getline(in, protocol)) && protocol == "gact-pan-v1" &&
                bool(std::getline(in, heading)) && bool(std::getline(in, mapping)) &&
                !std::getline(in, extra), "Invalid verified recipe contract");
        auto header = fields<raw_fields.size()>(heading, '\t');
        auto declared = fields<raw_fields.size()>(mapping, '\t');
        for (size_t i = 0; i < raw_fields.size(); ++i) {
            auto at = std::find(header.begin(), header.end(), declared[i]);
            require(declared[i] == raw_fields[i] && at != header.end(),
                    "Unsupported verified Pan-UK Biobank mapping");
            column[i] = at - header.begin();
        }
    }
    auto read(string_view line) const { return fields<raw_fields.size()>(line, '\t'); }
};

bool raw_precedes(const Recipe& recipe, const std::array<string_view, 9>& current,
                  const string& previous) {
    const auto old = recipe.read(previous);
    // R uses original column order. For an aligned duplicate only these
    // passthrough fields can distinguish otherwise identical estimates.
    for (size_t j = 0; j < current.size(); ++j) {
        if (j != recipe.column[0] && j != recipe.column[3] && j != recipe.column[4] &&
            j != recipe.column[5] && j != recipe.column[8]) continue;
        if (absent(current[j]) != absent(old[j])) return !absent(current[j]);
        if (absent(current[j])) continue;
        if (j == recipe.column[3]) {
            int a = integer(current[j]), b = integer(old[j]);
            if (a != b) return a < b;
        } else if (j == recipe.column[8]) {
            double a = real(current[j]), b = real(old[j]);
            if (a != b) return a < b;
        } else if (current[j] != old[j]) return current[j] < old[j];
    }
    return false;
}

void append_csv(string& row, string_view value) {
    if (absent(value)) return;
    if (value.find_first_of(",\"\r\n") == string_view::npos) {
        row.append(value);
        return;
    }
    row.push_back('"');
    for (char ch : value) {
        if (ch == '"') row.push_back('"');
        row.push_back(ch);
    }
    row.push_back('"');
}

void append_double(string& row, double value) {
    row.push_back(',');
    if (std::isnan(value)) return;
    char buffer[64];
    auto formatted = std::to_chars(buffer, buffer + sizeof buffer, value);
    require(formatted.ec == std::errc(), "Cannot format estimate");
    row.append(buffer, formatted.ptr);
}

void process(const char* marker_index, const char* recipe_file, const char* source, const char* output) {
    Catalog catalog(marker_index);
    const Recipe recipe(recipe_file);
    Gzip input(source, "rb");
    string line;
    require(input.read(line) && line == recipe.heading, "Input header differs from verified recipe");
    std::vector<Result> results(catalog.size);
    std::vector<string> original(catalog.size);
    std::vector<uint32_t> duplicate_count(catalog.size);
    std::array<uint64_t, Drops> drops{};
    uint64_t rows = 0, retained = 0, flipped = 0, mapped = 0;
    std::array<bool, 7> present{};
    while (input.read(line)) {
        const auto raw = recipe.read(line);
        std::array<string_view, raw_fields.size()> col;
        for (size_t i = 0; i < col.size(); ++i) col[i] = raw[recipe.column[i]];
        int chr = chromosome(col[1]), pos = integer(col[2]);
        double beta = real(col[6]), se = real(col[7]), p = real(col[8]);
        require((std::isnan(se) || se > 0) && (std::isnan(p) || (p >= 0 && p <= 1)),
                "Standard error or p-value outside the allowed range");
        bool observed[] = {chr != missing_integer, pos != missing_integer, !absent(col[4]), !absent(col[5]),
                           !std::isnan(beta), !std::isnan(se), !std::isnan(p)};
        for (size_t i = 0; i < present.size(); ++i) present[i] = present[i] || observed[i];
        ++rows;
        if (!observed[0] || !observed[1] || !observed[2] || !observed[3] || !observed[6]) {
            ++drops[Missing];
            continue;
        }
        if (col[4].find(',') != string_view::npos || col[5].find(',') != string_view::npos) {
            ++drops[Unsplit];
            continue;
        }
        int effect = allele(col[4]), other = allele(col[5]);
        if (effect >= 0 && other >= 0 && effect + other == 3) {
            ++drops[Strand];
            continue;
        }
        if (effect < 0 || other < 0 || chr < 1 || chr > 25 || pos < 1) {
            ++drops[Unmatched];
            continue;
        }
        auto direct = catalog.find(key(chr, pos, effect, other));
        auto swap = catalog.find(key(chr, pos, other, effect));
        if ((direct && swap) || catalog.duplicate(direct) || catalog.duplicate(swap)) {
            ++drops[Ambiguous];
            continue;
        }
        auto match = direct ? direct : swap;
        if (!match) { ++drops[Unmatched]; continue; }
        if (catalog.marker[match->row].shared) { ++drops[Shared]; continue; }
        ++mapped;
        auto& best = results[match->row];
        auto& count = duplicate_count[match->row];
        if (p == 0) p = std::numeric_limits<double>::min();
        Result candidate{direct ? beta : -beta, se, p, direct ? Direct : Flipped};
        if (best.state == Empty) {
            best = candidate;
            original[match->row] = line;
        } else if (!equal(best.beta, candidate.beta) || !equal(best.se, se) || best.p != p) {
            best.state = Conflicting;
            original[match->row].clear();
        } else if ((best.state == Flipped && candidate.state == Direct) ||
                   (best.state == candidate.state && raw_precedes(recipe, raw, original[match->row]))) {
            best = candidate;
            original[match->row] = line;
        }
        ++count;
    }
    require(std::all_of(present.begin(), present.end(), [](bool seen) { return seen; }),
            "Required summary statistic is wholly missing");
    Gzip out(output, "wb6");
    string header = recipe.heading;
    std::replace(header.begin(), header.end(), '\t', ',');
    header += ",marker,pos,ea,nea,b,seb,p,rsids,eaf\n";
    out.write(header);
    constexpr char bases[] = "ACGT";
    string buffer;
    for (uint32_t i = 0; i < catalog.size; ++i) {
        const auto& value = results[i];
        if (value.state == Empty) continue;
        if (value.state == Conflicting) { drops[Conflict] += duplicate_count[i]; continue; }
        drops[Redundant] += duplicate_count[i] - 1;
        ++retained;
        flipped += value.state == Flipped;
        const auto& marker = catalog.marker[i];
        const auto raw = recipe.read(original[i]);
        for (size_t j = 0; j < raw.size(); ++j) {
            if (j == recipe.column[1]) buffer += std::to_string(marker.key >> 35);
            else append_csv(buffer, raw[j]);
            buffer.push_back(',');
        }
        const string_view id(catalog.id(i));
        append_csv(buffer, id);
        buffer.push_back(',');
        buffer += std::to_string((marker.key >> 4) & 0x7fffffff) + ",";
        buffer.push_back(bases[(marker.key >> 2) & 3]);
        buffer.push_back(',');
        buffer.push_back(bases[marker.key & 3]);
        append_double(buffer, value.beta);
        append_double(buffer, value.se);
        append_double(buffer, value.p);
        buffer.push_back(',');
        append_csv(buffer, id);
        append_double(buffer, marker.eaf);
        buffer.push_back('\n');
        if (buffer.size() >= 1 << 20) { out.write(buffer); buffer.clear(); }
    }
    if (!buffer.empty()) out.write(buffer);
    out.finish();
    const auto dropped = std::accumulate(drops.begin(), drops.end(), uint64_t{0});
    require(rows == retained + dropped, "QC does not account for all rows");
    constexpr const char* reasons[] = {"missing_required", "unsplit_multiallelic",
        "unresolved_strand", "unmatched", "ambiguous_catalog_match", "shared_catalog_rsid",
        "conflicting_duplicate", "redundant_duplicate", "eaf_mismatch"};
    std::cout << "{\"strand\":\"unknown\",\"n_input\":" << rows << ",\"n_mapped\":" << mapped
              << ",\"n_final\":" << retained << ",\"n_dropped\":" << dropped
              << ",\"n_flipped\":" << flipped << ",\"n_removed_maf\":0,\"dropped_by_reason\":{";
    for (size_t i = 0; i < Drops; ++i) {
        if (i) std::cout << ',';
        std::cout << '"' << reasons[i] << "\":" << drops[i];
    }
    std::cout << "}}\n";
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 5 && string_view(argv[1]) == "index") index(argv[2], argv[3], argv[4]);
        else if (argc == 6 && string_view(argv[1]) == "process") process(argv[2], argv[3], argv[4], argv[5]);
        else throw std::runtime_error("Usage: worker index markers.gz cpra.gz index | worker process index recipe.tsv input.gz output.gz");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
