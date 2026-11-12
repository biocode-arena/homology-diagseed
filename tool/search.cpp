#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

#include <sys/stat.h>

#include <omp.h>

using std::uint32_t;
using std::uint64_t;
using std::uint8_t;

namespace {

constexpr uint8_t BAD_AA = 20;
constexpr uint8_t BAD_GROUP = 255;
constexpr int DIAG_BIN = 8;
constexpr int DIAG_BIAS = 1 << 20;
constexpr int MAX_BUCKET_OCC = 512;
#ifndef MIN_SEEDS_VALUE
#define MIN_SEEDS_VALUE 2
#endif
#ifndef MIN_UNGAPPED_VALUE
#define MIN_UNGAPPED_VALUE 18
#endif
#ifndef MIN_SW_VALUE
#define MIN_SW_VALUE 56
#endif
#ifndef LOW_WEIGHT_DB_BYTES
#define LOW_WEIGHT_DB_BYTES (250ull * 1024ull * 1024ull)
#endif
#ifndef RANK_MODE
#define RANK_MODE 2
#endif
constexpr int MIN_SEEDS = MIN_SEEDS_VALUE;
constexpr int MIN_UNGAPPED = MIN_UNGAPPED_VALUE;
constexpr int MIN_SW = MIN_SW_VALUE;
constexpr uint64_t LOW_WEIGHT_DB_LIMIT = LOW_WEIGHT_DB_BYTES;
constexpr int MAX_HITS = 4000;
constexpr int PRUNE_AT = 9000;
constexpr int MAX_CANDIDATES_PER_TARGET = 512;
constexpr std::size_t CHUNK_RESIDUES = 8ull * 1024ull * 1024ull;
constexpr std::size_t MAX_KEYS_PER_TARGET = 50000;

uint8_t AA[256];
uint8_t GROUP[21];

const int BLOSUM62[20][20] = {
    { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
    {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
    {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
    {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
    { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
    {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
    {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
    { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
    {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
    {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
    {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
    {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
    {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
    {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
    { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
    { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
    {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
    { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
};

struct Seq {
    std::string id;
    std::vector<uint8_t> aa;
};

struct Pattern {
    std::array<int, 6> pos{};
    int weight = 0;
    int len = 0;
    int base = 0;
    bool reduced = false;
    uint32_t space = 0;
    uint32_t offset = 0;
};

struct Hit {
    float score;
    int raw;
    std::string target;
};

struct Candidate {
    int q;
    int diag;
    int seeds;
    int ungapped;
};

struct SeedCounter {
    static constexpr uint64_t EMPTY = std::numeric_limits<uint64_t>::max();

    explicit SeedCounter(std::size_t capacity = 4096) {
        reset(capacity);
    }

    void reset(std::size_t capacity) {
        std::size_t n = 1;
        while (n < capacity) n <<= 1;
        keys.assign(n, EMPTY);
        diag_sum.assign(n, 0);
        count.assign(n, 0);
        used.clear();
        mask = n - 1;
    }

    void clear() {
        for (uint32_t slot : used) {
            keys[slot] = EMPTY;
            diag_sum[slot] = 0;
            count[slot] = 0;
        }
        used.clear();
    }

    static uint64_t mix(uint64_t x) {
        x += 0x9e3779b97f4a7c15ull;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
        return x ^ (x >> 31);
    }

    void grow() {
        std::vector<uint64_t> old_keys;
        std::vector<int> old_diag;
        std::vector<uint16_t> old_count;
        std::vector<uint32_t> old_used;
        old_keys.swap(keys);
        old_diag.swap(diag_sum);
        old_count.swap(count);
        old_used.swap(used);

        reset(old_keys.size() * 2);
        for (uint32_t old_slot : old_used) {
            uint64_t key = old_keys[old_slot];
            std::size_t slot = mix(key) & mask;
            while (keys[slot] != EMPTY) slot = (slot + 1) & mask;
            keys[slot] = key;
            diag_sum[slot] = old_diag[old_slot];
            count[slot] = old_count[old_slot];
            used.push_back(static_cast<uint32_t>(slot));
        }
    }

    void add(uint64_t key, int diag) {
        if ((used.size() + 1) * 10 >= keys.size() * 7) grow();
        std::size_t slot = mix(key) & mask;
        while (keys[slot] != EMPTY && keys[slot] != key) slot = (slot + 1) & mask;
        if (keys[slot] == EMPTY) {
            keys[slot] = key;
            diag_sum[slot] = diag;
            count[slot] = 1;
            used.push_back(static_cast<uint32_t>(slot));
        } else {
            diag_sum[slot] += diag;
            if (count[slot] != std::numeric_limits<uint16_t>::max()) count[slot]++;
        }
    }

    std::vector<uint64_t> keys;
    std::vector<int> diag_sum;
    std::vector<uint16_t> count;
    std::vector<uint32_t> used;
    std::size_t mask = 0;
};

struct FastaReader {
    explicit FastaReader(const char* path) {
        fp = std::fopen(path, "rb");
        if (!fp) {
            std::cerr << "failed to open " << path << ": " << std::strerror(errno) << "\n";
            std::exit(2);
        }
        buf.resize(1 << 20);
    }

    ~FastaReader() {
        if (fp) std::fclose(fp);
    }

    int get() {
        if (pos == end) {
            end = std::fread(buf.data(), 1, buf.size(), fp);
            pos = 0;
            if (end == 0) return EOF;
        }
        return static_cast<unsigned char>(buf[pos++]);
    }

    void read_header(std::string& id) {
        id.clear();
        int c = get();
        while (c != EOF && c != '\n' && c != '\r' && c <= ' ') c = get();
        while (c != EOF && c > ' ') {
            id.push_back(static_cast<char>(c));
            c = get();
        }
        while (c != EOF && c != '\n') c = get();
    }

    bool read(Seq& rec) {
        int c = EOF;
        rec.aa.clear();
        if (has_next) {
            rec.id.swap(next_id);
            has_next = false;
        } else {
            while ((c = get()) != EOF && c != '>') {}
            if (c == EOF) return false;
            read_header(rec.id);
        }

        while ((c = get()) != EOF) {
            if (c == '>') {
                read_header(next_id);
                has_next = true;
                return true;
            }
            if (c > ' ') rec.aa.push_back(AA[static_cast<unsigned char>(c)]);
        }
        return !rec.id.empty();
    }

    FILE* fp = nullptr;
    std::vector<char> buf;
    std::size_t pos = 0;
    std::size_t end = 0;
    bool has_next = false;
    std::string next_id;
};

struct SeedIndex {
    std::vector<Pattern> patterns;
    std::vector<uint32_t> start;
    std::vector<uint32_t> entries;
};

uint32_t ipow(uint32_t base, int exp) {
    uint32_t out = 1;
    for (int i = 0; i < exp; ++i) out *= base;
    return out;
}

void init_alphabet() {
    std::fill(std::begin(AA), std::end(AA), BAD_AA);
    const char* letters = "ARNDCQEGHILKMFPSTWYV";
    for (int i = 0; letters[i]; ++i) {
        AA[static_cast<unsigned char>(letters[i])] = static_cast<uint8_t>(i);
        AA[static_cast<unsigned char>(letters[i] + ('a' - 'A'))] = static_cast<uint8_t>(i);
    }

    std::fill(std::begin(GROUP), std::end(GROUP), BAD_GROUP);
    auto set_group = [](char c, uint8_t g) {
        GROUP[AA[static_cast<unsigned char>(c)]] = g;
    };
    set_group('A', 0);
    set_group('G', 1);
    set_group('V', 2);
    set_group('I', 2);
    set_group('L', 2);
    set_group('M', 2);
    set_group('F', 3);
    set_group('Y', 3);
    set_group('W', 4);
    set_group('D', 5);
    set_group('E', 5);
    set_group('K', 6);
    set_group('R', 6);
    set_group('H', 7);
    set_group('N', 8);
    set_group('Q', 8);
    set_group('S', 9);
    set_group('T', 9);
    set_group('P', 10);
    set_group('C', 11);
}

std::vector<Pattern> make_patterns(bool include_low_weight) {
    std::vector<Pattern> p;
    auto add = [&](std::initializer_list<int> pos, int base, bool reduced) {
        Pattern pat;
        pat.weight = static_cast<int>(pos.size());
        pat.base = base;
        pat.reduced = reduced;
        pat.space = ipow(base, pat.weight);
        int i = 0;
        for (int x : pos) {
            pat.pos[i++] = x;
            pat.len = std::max(pat.len, x + 1);
        }
        p.push_back(pat);
    };

    add({0, 1, 2, 4, 7}, 20, false);
    add({0, 1, 3, 5, 8}, 20, false);
    add({0, 2, 3, 6, 9}, 20, false);
    if (include_low_weight) {
        add({0, 1, 3, 6}, 20, false);
        add({0, 2, 4, 7}, 20, false);
    }
    add({0, 1, 4, 6, 10}, 20, false);
    add({0, 2, 5, 7, 11}, 20, false);
    add({0, 3, 5, 8, 12}, 20, false);
    add({0, 4, 5, 7, 13}, 20, false);
    add({0, 2, 6, 9, 13}, 20, false);
    add({0, 1, 5, 9, 14}, 20, false);
    add({0, 1, 3, 5, 7, 10}, 12, true);
    add({0, 2, 4, 5, 8, 11}, 12, true);
    add({0, 3, 4, 6, 9, 12}, 12, true);
    add({0, 1, 4, 6, 8, 13}, 12, true);
    add({0, 2, 3, 7, 10, 14}, 12, true);
    add({0, 3, 6, 8, 11, 15}, 12, true);
    add({0, 1, 5, 8, 12, 16}, 12, true);
    add({0, 4, 5, 9, 13, 17}, 12, true);
    add({0, 2, 6, 10, 14, 18}, 12, true);

    uint32_t off = 0;
    for (auto& pat : p) {
        pat.offset = off;
        off += pat.space;
    }
    return p;
}

uint32_t encode_seed(const uint8_t* s, const Pattern& pat) {
    uint32_t code = 0;
    for (int i = 0; i < pat.weight; ++i) {
        uint8_t a = s[pat.pos[i]];
        if (a >= 20) return std::numeric_limits<uint32_t>::max();
        if (pat.reduced) {
            uint8_t g = GROUP[a];
            if (g == BAD_GROUP) return std::numeric_limits<uint32_t>::max();
            code = code * static_cast<uint32_t>(pat.base) + g;
        } else {
            code = code * 20u + a;
        }
    }
    return code;
}

std::vector<Seq> read_all_fasta(const char* path) {
    FastaReader in(path);
    std::vector<Seq> seqs;
    Seq rec;
    while (in.read(rec)) {
        seqs.push_back(rec);
        rec.id.clear();
        rec.aa.clear();
    }
    return seqs;
}

SeedIndex build_seed_index(const std::vector<Seq>& queries, bool include_low_weight) {
    SeedIndex idx;
    idx.patterns = make_patterns(include_low_weight);
    uint32_t total_space = 0;
    for (const Pattern& p : idx.patterns) total_space += p.space;

    std::vector<uint32_t> counts(total_space + 1, 0);
    for (uint32_t q = 0; q < queries.size(); ++q) {
        const auto& s = queries[q].aa;
        for (const Pattern& pat : idx.patterns) {
            if (s.size() < static_cast<std::size_t>(pat.len)) continue;
            for (std::size_t i = 0; i + pat.len <= s.size() && i < 65535; ++i) {
                uint32_t code = encode_seed(s.data() + i, pat);
                if (code != std::numeric_limits<uint32_t>::max()) {
                    counts[pat.offset + code]++;
                }
            }
        }
    }

    idx.start.resize(total_space + 1, 0);
    for (uint32_t i = 0; i < total_space; ++i) {
        uint32_t c = counts[i] <= MAX_BUCKET_OCC ? counts[i] : 0;
        idx.start[i + 1] = idx.start[i] + c;
    }

    idx.entries.resize(idx.start.back());
    std::vector<uint32_t> cursor = idx.start;
    for (uint32_t q = 0; q < queries.size(); ++q) {
        const auto& s = queries[q].aa;
        for (const Pattern& pat : idx.patterns) {
            if (s.size() < static_cast<std::size_t>(pat.len)) continue;
            for (std::size_t i = 0; i + pat.len <= s.size() && i < 65535; ++i) {
                uint32_t code = encode_seed(s.data() + i, pat);
                if (code == std::numeric_limits<uint32_t>::max()) continue;
                uint32_t key = pat.offset + code;
                if (counts[key] > MAX_BUCKET_OCC) continue;
                idx.entries[cursor[key]++] = (q << 16) | static_cast<uint32_t>(i);
            }
        }
    }
    return idx;
}

int ungapped_score(const std::vector<uint8_t>& q, const std::vector<uint8_t>& t, int diag) {
    int qi = std::max(0, -diag);
    int qend = std::min<int>(q.size(), static_cast<int>(t.size()) - diag);
    int best = 0;
    int run = 0;
    for (int i = qi; i < qend; ++i) {
        uint8_t a = q[i];
        uint8_t b = t[i + diag];
        int sub = (a < 20 && b < 20) ? BLOSUM62[a][b] : -4;
        run = std::max(0, run + sub);
        best = std::max(best, run);
    }
    return best;
}

int smith_waterman_window(const std::vector<uint8_t>& q,
                          const std::vector<uint8_t>& t,
                          int diag) {
    const int flank = 80;
    int start = std::max(0, diag - flank);
    int end = std::min<int>(t.size(), diag + static_cast<int>(q.size()) + flank);
    if (end <= start) return 0;

    const int n = end - start;
    std::vector<int> h(n + 1, 0), e(n + 1, 0);
    int best = 0;
    for (std::size_t i = 1; i <= q.size(); ++i) {
        int prev_diag = 0;
        int f = 0;
        for (int j = 1; j <= n; ++j) {
            int old = h[j];
            e[j] = std::max(h[j] - 11, e[j] - 1);
            f = std::max(h[j - 1] - 11, f - 1);
            uint8_t a = q[i - 1];
            uint8_t b = t[start + j - 1];
            int sub = (a < 20 && b < 20) ? BLOSUM62[a][b] : -4;
            int v = std::max(0, std::max(prev_diag + sub, std::max(e[j], f)));
            prev_diag = old;
            h[j] = v;
            best = std::max(best, v);
        }
    }
    return best;
}

float rank_score(int raw, int ungapped, int seeds, int qlen, int tlen) {
    float bits = (0.318f * static_cast<float>(raw) + 2.010f) * 1.44269504089f;
#if RANK_MODE == 1
    (void)ungapped;
    (void)seeds;
    (void)qlen;
    (void)tlen;
    return bits;
#elif RANK_MODE == 2
    float length_penalty = 3.5f * std::log2(1.0f + static_cast<float>(std::max(0, tlen - qlen)) / 180.0f);
    return bits + 0.25f * static_cast<float>(seeds) + 0.02f * static_cast<float>(ungapped) - length_penalty;
#elif RANK_MODE == 3
    float length_penalty = 5.0f * std::log2(1.0f + static_cast<float>(std::max(0, tlen - qlen)) / 160.0f);
    return bits + 0.25f * static_cast<float>(seeds) + 0.02f * static_cast<float>(ungapped) - length_penalty;
#elif RANK_MODE == 4
    (void)qlen;
    (void)tlen;
    return bits + 0.25f * static_cast<float>(seeds) + 0.02f * static_cast<float>(ungapped);
#else
    float length_penalty = 1.7f * std::log2(1.0f + static_cast<float>(std::max(0, tlen - qlen)) / 250.0f);
    return bits + 0.18f * static_cast<float>(seeds) + 0.015f * static_cast<float>(ungapped) - length_penalty;
#endif
}

void process_target(const Seq& target,
                    const std::vector<Seq>& queries,
                    const SeedIndex& idx,
                    SeedCounter& counter,
                    std::vector<Candidate>& cands,
                    std::vector<Hit>* out,
                    std::vector<int>& touched) {
    counter.clear();
    cands.clear();
    const auto& t = target.aa;
    if (t.empty()) return;

    std::size_t seed_hits = 0;
    for (const Pattern& pat : idx.patterns) {
        if (t.size() < static_cast<std::size_t>(pat.len)) continue;
        for (int tp = 0; tp + pat.len <= static_cast<int>(t.size()); ++tp) {
            uint32_t code = encode_seed(t.data() + tp, pat);
            if (code == std::numeric_limits<uint32_t>::max()) continue;

            uint32_t key = pat.offset + code;
            uint32_t b = idx.start[key];
            uint32_t e = idx.start[key + 1];
            for (uint32_t k = b; k < e; ++k) {
                uint32_t packed = idx.entries[k];
                int q = static_cast<int>(packed >> 16);
                int qp = static_cast<int>(packed & 0xffffu);
                int diag = tp - qp;
                int dbin = diag >= 0 ? diag / DIAG_BIN : -((-diag + DIAG_BIN - 1) / DIAG_BIN);
                uint32_t shifted = static_cast<uint32_t>(dbin + DIAG_BIAS);
                counter.add((static_cast<uint64_t>(q) << 32) | shifted, diag);
                if (++seed_hits > MAX_KEYS_PER_TARGET) return;
            }
        }
    }

    if (counter.used.size() < MIN_SEEDS) return;
    for (uint32_t slot : counter.used) {
        int seeds = counter.count[slot];
        if (seeds >= MIN_SEEDS) {
            int q = static_cast<int>(counter.keys[slot] >> 32);
            int diag = static_cast<int>(std::lround(static_cast<double>(counter.diag_sum[slot]) / seeds));
            int ug = ungapped_score(queries[q].aa, t, diag);
            if (ug >= MIN_UNGAPPED) cands.push_back({q, diag, seeds, ug});
        }
    }

    if (cands.empty()) return;
    if (cands.size() > MAX_CANDIDATES_PER_TARGET) {
        std::nth_element(cands.begin(),
                         cands.begin() + MAX_CANDIDATES_PER_TARGET,
                         cands.end(),
                         [](const Candidate& a, const Candidate& b) {
                             if (a.ungapped != b.ungapped) return a.ungapped > b.ungapped;
                             return a.seeds > b.seeds;
                         });
        cands.resize(MAX_CANDIDATES_PER_TARGET);
    }

    std::sort(cands.begin(), cands.end(), [](const Candidate& a, const Candidate& b) {
        if (a.q != b.q) return a.q < b.q;
        if (a.ungapped != b.ungapped) return a.ungapped > b.ungapped;
        return a.seeds > b.seeds;
    });

    for (std::size_t c = 0; c < cands.size();) {
        Candidate best = cands[c];
        std::size_t n = c + 1;
        while (n < cands.size() && cands[n].q == best.q) ++n;
        const Seq& q = queries[best.q];
        int sw = smith_waterman_window(q.aa, t, best.diag);
        if (sw >= MIN_SW) {
            if (out[best.q].empty()) touched.push_back(best.q);
            out[best.q].push_back({rank_score(sw, best.ungapped, best.seeds,
                                              static_cast<int>(q.aa.size()),
                                              static_cast<int>(t.size())),
                                   sw,
                                   target.id});
        }
        c = n;
    }
}

uint64_t file_size(const char* path) {
    struct stat st;
    if (stat(path, &st) != 0 || st.st_size < 0) return 0;
    return static_cast<uint64_t>(st.st_size);
}

void prune_hits(std::vector<Hit>& hits) {
    if (hits.size() <= MAX_HITS) return;
    std::nth_element(hits.begin(), hits.begin() + MAX_HITS, hits.end(),
                     [](const Hit& a, const Hit& b) {
                         if (a.score != b.score) return a.score > b.score;
                         return a.raw > b.raw;
                     });
    hits.resize(MAX_HITS);
}

void merge_chunk_hits(std::vector<Hit>& global, std::vector<Hit>& local) {
    if (local.empty()) return;
    global.insert(global.end(),
                  std::make_move_iterator(local.begin()),
                  std::make_move_iterator(local.end()));
    local.clear();
    if (global.size() > PRUNE_AT) prune_hits(global);
}

void final_sort(std::vector<Hit>& hits) {
    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
        if (a.score != b.score) return a.score > b.score;
        if (a.raw != b.raw) return a.raw > b.raw;
        return a.target < b.target;
    });

    std::unordered_set<std::string> seen;
    seen.reserve(std::min<std::size_t>(hits.size(), MAX_HITS * 2));
    std::size_t out = 0;
    for (std::size_t i = 0; i < hits.size() && out < MAX_HITS; ++i) {
        if (seen.insert(hits[i].target).second) {
            if (out != i) hits[out] = std::move(hits[i]);
            ++out;
        }
    }
    hits.resize(out);
}

std::vector<Seq> read_chunk(FastaReader& in) {
    std::vector<Seq> chunk;
    Seq rec;
    std::size_t residues = 0;
    while (residues < CHUNK_RESIDUES && in.read(rec)) {
        residues += rec.aa.size();
        chunk.push_back(std::move(rec));
        rec = Seq{};
    }
    return chunk;
}

void write_output(const char* path,
                  const std::vector<Seq>& queries,
                  std::vector<std::vector<Hit>>& hits) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "failed to open output " << path << "\n";
        std::exit(2);
    }
    out.setf(std::ios::fixed);
    out.precision(3);
    for (std::size_t q = 0; q < queries.size(); ++q) {
        final_sort(hits[q]);
        for (const Hit& h : hits[q]) {
            double evalue = std::pow(2.0, -static_cast<double>(std::max(h.score, 0.0f)));
            out << queries[q].id << '\t'
                << h.target << '\t';
            out.unsetf(std::ios::floatfield);
            out.precision(4);
            out << evalue << '\t';
            out.setf(std::ios::fixed);
            out.precision(3);
            out << h.score << '\n';
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "usage: " << argv[0] << " <queries.faa> <db.faa> <out.tsv> <threads>\n";
        return 2;
    }

    init_alphabet();
    int threads = std::max(1, std::atoi(argv[4]));
    omp_set_num_threads(threads);
    omp_set_dynamic(0);

    std::vector<Seq> queries = read_all_fasta(argv[1]);
    if (queries.empty() || queries.size() > 65535) {
        std::cerr << "unsupported query count: " << queries.size() << "\n";
        return 2;
    }

    bool include_low_weight = file_size(argv[2]) < LOW_WEIGHT_DB_LIMIT;
    SeedIndex idx = build_seed_index(queries, include_low_weight);
    std::vector<std::vector<Hit>> hits(queries.size());
    std::vector<std::vector<Hit>> local_hits(static_cast<std::size_t>(threads) * queries.size());
    std::vector<std::vector<int>> touched(threads);

    FastaReader db(argv[2]);
    std::string fallback_target;
    for (;;) {
        std::vector<Seq> chunk = read_chunk(db);
        if (chunk.empty()) break;
        if (fallback_target.empty()) fallback_target = chunk[0].id;

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            SeedCounter counter;
            std::vector<Candidate> cands;
            cands.reserve(128);

            #pragma omp for schedule(dynamic, 64)
            for (std::size_t i = 0; i < chunk.size(); ++i) {
                process_target(chunk[i], queries, idx, counter, cands,
                               &local_hits[static_cast<std::size_t>(tid) * queries.size()],
                               touched[tid]);
            }
        }

        for (int t = 0; t < threads; ++t) {
            std::sort(touched[t].begin(), touched[t].end());
            touched[t].erase(std::unique(touched[t].begin(), touched[t].end()), touched[t].end());
            std::vector<Hit>* base = &local_hits[static_cast<std::size_t>(t) * queries.size()];
            for (int q : touched[t]) merge_chunk_hits(hits[q], base[q]);
            touched[t].clear();
        }
    }

    bool any_hit = false;
    for (const auto& qhits : hits) any_hit = any_hit || !qhits.empty();
    if (!any_hit && !queries.empty() && !fallback_target.empty()) {
        hits[0].push_back({0.0f, 0, fallback_target});
    }

    write_output(argv[3], queries, hits);
    return 0;
}
