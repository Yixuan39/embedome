#include <cpp11.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#define EMBEDOME_HAS_NEON 1
#elif (defined(__x86_64__) || defined(_M_X64)) && (defined(__GNUC__) || defined(__clang__))
#include <cpuid.h>
#include <immintrin.h>
#define EMBEDOME_HAS_X86_SSSE3_DISPATCH 1
#endif

namespace {

constexpr int32_t kScale = 8;
constexpr int32_t kNegInf = -100000000;
constexpr int16_t kNegInf16 = -16000;
constexpr int16_t kSatGate16 = 30000;
constexpr int32_t kHalfWin = 20; // 41-residue interior window [i - 20, i + 20]
constexpr int32_t kMaxProteinLen = 10000000;
constexpr int32_t kGapOpenExt = 12 * kScale;
constexpr int32_t kGapExt = 1 * kScale;
constexpr int kMaxLanes = 16;
constexpr size_t kInterruptSlicePairs = 262144;
constexpr size_t kInterruptCellStride = 262144;

bool cpu_has_simd16() noexcept {
#if defined(EMBEDOME_HAS_NEON)
    return true;
#elif defined(EMBEDOME_HAS_X86_SSSE3_DISPATCH)
    static const bool supported = []() noexcept {
        unsigned int eax = 0, ebx = 0, ecx = 0, edx = 0;
        if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx)) return false;
        return (ecx & (1u << 9)) != 0; // Architectural CPUID.01H:ECX.SSSE3[bit 9]
    }();
    return supported;
#else
    return false;
#endif
}

const char* active_simd_backend() noexcept {
#if defined(EMBEDOME_HAS_NEON)
    return "neon";
#elif defined(EMBEDOME_HAS_X86_SSSE3_DISPATCH)
    return cpu_has_simd16() ? "ssse3" : "scalar";
#else
    return "scalar";
#endif
}

struct CancelContext {
    bool is_main = false;
    const std::atomic<bool>* failed = nullptr;
    size_t cell_budget = 0;

    inline bool cancelled() const noexcept {
        return failed != nullptr && failed->load(std::memory_order_relaxed);
    }

    inline bool poll(size_t work_units) {
        if (cancelled()) return true;
        if (is_main) {
            cell_budget += work_units;
            if (cell_budget >= kInterruptCellStride) {
                cell_budget = 0;
                cpp11::check_user_interrupt();
            }
        }
        return false;
    }
};

// Exception-safe RAII shared-memory thread runner. Joins every started thread
// on all exit paths, keeps `is_main = true` interrupt polling strictly on the
// main R thread (including while waiting for slower background workers),
// captures the first exception, signals sibling workers via `failed`, and
// rethrows on the main thread after all workers have joined.
template <typename WorkerFn>
void run_parallel_workers(int n_workers, WorkerFn&& fn) {
    std::atomic<bool> failed{false};
    if (n_workers <= 1) {
        CancelContext ctx{true, &failed, 0};
        fn(ctx);
        return;
    }

    std::mutex err_mu;
    std::exception_ptr first_err = nullptr;
    std::atomic<int> active_bg{0};
    std::vector<std::thread> pool;

    struct JoinGuard {
        std::vector<std::thread>& threads;
        ~JoinGuard() noexcept {
            for (auto& th : threads) {
                if (th.joinable()) th.join();
            }
        }
    } guard{pool};

    auto record_err = [&](std::exception_ptr ep) noexcept {
        failed.store(true, std::memory_order_relaxed);
        std::lock_guard<std::mutex> lk(err_mu);
        if (!first_err) first_err = ep;
    };

    pool.reserve(static_cast<size_t>(n_workers - 1));
    auto bg_entry = [&]() noexcept {
        try {
            CancelContext ctx{false, &failed, 0};
            fn(ctx);
        } catch (...) {
            record_err(std::current_exception());
        }
        active_bg.fetch_sub(1, std::memory_order_release);
    };

    for (int t = 1; t < n_workers; ++t) {
        active_bg.fetch_add(1, std::memory_order_relaxed);
        try {
            pool.emplace_back(bg_entry);
        } catch (...) {
            active_bg.fetch_sub(1, std::memory_order_release);
            record_err(std::current_exception());
            break;
        }
    }

    if (!failed.load(std::memory_order_relaxed)) {
        try {
            CancelContext main_ctx{true, &failed, 0};
            fn(main_ctx);
        } catch (...) {
            record_err(std::current_exception());
        }
    }

    while (active_bg.load(std::memory_order_acquire) > 0) {
        if (!failed.load(std::memory_order_relaxed)) {
            try {
                cpp11::check_user_interrupt();
            } catch (...) {
                record_err(std::current_exception());
            }
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }

    for (auto& th : pool) {
        if (th.joinable()) th.join();
    }
    if (first_err) {
        std::rethrow_exception(first_err);
    }
}

// Exact 25 x 25 BLOSUM62 table matching Biostrings / NCBI BLAST:
// A, R, N, D, C, Q, E, G, H, I, L, K, M, F, P, S, T, W, Y, V, B, J, Z, X, *
constexpr int8_t kBlosum62[25][25] = {
    { 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1, -1, -1, -4}, // A
    {-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1, -2,  0, -1, -4}, // R
    {-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  4, -3,  0, -1, -4}, // N
    {-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4, -3,  1, -1, -4}, // D
    { 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -1, -3, -1, -4}, // C
    {-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0, -2,  4, -1, -4}, // Q
    {-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1, -3,  4, -1, -4}, // E
    { 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -4, -2, -1, -4}, // G
    {-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0, -3,  0, -1, -4}, // H
    {-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3,  3, -3, -1, -4}, // I
    {-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4,  3, -3, -1, -4}, // L
    {-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0, -3,  1, -1, -4}, // K
    {-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3,  2, -1, -1, -4}, // M
    {-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3,  0, -3, -1, -4}, // F
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -3, -1, -1, -4}, // P
    { 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0, -2,  0, -1, -4}, // S
    { 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1, -1, -1, -4}, // T
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -2, -2, -1, -4}, // W
    {-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -1, -2, -1, -4}, // Y
    { 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3,  2, -2, -1, -4}, // V
    {-2, -1,  4,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4, -3,  0, -1, -4}, // B
    {-1, -2, -3, -3, -1, -2, -3, -4, -3,  3,  3, -3,  2,  0, -3, -2, -1, -2, -1,  2, -3,  3, -3, -1, -4}, // J
    {-1,  0,  0,  1, -3,  4,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -2, -2, -2,  0, -3,  4, -1, -4}, // Z
    {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4}, // X
    {-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1}  // *
};

// Robinson-Robinson (1991, PNAS 88:8880) background frequencies used by BLAST.
constexpr double kPiRaw[20] = {
    0.07805, 0.05129, 0.04487, 0.05364, 0.01925,
    0.04264, 0.06295, 0.07377, 0.02199, 0.05142,
    0.09019, 0.05744, 0.02243, 0.03856, 0.05203,
    0.07120, 0.05841, 0.01330, 0.03216, 0.06441
};

std::array<uint8_t, 256> make_aa_lut() {
    std::array<uint8_t, 256> lut{};
    lut.fill(23); // Default unknown / U / O -> X (23)
    constexpr const char* kAlpha = "ARNDCQEGHILKMFPSTWYVBJZX*";
    for (int i = 0; i < 25; ++i) {
        auto uc = static_cast<unsigned char>(kAlpha[i]);
        lut[uc] = static_cast<uint8_t>(i);
        if (uc >= 'A' && uc <= 'Z') {
            lut[uc - 'A' + 'a'] = static_cast<uint8_t>(i);
        }
    }
    lut[static_cast<unsigned char>('U')] = 23;
    lut[static_cast<unsigned char>('u')] = 23;
    lut[static_cast<unsigned char>('O')] = 23;
    lut[static_cast<unsigned char>('o')] = 23;
    return lut;
}

std::array<double, 20> make_bg_col() {
    double sum_pi = 0.0;
    for (double v : kPiRaw) sum_pi += v;
    std::array<double, 20> bg{};
    for (int a = 0; a < 20; ++a) {
        double acc = 0.0;
        for (int c = 0; c < 20; ++c) {
            acc += (kPiRaw[c] / sum_pi) * static_cast<double>(kBlosum62[c][a]);
        }
        bg[a] = acc;
    }
    return bg;
}

void compute_hauser_bias_20_i8(
    const std::vector<uint8_t>& seq,
    const std::array<double, 20>& bg_col,
    std::vector<int8_t>& bias_t_out,
    CancelContext& ctx
) {
    const int32_t L = static_cast<int32_t>(seq.size());
    bias_t_out.assign(20u * static_cast<size_t>(L), 0);
    std::array<int32_t, 20> win_cnt{};
    win_cnt.fill(0);

    int32_t cur_lo = 0;
    int32_t cur_hi = std::min(L - 1, kHalfWin);
    for (int32_t u = cur_lo; u <= cur_hi; ++u) {
        uint8_t c = seq[static_cast<size_t>(u)];
        if (c < 20) ++win_cnt[c];
    }

    for (int32_t i = 0; i < L; ++i) {
        if ((i & 255) == 0 && ctx.poll(256u * 20u)) return;
        const int32_t want_lo = std::max<int32_t>(0, i - kHalfWin);
        const int32_t want_hi = std::min<int32_t>(L - 1, i + kHalfWin);
        while (cur_lo < want_lo) {
            uint8_t c = seq[static_cast<size_t>(cur_lo)];
            if (c < 20) --win_cnt[c];
            ++cur_lo;
        }
        while (cur_hi < want_hi) {
            ++cur_hi;
            uint8_t c = seq[static_cast<size_t>(cur_hi)];
            if (c < 20) ++win_cnt[c];
        }
        if (seq[static_cast<size_t>(i)] >= 20) {
            continue;
        }
        const double inv_w = 1.0 / static_cast<double>(want_hi - want_lo + 1);
        for (int a = 0; a < 20; ++a) {
            int32_t dot = 0;
            for (int c = 0; c < 20; ++c) {
                dot += win_cnt[c] * static_cast<int32_t>(kBlosum62[c][a]);
            }
            const double b_val = (bg_col[a] - static_cast<double>(dot) * inv_w) *
                static_cast<double>(kScale);
            bias_t_out[static_cast<size_t>(a) * static_cast<size_t>(L) +
                       static_cast<size_t>(i)] =
                static_cast<int8_t>(std::nearbyint(b_val));
        }
    }
}

struct HauserCatalog {
    std::vector<std::vector<uint8_t>> enc_seqs;
    std::vector<std::vector<int8_t>> biases;
    std::vector<int8_t> zero_row;
    int16_t sub25[25][25]{};
    int8_t sub25_s8[25][32]{};
    int32_t max_len = 1;
    bool use_comp = true;

    HauserCatalog(
        const std::vector<const char*>& raw_ptrs,
        const std::vector<int32_t>& raw_lens,
        bool comp,
        int n_threads
    ) : use_comp(comp) {
        const size_t n = raw_ptrs.size();
        enc_seqs.resize(n);
        if (use_comp) biases.resize(n);

        for (int r = 0; r < 25; ++r) {
            for (int c = 0; c < 32; ++c) {
                if (c < 25) {
                    const int32_t sc = static_cast<int32_t>(kBlosum62[r][c]) * kScale;
                    sub25[r][c] = static_cast<int16_t>(sc);
                    sub25_s8[r][c] = static_cast<int8_t>(sc);
                } else {
                    sub25_s8[r][c] = 0;
                }
            }
        }
        for (int32_t len : raw_lens) {
            if (len > max_len) max_len = len;
        }
        zero_row.assign(static_cast<size_t>(max_len), 0);

        const auto aa_lut = make_aa_lut();
        const auto bg_col = make_bg_col();

        std::atomic<size_t> next_idx{0};
        const int nw = std::max(1, std::min<int>(n_threads,
            static_cast<int>((n + 63) / 64)));

        run_parallel_workers(nw, [&](CancelContext& ctx) {
            while (!ctx.cancelled()) {
                const size_t base = next_idx.fetch_add(64, std::memory_order_relaxed);
                if (base >= n) break;
                const size_t hi = std::min(n, base + 64);
                for (size_t u = base; u < hi; ++u) {
                    if (ctx.poll(static_cast<size_t>(raw_lens[u]))) return;
                    const size_t len = static_cast<size_t>(raw_lens[u]);
                    const char* src = raw_ptrs[u];
                    auto& dst = enc_seqs[u];
                    dst.resize(len);
                    for (size_t pos = 0; pos < len; ++pos) {
                        dst[pos] = aa_lut[static_cast<unsigned char>(src[pos])];
                    }
                    if (use_comp) {
                        compute_hauser_bias_20_i8(dst, bg_col, biases[u], ctx);
                    }
                }
            }
        });
    }
};

struct ThreadWorkspace {
    std::vector<int32_t> H_row;
    std::vector<int32_t> F_row;
    std::vector<int16_t> H_vec16;
    std::vector<int16_t> F_vec16;
    std::vector<uint8_t> q_pack;
    std::vector<int8_t> bq_pack;

    void ensure_scalar(int32_t len) {
        const size_t need = static_cast<size_t>(std::max<int32_t>(len, 1));
        if (H_row.size() < need) {
            H_row.resize(need);
            F_row.resize(need);
        }
    }

    void ensure_simd(int32_t lq_max, bool use_comp) {
        const size_t cells = static_cast<size_t>(std::max<int32_t>(lq_max, 1)) * kMaxLanes;
        if (H_vec16.size() < cells) {
            H_vec16.resize(cells);
            F_vec16.resize(cells);
            q_pack.resize(cells);
        }
        if (use_comp) {
            const size_t b_cells = 20u * cells;
            if (bq_pack.size() < b_cells) {
                bq_pack.resize(b_cells);
            }
        }
    }
};

int32_t sw_forward_end_1(
    const uint8_t* p,
    const int8_t* bp_t,
    int32_t lp,
    const uint8_t* q,
    const int8_t* bq_t,
    int32_t lq,
    const int16_t sub25[25][25],
    const int8_t* zero_row,
    bool use_comp,
    ThreadWorkspace& ws,
    CancelContext& ctx,
    int32_t& best_ei,
    int32_t& best_ej
) {
    ws.ensure_scalar(lq);
    int32_t* H_row = ws.H_row.data();
    int32_t* F_row = ws.F_row.data();
    std::fill_n(H_row, lq, 0);
    std::fill_n(F_row, lq, kNegInf);

    int32_t best = 0;
    best_ei = -1;
    best_ej = -1;

    if (use_comp) {
        int32_t bp_i[25] = {0};
        for (int32_t i = 0; i < lp; ++i) {
            if ((i & 31) == 0 && ctx.poll(static_cast<size_t>(lq) * 32u)) {
                return 0;
            }
            const uint8_t aa_p = p[i];
            const int16_t* sub_row = sub25[aa_p];
            if (aa_p < 20) {
                for (int a = 0; a < 20; ++a) {
                    bp_i[a] = bp_t[static_cast<size_t>(a) *
                                   static_cast<size_t>(lp) +
                                   static_cast<size_t>(i)];
                }
            } else {
                std::fill_n(bp_i, 20, 0);
            }
            const int8_t* bq_col = (aa_p < 20)
                ? (bq_t + static_cast<size_t>(aa_p) * static_cast<size_t>(lq))
                : zero_row;

            int32_t h_diag = 0;
            int32_t h_left = 0;
            int32_t e = kNegInf;

            for (int32_t j = 0; j < lq; ++j) {
                const uint8_t aa_q = q[j];
                const int32_t s_val = sub_row[aa_q] +
                    (bp_i[aa_q] + static_cast<int32_t>(bq_col[j])) / 2;
                const int32_t h_up = H_row[j];
                const int32_t f = std::max(h_up - kGapOpenExt, F_row[j] - kGapExt);
                F_row[j] = f;
                e = std::max(h_left - kGapOpenExt, e - kGapExt);
                const int32_t m_sc = (h_diag > 0) ? (h_diag + s_val) : s_val;
                const int32_t h = std::max(std::max(0, m_sc), std::max(e, f));
                if (h > best) {
                    best = h;
                    best_ei = i;
                    best_ej = j;
                }
                h_diag = h_up;
                h_left = h;
                H_row[j] = h;
            }
        }
    } else {
        for (int32_t i = 0; i < lp; ++i) {
            if ((i & 31) == 0 && ctx.poll(static_cast<size_t>(lq) * 32u)) {
                return 0;
            }
            const int16_t* sub_row = sub25[p[i]];
            int32_t h_diag = 0;
            int32_t h_left = 0;
            int32_t e = kNegInf;
            for (int32_t j = 0; j < lq; ++j) {
                const int32_t s_val = sub_row[q[j]];
                const int32_t h_up = H_row[j];
                const int32_t f = std::max(h_up - kGapOpenExt, F_row[j] - kGapExt);
                F_row[j] = f;
                e = std::max(h_left - kGapOpenExt, e - kGapExt);
                const int32_t m_sc = (h_diag > 0) ? (h_diag + s_val) : s_val;
                const int32_t h = std::max(std::max(0, m_sc), std::max(e, f));
                if (h > best) {
                    best = h;
                    best_ei = i;
                    best_ej = j;
                }
                h_diag = h_up;
                h_left = h;
                H_row[j] = h;
            }
        }
    }
    return best;
}

void sw_reverse_start_1(
    const uint8_t* p,
    const int8_t* bp_t,
    int32_t lp,
    const uint8_t* q,
    const int8_t* bq_t,
    int32_t lq,
    int32_t best_ei,
    int32_t best_ej,
    const int16_t sub25[25][25],
    const int8_t* zero_row,
    bool use_comp,
    ThreadWorkspace& ws,
    CancelContext& ctx,
    int32_t& best_si,
    int32_t& best_sj
) {
    const int32_t sub_lq = best_ej + 1;
    ws.ensure_scalar(sub_lq);
    int32_t* H_row = ws.H_row.data();
    int32_t* F_row = ws.F_row.data();
    std::fill_n(H_row, sub_lq, 0);
    std::fill_n(F_row, sub_lq, kNegInf);

    int32_t rev_best = 0;
    best_si = best_ei;
    best_sj = best_ej;

    int32_t bp_i[25] = {0};
    for (int32_t i = best_ei; i >= 0; --i) {
        if (((best_ei - i) & 31) == 0 &&
            ctx.poll(static_cast<size_t>(sub_lq) * 32u)) {
            return;
        }
        const uint8_t aa_p = p[i];
        const int16_t* sub_row = sub25[aa_p];
        if (use_comp) {
            if (aa_p < 20) {
                for (int a = 0; a < 20; ++a) {
                    bp_i[a] = bp_t[static_cast<size_t>(a) *
                                   static_cast<size_t>(lp) +
                                   static_cast<size_t>(i)];
                }
            } else {
                std::fill_n(bp_i, 20, 0);
            }
        }
        const int8_t* bq_col = (use_comp && aa_p < 20)
            ? (bq_t + static_cast<size_t>(aa_p) * static_cast<size_t>(lq))
            : zero_row;

        int32_t h_diag = 0;
        int32_t h_left = 0;
        int32_t e = kNegInf;

        if (use_comp) {
            for (int32_t jr = 0; jr < sub_lq; ++jr) {
                const int32_t j = best_ej - jr;
                const uint8_t aa_q = q[j];
                const int32_t s_val = sub_row[aa_q] +
                    (bp_i[aa_q] + static_cast<int32_t>(bq_col[j])) / 2;
                const int32_t h_up = H_row[jr];
                const int32_t f = std::max(h_up - kGapOpenExt, F_row[jr] - kGapExt);
                F_row[jr] = f;
                e = std::max(h_left - kGapOpenExt, e - kGapExt);
                const int32_t m_sc = (h_diag > 0) ? (h_diag + s_val) : s_val;
                const int32_t h = std::max(std::max(0, m_sc), std::max(e, f));
                if (h > rev_best) {
                    rev_best = h;
                    best_si = i;
                    best_sj = j;
                }
                h_diag = h_up;
                h_left = h;
                H_row[jr] = h;
            }
        } else {
            for (int32_t jr = 0; jr < sub_lq; ++jr) {
                const int32_t j = best_ej - jr;
                const int32_t s_val = sub_row[q[j]];
                const int32_t h_up = H_row[jr];
                const int32_t f = std::max(h_up - kGapOpenExt, F_row[jr] - kGapExt);
                F_row[jr] = f;
                e = std::max(h_left - kGapOpenExt, e - kGapExt);
                const int32_t m_sc = (h_diag > 0) ? (h_diag + s_val) : s_val;
                const int32_t h = std::max(std::max(0, m_sc), std::max(e, f));
                if (h > rev_best) {
                    rev_best = h;
                    best_si = i;
                    best_sj = j;
                }
                h_diag = h_up;
                h_left = h;
                H_row[jr] = h;
            }
        }
    }
}

#if defined(EMBEDOME_HAS_NEON)
void run_neon_dp16(
    const HauserCatalog& cat,
    const uint8_t* p,
    const int8_t* bp_t,
    int32_t lp,
    const int16_t* lq_v,
    int32_t lq_min,
    int32_t lq_max,
    const uint8_t* q_pack,
    const int8_t* bq_pack,
    int16_t* H_vec,
    int16_t* F_vec,
    int16_t* best16,
    int16_t* ei16,
    int16_t* ej16,
    CancelContext& ctx
) {
    const int16x8_t v_zero = vdupq_n_s16(0);
    const int16x8_t v_go = vdupq_n_s16(static_cast<int16_t>(kGapOpenExt));
    const int16x8_t v_ge = vdupq_n_s16(static_cast<int16_t>(kGapExt));
    const int16x8_t v_neginf = vdupq_n_s16(kNegInf16);
    const int16x8_t v_lq_lo = vld1q_s16(lq_v);
    const int16x8_t v_lq_hi = vld1q_s16(lq_v + 8);

    int16x8_t v_best_lo = v_zero, v_best_hi = v_zero;
    int16x8_t v_ei_lo = vdupq_n_s16(-1), v_ei_hi = vdupq_n_s16(-1);
    int16x8_t v_ej_lo = vdupq_n_s16(-1), v_ej_hi = vdupq_n_s16(-1);

    alignas(32) int8_t bp_buf[32] = {0};
    for (int32_t i = 0; i < lp; ++i) {
        if ((i & 31) == 0 &&
            ctx.poll(static_cast<size_t>(lq_max) * kMaxLanes * 32u)) {
            return;
        }
        const uint8_t aa_p = p[i];
        const int16x8_t v_i = vdupq_n_s16(static_cast<int16_t>(i));
        const uint8x16x2_t sub_tbl = {
            vreinterpretq_u8_s8(vld1q_s8(cat.sub25_s8[aa_p])),
            vreinterpretq_u8_s8(vld1q_s8(cat.sub25_s8[aa_p] + 16))
        };

        int16x8_t hd_lo = v_zero, hd_hi = v_zero;
        int16x8_t hl_lo = v_zero, hl_hi = v_zero;
        int16x8_t e_lo = v_neginf, e_hi = v_neginf;

        if (cat.use_comp && aa_p < 20) {
            for (int a = 0; a < 20; ++a) {
                bp_buf[a] = bp_t[static_cast<size_t>(a) *
                                 static_cast<size_t>(lp) +
                                 static_cast<size_t>(i)];
            }
            const uint8x16x2_t bp_tbl = {
                vreinterpretq_u8_s8(vld1q_s8(bp_buf)),
                vreinterpretq_u8_s8(vld1q_s8(bp_buf + 16))
            };
            const int8_t* bq_a = bq_pack +
                static_cast<size_t>(aa_p) * static_cast<size_t>(lq_max) * kMaxLanes;

            for (int32_t j = 0; j < lq_max; ++j) {
                const size_t off = static_cast<size_t>(j) * kMaxLanes;
                const uint8x16_t qv = vld1q_u8(q_pack + off);
                const int8x16_t sub8 = vreinterpretq_s8_u8(vqtbl2q_u8(sub_tbl, qv));
                const int8x16_t bp8 = vreinterpretq_s8_u8(vqtbl2q_u8(bp_tbl, qv));
                const int8x16_t bq8 = vld1q_s8(bq_a + off);

                const int16x8_t sum_lo = vaddl_s8(vget_low_s8(bp8), vget_low_s8(bq8));
                const int16x8_t sum_hi = vaddl_s8(vget_high_s8(bp8), vget_high_s8(bq8));
                const int16x8_t corr_lo = vshrq_n_s16(vsubq_s16(sum_lo, vshrq_n_s16(sum_lo, 15)), 1);
                const int16x8_t corr_hi = vshrq_n_s16(vsubq_s16(sum_hi, vshrq_n_s16(sum_hi, 15)), 1);
                const int16x8_t s_lo = vaddq_s16(vmovl_s8(vget_low_s8(sub8)), corr_lo);
                const int16x8_t s_hi = vaddq_s16(vmovl_s8(vget_high_s8(sub8)), corr_hi);

                const int16x8_t hup_lo = vld1q_s16(H_vec + off);
                const int16x8_t hup_hi = vld1q_s16(H_vec + off + 8);
                const int16x8_t f_lo = vmaxq_s16(vqsubq_s16(hup_lo, v_go), vqsubq_s16(vld1q_s16(F_vec + off), v_ge));
                const int16x8_t f_hi = vmaxq_s16(vqsubq_s16(hup_hi, v_go), vqsubq_s16(vld1q_s16(F_vec + off + 8), v_ge));
                vst1q_s16(F_vec + off, f_lo);
                vst1q_s16(F_vec + off + 8, f_hi);

                e_lo = vmaxq_s16(vqsubq_s16(hl_lo, v_go), vqsubq_s16(e_lo, v_ge));
                e_hi = vmaxq_s16(vqsubq_s16(hl_hi, v_go), vqsubq_s16(e_hi, v_ge));

                const int16x8_t m_lo = vqaddq_s16(vmaxq_s16(hd_lo, v_zero), s_lo);
                const int16x8_t m_hi = vqaddq_s16(vmaxq_s16(hd_hi, v_zero), s_hi);
                const int16x8_t h_lo = vmaxq_s16(vmaxq_s16(v_zero, m_lo), vmaxq_s16(e_lo, f_lo));
                const int16x8_t h_hi = vmaxq_s16(vmaxq_s16(v_zero, m_hi), vmaxq_s16(e_hi, f_hi));

                const int16x8_t v_j = vdupq_n_s16(static_cast<int16_t>(j));
                uint16x8_t gt_lo = vcgtq_s16(h_lo, v_best_lo);
                uint16x8_t gt_hi = vcgtq_s16(h_hi, v_best_hi);
                if (j >= lq_min) {
                    gt_lo = vandq_u16(vcltq_s16(v_j, v_lq_lo), gt_lo);
                    gt_hi = vandq_u16(vcltq_s16(v_j, v_lq_hi), gt_hi);
                }
                v_best_lo = vbslq_s16(gt_lo, h_lo, v_best_lo);
                v_best_hi = vbslq_s16(gt_hi, h_hi, v_best_hi);
                v_ei_lo = vbslq_s16(gt_lo, v_i, v_ei_lo);
                v_ei_hi = vbslq_s16(gt_hi, v_i, v_ei_hi);
                v_ej_lo = vbslq_s16(gt_lo, v_j, v_ej_lo);
                v_ej_hi = vbslq_s16(gt_hi, v_j, v_ej_hi);

                hd_lo = hup_lo; hd_hi = hup_hi;
                hl_lo = h_lo;   hl_hi = h_hi;
                vst1q_s16(H_vec + off, h_lo);
                vst1q_s16(H_vec + off + 8, h_hi);
            }
        } else {
            for (int32_t j = 0; j < lq_max; ++j) {
                const size_t off = static_cast<size_t>(j) * kMaxLanes;
                const uint8x16_t qv = vld1q_u8(q_pack + off);
                const int8x16_t sub8 = vreinterpretq_s8_u8(vqtbl2q_u8(sub_tbl, qv));
                const int16x8_t s_lo = vmovl_s8(vget_low_s8(sub8));
                const int16x8_t s_hi = vmovl_s8(vget_high_s8(sub8));

                const int16x8_t hup_lo = vld1q_s16(H_vec + off);
                const int16x8_t hup_hi = vld1q_s16(H_vec + off + 8);
                const int16x8_t f_lo = vmaxq_s16(vqsubq_s16(hup_lo, v_go), vqsubq_s16(vld1q_s16(F_vec + off), v_ge));
                const int16x8_t f_hi = vmaxq_s16(vqsubq_s16(hup_hi, v_go), vqsubq_s16(vld1q_s16(F_vec + off + 8), v_ge));
                vst1q_s16(F_vec + off, f_lo);
                vst1q_s16(F_vec + off + 8, f_hi);

                e_lo = vmaxq_s16(vqsubq_s16(hl_lo, v_go), vqsubq_s16(e_lo, v_ge));
                e_hi = vmaxq_s16(vqsubq_s16(hl_hi, v_go), vqsubq_s16(e_hi, v_ge));

                const int16x8_t m_lo = vqaddq_s16(vmaxq_s16(hd_lo, v_zero), s_lo);
                const int16x8_t m_hi = vqaddq_s16(vmaxq_s16(hd_hi, v_zero), s_hi);
                const int16x8_t h_lo = vmaxq_s16(vmaxq_s16(v_zero, m_lo), vmaxq_s16(e_lo, f_lo));
                const int16x8_t h_hi = vmaxq_s16(vmaxq_s16(v_zero, m_hi), vmaxq_s16(e_hi, f_hi));

                const int16x8_t v_j = vdupq_n_s16(static_cast<int16_t>(j));
                const uint16x8_t gt_lo = vandq_u16(vcltq_s16(v_j, v_lq_lo), vcgtq_s16(h_lo, v_best_lo));
                const uint16x8_t gt_hi = vandq_u16(vcltq_s16(v_j, v_lq_hi), vcgtq_s16(h_hi, v_best_hi));
                v_best_lo = vbslq_s16(gt_lo, h_lo, v_best_lo);
                v_best_hi = vbslq_s16(gt_hi, h_hi, v_best_hi);
                v_ei_lo = vbslq_s16(gt_lo, v_i, v_ei_lo);
                v_ei_hi = vbslq_s16(gt_hi, v_i, v_ei_hi);
                v_ej_lo = vbslq_s16(gt_lo, v_j, v_ej_lo);
                v_ej_hi = vbslq_s16(gt_hi, v_j, v_ej_hi);

                hd_lo = hup_lo; hd_hi = hup_hi;
                hl_lo = h_lo;   hl_hi = h_hi;
                vst1q_s16(H_vec + off, h_lo);
                vst1q_s16(H_vec + off + 8, h_hi);
            }
        }
    }
    vst1q_s16(best16, v_best_lo);
    vst1q_s16(best16 + 8, v_best_hi);
    vst1q_s16(ei16, v_ei_lo);
    vst1q_s16(ei16 + 8, v_ei_hi);
    vst1q_s16(ej16, v_ej_lo);
    vst1q_s16(ej16 + 8, v_ej_hi);
}
#elif defined(EMBEDOME_HAS_X86_SSSE3_DISPATCH)
__attribute__((target("ssse3")))
void run_ssse3_dp16(
    const HauserCatalog& cat,
    const uint8_t* p,
    const int8_t* bp_t,
    int32_t lp,
    const int16_t* lq_v,
    int32_t lq_max,
    const uint8_t* q_pack,
    const int8_t* bq_pack,
    int16_t* H_vec,
    int16_t* F_vec,
    int16_t* best16,
    int16_t* ei16,
    int16_t* ej16,
    CancelContext& ctx
) {
    const __m128i v_zero = _mm_setzero_si128();
    const __m128i v_go = _mm_set1_epi16(static_cast<int16_t>(kGapOpenExt));
    const __m128i v_ge = _mm_set1_epi16(static_cast<int16_t>(kGapExt));
    const __m128i v_neginf = _mm_set1_epi16(kNegInf16);
    const __m128i v_lq_lo = _mm_load_si128(reinterpret_cast<const __m128i*>(lq_v));
    const __m128i v_lq_hi = _mm_load_si128(reinterpret_cast<const __m128i*>(lq_v + 8));
    const __m128i v_16 = _mm_set1_epi8(16);
    const __m128i v_15 = _mm_set1_epi8(15);

    __m128i v_best_lo = v_zero, v_best_hi = v_zero;
    __m128i v_ei_lo = _mm_set1_epi16(-1), v_ei_hi = _mm_set1_epi16(-1);
    __m128i v_ej_lo = _mm_set1_epi16(-1), v_ej_hi = _mm_set1_epi16(-1);

    alignas(32) int8_t bp_buf[32] = {0};
    for (int32_t i = 0; i < lp; ++i) {
        if ((i & 31) == 0 &&
            ctx.poll(static_cast<size_t>(lq_max) * kMaxLanes * 32u)) {
            return;
        }
        const uint8_t aa_p = p[i];
        const __m128i v_i = _mm_set1_epi16(static_cast<int16_t>(i));
        const __m128i sub_t0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(cat.sub25_s8[aa_p]));
        const __m128i sub_t1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(cat.sub25_s8[aa_p] + 16));

        __m128i hd_lo = v_zero, hd_hi = v_zero;
        __m128i hl_lo = v_zero, hl_hi = v_zero;
        __m128i e_lo = v_neginf, e_hi = v_neginf;

        if (cat.use_comp && aa_p < 20) {
            for (int a = 0; a < 20; ++a) {
                bp_buf[a] = bp_t[static_cast<size_t>(a) *
                                 static_cast<size_t>(lp) +
                                 static_cast<size_t>(i)];
            }
        } else {
            std::memset(bp_buf, 0, 20);
        }
        const __m128i bp_t0 = _mm_load_si128(reinterpret_cast<const __m128i*>(bp_buf));
        const __m128i bp_t1 = _mm_load_si128(reinterpret_cast<const __m128i*>(bp_buf + 16));
        const int8_t* bq_a = (cat.use_comp && aa_p < 20)
            ? (bq_pack + static_cast<size_t>(aa_p) * static_cast<size_t>(lq_max) * kMaxLanes)
            : nullptr;

        for (int32_t j = 0; j < lq_max; ++j) {
            const size_t off = static_cast<size_t>(j) * kMaxLanes;
            const __m128i qv = _mm_loadu_si128(reinterpret_cast<const __m128i*>(q_pack + off));
            const __m128i qv_hi_idx = _mm_sub_epi8(qv, v_16);
            const __m128i hi_mask = _mm_cmpgt_epi8(qv, v_15);
            const __m128i sub8 = _mm_or_si128(
                _mm_andnot_si128(hi_mask, _mm_shuffle_epi8(sub_t0, qv)),
                _mm_and_si128(hi_mask, _mm_shuffle_epi8(sub_t1, qv_hi_idx))
            );
            __m128i s_lo = _mm_srai_epi16(_mm_unpacklo_epi8(sub8, sub8), 8);
            __m128i s_hi = _mm_srai_epi16(_mm_unpackhi_epi8(sub8, sub8), 8);

            if (bq_a != nullptr) {
                const __m128i bp8 = _mm_or_si128(
                    _mm_andnot_si128(hi_mask, _mm_shuffle_epi8(bp_t0, qv)),
                    _mm_and_si128(hi_mask, _mm_shuffle_epi8(bp_t1, qv_hi_idx))
                );
                const __m128i bq8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(bq_a + off));
                const __m128i bp_lo = _mm_srai_epi16(_mm_unpacklo_epi8(bp8, bp8), 8);
                const __m128i bp_hi = _mm_srai_epi16(_mm_unpackhi_epi8(bp8, bp8), 8);
                const __m128i bq_lo = _mm_srai_epi16(_mm_unpacklo_epi8(bq8, bq8), 8);
                const __m128i bq_hi = _mm_srai_epi16(_mm_unpackhi_epi8(bq8, bq8), 8);
                const __m128i sum_lo = _mm_add_epi16(bp_lo, bq_lo);
                const __m128i sum_hi = _mm_add_epi16(bp_hi, bq_hi);
                const __m128i corr_lo = _mm_srai_epi16(_mm_sub_epi16(sum_lo, _mm_srai_epi16(sum_lo, 15)), 1);
                const __m128i corr_hi = _mm_srai_epi16(_mm_sub_epi16(sum_hi, _mm_srai_epi16(sum_hi, 15)), 1);
                s_lo = _mm_add_epi16(s_lo, corr_lo);
                s_hi = _mm_add_epi16(s_hi, corr_hi);
            }

            const __m128i hup_lo = _mm_loadu_si128(reinterpret_cast<const __m128i*>(H_vec + off));
            const __m128i hup_hi = _mm_loadu_si128(reinterpret_cast<const __m128i*>(H_vec + off + 8));
            const __m128i f_lo = _mm_max_epi16(_mm_subs_epi16(hup_lo, v_go), _mm_subs_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(F_vec + off)), v_ge));
            const __m128i f_hi = _mm_max_epi16(_mm_subs_epi16(hup_hi, v_go), _mm_subs_epi16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(F_vec + off + 8)), v_ge));
            _mm_storeu_si128(reinterpret_cast<__m128i*>(F_vec + off), f_lo);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(F_vec + off + 8), f_hi);

            e_lo = _mm_max_epi16(_mm_subs_epi16(hl_lo, v_go), _mm_subs_epi16(e_lo, v_ge));
            e_hi = _mm_max_epi16(_mm_subs_epi16(hl_hi, v_go), _mm_subs_epi16(e_hi, v_ge));

            const __m128i m_lo = _mm_adds_epi16(_mm_max_epi16(hd_lo, v_zero), s_lo);
            const __m128i m_hi = _mm_adds_epi16(_mm_max_epi16(hd_hi, v_zero), s_hi);
            const __m128i h_lo = _mm_max_epi16(_mm_max_epi16(v_zero, m_lo), _mm_max_epi16(e_lo, f_lo));
            const __m128i h_hi = _mm_max_epi16(_mm_max_epi16(v_zero, m_hi), _mm_max_epi16(e_hi, f_hi));

            const __m128i v_j = _mm_set1_epi16(static_cast<int16_t>(j));
            const __m128i gt_lo = _mm_and_si128(_mm_cmplt_epi16(v_j, v_lq_lo), _mm_cmpgt_epi16(h_lo, v_best_lo));
            const __m128i gt_hi = _mm_and_si128(_mm_cmplt_epi16(v_j, v_lq_hi), _mm_cmpgt_epi16(h_hi, v_best_hi));
            v_best_lo = _mm_or_si128(_mm_and_si128(gt_lo, h_lo), _mm_andnot_si128(gt_lo, v_best_lo));
            v_best_hi = _mm_or_si128(_mm_and_si128(gt_hi, h_hi), _mm_andnot_si128(gt_hi, v_best_hi));
            v_ei_lo = _mm_or_si128(_mm_and_si128(gt_lo, v_i), _mm_andnot_si128(gt_lo, v_ei_lo));
            v_ei_hi = _mm_or_si128(_mm_and_si128(gt_hi, v_i), _mm_andnot_si128(gt_hi, v_ei_hi));
            v_ej_lo = _mm_or_si128(_mm_and_si128(gt_lo, v_j), _mm_andnot_si128(gt_lo, v_ej_lo));
            v_ej_hi = _mm_or_si128(_mm_and_si128(gt_hi, v_j), _mm_andnot_si128(gt_hi, v_ej_hi));

            hd_lo = hup_lo; hd_hi = hup_hi;
            hl_lo = h_lo;   hl_hi = h_hi;
            _mm_storeu_si128(reinterpret_cast<__m128i*>(H_vec + off), h_lo);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(H_vec + off + 8), h_hi);
        }
    }
    _mm_store_si128(reinterpret_cast<__m128i*>(best16), v_best_lo);
    _mm_store_si128(reinterpret_cast<__m128i*>(best16 + 8), v_best_hi);
    _mm_store_si128(reinterpret_cast<__m128i*>(ei16), v_ei_lo);
    _mm_store_si128(reinterpret_cast<__m128i*>(ei16 + 8), v_ei_hi);
    _mm_store_si128(reinterpret_cast<__m128i*>(ej16), v_ej_lo);
    _mm_store_si128(reinterpret_cast<__m128i*>(ej16 + 8), v_ej_hi);
}
#endif

void sw_forward_end_batch16(
    const HauserCatalog& cat,
    size_t sp,
    const size_t* sq_active,
    int n_active,
    ThreadWorkspace& ws,
    CancelContext& ctx,
    int32_t* best_out,
    int32_t* ei_out,
    int32_t* ej_out
) {
    const uint8_t* p = cat.enc_seqs[sp].data();
    const int32_t lp = static_cast<int32_t>(cat.enc_seqs[sp].size());
    const int8_t* bp_t = cat.use_comp ? cat.biases[sp].data() : nullptr;

    auto run_scalar_all = [&]() {
        for (int u = 0; u < n_active; ++u) {
            if (ctx.cancelled()) return;
            const size_t sq = sq_active[u];
            best_out[u] = sw_forward_end_1(
                p, bp_t, lp,
                cat.enc_seqs[sq].data(),
                cat.use_comp ? cat.biases[sq].data() : nullptr,
                static_cast<int32_t>(cat.enc_seqs[sq].size()),
                cat.sub25, cat.zero_row.data(), cat.use_comp,
                ws, ctx, ei_out[u], ej_out[u]
            );
        }
    };

    // Select scalar fallback BEFORE allocating or packing any SIMD buffers when
    // hardware SIMD is absent or query exceeds 16-bit signed coordinate limits.
    if (!cpu_has_simd16() || lp > 32767) {
        run_scalar_all();
        return;
    }

    alignas(32) int16_t lq_v[kMaxLanes];
    int32_t lq_min = kMaxProteinLen;
    int32_t lq_max = 0;
    for (int l = 0; l < n_active; ++l) {
        const int32_t lq = static_cast<int32_t>(cat.enc_seqs[sq_active[l]].size());
        if (lq > 32767) {
            run_scalar_all();
            return;
        }
        lq_v[l] = static_cast<int16_t>(lq);
        if (lq < lq_min) lq_min = lq;
        if (lq > lq_max) lq_max = lq;
    }
    for (int l = n_active; l < kMaxLanes; ++l) {
        lq_v[l] = 0;
        lq_min = 0;
    }

    ws.ensure_simd(lq_max, cat.use_comp);
    uint8_t* q_pack = ws.q_pack.data();
    for (int l = 0; l < n_active; ++l) {
        const uint8_t* ql = cat.enc_seqs[sq_active[l]].data();
        const int32_t lq = lq_v[l];
        for (int32_t j = 0; j < lq; ++j) {
            q_pack[static_cast<size_t>(j) * kMaxLanes + l] = ql[j];
        }
        for (int32_t j = lq; j < lq_max; ++j) {
            q_pack[static_cast<size_t>(j) * kMaxLanes + l] = 23;
        }
    }
    for (int l = n_active; l < kMaxLanes; ++l) {
        for (int32_t j = 0; j < lq_max; ++j) {
            q_pack[static_cast<size_t>(j) * kMaxLanes + l] = 23;
        }
    }

    int8_t* bq_pack = cat.use_comp ? ws.bq_pack.data() : nullptr;
    if (cat.use_comp) {
        for (int a = 0; a < 20; ++a) {
            int8_t* dst_a = bq_pack +
                static_cast<size_t>(a) * static_cast<size_t>(lq_max) * kMaxLanes;
            for (int l = 0; l < n_active; ++l) {
                const int32_t lq = lq_v[l];
                const int8_t* src_a = cat.biases[sq_active[l]].data() +
                    static_cast<size_t>(a) * static_cast<size_t>(lq);
                for (int32_t j = 0; j < lq; ++j) {
                    dst_a[static_cast<size_t>(j) * kMaxLanes + l] = src_a[j];
                }
                for (int32_t j = lq; j < lq_max; ++j) {
                    dst_a[static_cast<size_t>(j) * kMaxLanes + l] = 0;
                }
            }
            for (int l = n_active; l < kMaxLanes; ++l) {
                for (int32_t j = 0; j < lq_max; ++j) {
                    dst_a[static_cast<size_t>(j) * kMaxLanes + l] = 0;
                }
            }
        }
    }

    int16_t* H_vec = ws.H_vec16.data();
    int16_t* F_vec = ws.F_vec16.data();
    std::fill_n(H_vec, static_cast<size_t>(lq_max) * kMaxLanes, static_cast<int16_t>(0));
    std::fill_n(F_vec, static_cast<size_t>(lq_max) * kMaxLanes, kNegInf16);

    alignas(32) int16_t best16[kMaxLanes] = {0};
    alignas(32) int16_t ei16[kMaxLanes];
    alignas(32) int16_t ej16[kMaxLanes];
    for (int l = 0; l < kMaxLanes; ++l) {
        ei16[l] = -1;
        ej16[l] = -1;
    }

#if defined(EMBEDOME_HAS_NEON)
    run_neon_dp16(
        cat, p, bp_t, lp, lq_v, lq_min, lq_max,
        q_pack, bq_pack, H_vec, F_vec, best16, ei16, ej16, ctx
    );
#elif defined(EMBEDOME_HAS_X86_SSSE3_DISPATCH)
    run_ssse3_dp16(
        cat, p, bp_t, lp, lq_v, lq_max,
        q_pack, bq_pack, H_vec, F_vec, best16, ei16, ej16, ctx
    );
#endif
    if (ctx.cancelled()) return;

    for (int l = 0; l < n_active; ++l) {
        if (best16[l] >= kSatGate16) {
            const size_t sq = sq_active[l];
            best_out[l] = sw_forward_end_1(
                p, bp_t, lp,
                cat.enc_seqs[sq].data(),
                cat.use_comp ? cat.biases[sq].data() : nullptr,
                static_cast<int32_t>(cat.enc_seqs[sq].size()),
                cat.sub25, cat.zero_row.data(), cat.use_comp,
                ws, ctx, ei_out[l], ej_out[l]
            );
        } else {
            best_out[l] = best16[l];
            ei_out[l] = ei16[l];
            ej_out[l] = ej16[l];
        }
    }
}

struct PairJob {
    uint32_t sp;
    uint32_t sq;
    uint32_t lq;
    size_t out_idx;
};

struct QuerySpan {
    size_t start;
    size_t count;
};

void finish_pair_coverage(
    const HauserCatalog& cat,
    size_t sp,
    size_t sq,
    int32_t best,
    int32_t ei,
    int32_t ej,
    bool compute_coverage,
    bool gate_cov,
    double min_score,
    ThreadWorkspace& ws,
    CancelContext& ctx,
    double& score_out,
    double& cov_out
) {
    if (ctx.cancelled()) return;
    const double sc = static_cast<double>(best) / static_cast<double>(kScale);
    score_out = sc;
    if (!compute_coverage || best <= 0 || ei < 0 || ej < 0 ||
        (gate_cov && sc < min_score)) {
        cov_out = 0.0;
        return;
    }
    const int32_t lp = static_cast<int32_t>(cat.enc_seqs[sp].size());
    const int32_t lq = static_cast<int32_t>(cat.enc_seqs[sq].size());
    int32_t si = ei, sj = ej;
    sw_reverse_start_1(
        cat.enc_seqs[sp].data(),
        cat.use_comp ? cat.biases[sp].data() : nullptr,
        lp,
        cat.enc_seqs[sq].data(),
        cat.use_comp ? cat.biases[sq].data() : nullptr,
        lq,
        ei, ej,
        cat.sub25,
        cat.zero_row.data(),
        cat.use_comp,
        ws, ctx, si, sj
    );
    if (ctx.cancelled()) return;
    const double cp = static_cast<double>(ei - si + 1) / static_cast<double>(lp);
    const double cq = static_cast<double>(ej - sj + 1) / static_cast<double>(lq);
    cov_out = std::min(cp, cq);
}

void run_catalog_alignments(
    const HauserCatalog& cat,
    const int* ii_ptr,
    const int* jj_ptr,
    size_t m,
    double min_score,
    bool compute_coverage,
    int n_threads,
    double* out_score,
    double* out_cov
) {
    if (m == 0) return;
    const size_t n_seqs = cat.enc_seqs.size();
    for (size_t k = 0; k < m; ++k) {
        const int idx_i = ii_ptr[k];
        const int idx_j = jj_ptr[k];
        if (idx_i == NA_INTEGER || idx_j == NA_INTEGER ||
            idx_i < 1 || static_cast<size_t>(idx_i) > n_seqs ||
            idx_j < 1 || static_cast<size_t>(idx_j) > n_seqs) {
            cpp11::stop("Pair indices in `ii`/`jj` are out of bounds or NA.");
        }
    }

    const bool gate_cov = std::isfinite(min_score) && (min_score > 0.0);
    const int nw = std::max(1, n_threads);

    std::vector<PairJob> jobs;
    std::vector<QuerySpan> spans;

    for (size_t slice_lo = 0; slice_lo < m; slice_lo += kInterruptSlicePairs) {
        if (slice_lo > 0) {
            cpp11::check_user_interrupt();
        }
        const size_t slice_hi = std::min(m, slice_lo + kInterruptSlicePairs);
        const size_t slice_m = slice_hi - slice_lo;

        jobs.resize(slice_m);
        for (size_t idx = 0; idx < slice_m; ++idx) {
            const size_t k = slice_lo + idx;
            const size_t su = static_cast<size_t>(ii_ptr[k] - 1);
            const size_t sv = static_cast<size_t>(jj_ptr[k] - 1);
            const auto& seq_u = cat.enc_seqs[su];
            const auto& seq_v = cat.enc_seqs[sv];

            bool swap_uv = false;
            if (seq_u.size() < seq_v.size()) {
                swap_uv = true;
            } else if (seq_u.size() == seq_v.size() && su != sv) {
                swap_uv = std::memcmp(
                    seq_u.data(), seq_v.data(), seq_u.size()
                ) < 0;
            }
            const size_t sp = swap_uv ? sv : su;
            const size_t sq = swap_uv ? su : sv;
            jobs[idx] = PairJob{
                static_cast<uint32_t>(sp),
                static_cast<uint32_t>(sq),
                static_cast<uint32_t>(cat.enc_seqs[sq].size()),
                k
            };
        }

        std::sort(jobs.begin(), jobs.end(), [](const PairJob& a, const PairJob& b) {
            if (a.sp != b.sp) return a.sp < b.sp;
            if (a.lq != b.lq) return a.lq < b.lq;
            return a.sq < b.sq;
        });

        spans.clear();
        size_t pos = 0;
        while (pos < slice_m) {
            const uint32_t cur_sp = jobs[pos].sp;
            size_t end = pos + 1;
            while (end < slice_m && jobs[end].sp == cur_sp) ++end;
            for (size_t s = pos; s < end; s += 256) {
                spans.push_back(QuerySpan{s, std::min<size_t>(256, end - s)});
            }
            pos = end;
        }

        const size_t n_spans = spans.size();
        std::atomic<size_t> next_span{0};
        const int use_nw = std::min<int>(nw, static_cast<int>(n_spans));

        run_parallel_workers(use_nw, [&](CancelContext& ctx) {
            ThreadWorkspace ws;
            while (!ctx.cancelled()) {
                const size_t s_idx = next_span.fetch_add(1, std::memory_order_relaxed);
                if (s_idx >= n_spans) break;

                const QuerySpan spn = spans[s_idx];
                const size_t sp = jobs[spn.start].sp;
                size_t offset = 0;

                while (offset + 2 <= spn.count && !ctx.cancelled()) {
                    const int n_act = static_cast<int>(
                        std::min<size_t>(kMaxLanes, spn.count - offset)
                    );
                    size_t sq_arr[kMaxLanes];
                    for (int l = 0; l < n_act; ++l) {
                        sq_arr[l] = jobs[spn.start + offset + l].sq;
                    }
                    int32_t best_v[kMaxLanes];
                    int32_t ei_v[kMaxLanes];
                    int32_t ej_v[kMaxLanes];
                    sw_forward_end_batch16(
                        cat, sp, sq_arr, n_act, ws, ctx, best_v, ei_v, ej_v
                    );
                    for (int l = 0; l < n_act && !ctx.cancelled(); ++l) {
                        const size_t out_k = jobs[spn.start + offset + l].out_idx;
                        finish_pair_coverage(
                            cat, sp, sq_arr[l], best_v[l], ei_v[l], ej_v[l],
                            compute_coverage, gate_cov, min_score, ws, ctx,
                            out_score[out_k], out_cov[out_k]
                        );
                    }
                    offset += static_cast<size_t>(n_act);
                }

                if (offset < spn.count && !ctx.cancelled()) {
                    const size_t sq = jobs[spn.start + offset].sq;
                    const size_t out_k = jobs[spn.start + offset].out_idx;
                    int32_t ei = -1, ej = -1;
                    const int32_t best = sw_forward_end_1(
                        cat.enc_seqs[sp].data(),
                        cat.use_comp ? cat.biases[sp].data() : nullptr,
                        static_cast<int32_t>(cat.enc_seqs[sp].size()),
                        cat.enc_seqs[sq].data(),
                        cat.use_comp ? cat.biases[sq].data() : nullptr,
                        static_cast<int32_t>(cat.enc_seqs[sq].size()),
                        cat.sub25, cat.zero_row.data(), cat.use_comp,
                        ws, ctx, ei, ej
                    );
                    finish_pair_coverage(
                        cat, sp, sq, best, ei, ej,
                        compute_coverage, gate_cov, min_score, ws, ctx,
                        out_score[out_k], out_cov[out_k]
                    );
                }
            }
        });
    }
}

void extract_validated_strings(
    cpp11::strings seqs,
    std::vector<const char*>& ptrs,
    std::vector<int32_t>& lens
) {
    const R_xlen_t n = seqs.size();
    ptrs.resize(static_cast<size_t>(n));
    lens.resize(static_cast<size_t>(n));
    for (R_xlen_t u = 0; u < n; ++u) {
        SEXP s_sexp = seqs[u];
        if (s_sexp == NA_STRING) {
            cpp11::stop("`seqs` must not contain NA.");
        }
        const char* raw_str = CHAR(s_sexp);
        const size_t len = std::strlen(raw_str);
        if (len == 0 || len > static_cast<size_t>(kMaxProteinLen)) {
            cpp11::stop("Each sequence in `seqs` must have length in [1, 1e7].");
        }
        ptrs[static_cast<size_t>(u)] = raw_str;
        lens[static_cast<size_t>(u)] = static_cast<int32_t>(len);
    }
}

} // namespace

[[cpp11::register]]
std::string cpp_simd_backend() {
    return std::string(active_simd_backend());
}

[[cpp11::register]]
SEXP cpp_make_hauser_catalog(cpp11::strings seqs, bool use_comp, int n_threads) {
    if (n_threads == NA_INTEGER || n_threads < 1) {
        cpp11::stop("`n_threads` must be a positive integer.");
    }
    std::vector<const char*> ptrs;
    std::vector<int32_t> lens;
    extract_validated_strings(seqs, ptrs, lens);
    cpp11::external_pointer<HauserCatalog> xp(
        new HauserCatalog(ptrs, lens, use_comp, n_threads)
    );
    return xp;
}

[[cpp11::register]]
cpp11::writable::list cpp_sw_hauser_catalog(
    SEXP catalog_xp,
    cpp11::integers ii,
    cpp11::integers jj,
    double min_score,
    bool compute_coverage,
    int n_threads
) {
    cpp11::external_pointer<HauserCatalog> xp(catalog_xp);
    if (xp.get() == nullptr) {
        cpp11::stop("Invalid or expired HauserCatalog pointer.");
    }
    if (n_threads == NA_INTEGER || n_threads < 1) {
        cpp11::stop("`n_threads` must be a positive integer.");
    }
    const R_xlen_t m = ii.size();
    if (jj.size() != m) {
        cpp11::stop("`ii` and `jj` must have equal length.");
    }
    if (std::isnan(min_score)) {
        cpp11::stop("`min_score` must not be NA or NaN.");
    }

    cpp11::writable::doubles out_score(m);
    cpp11::writable::doubles out_cov(m);
    if (m > 0) {
        run_catalog_alignments(
            *xp, INTEGER(ii), INTEGER(jj), static_cast<size_t>(m),
            min_score, compute_coverage, n_threads,
            REAL(out_score), REAL(out_cov)
        );
    }
    cpp11::writable::list res(2);
    res[0] = out_score;
    res[1] = out_cov;
    res.names() = {"score", "coverage"};
    return res;
}
