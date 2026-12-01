// Random numbers (spec section 11): EnsGen's own generator and samplers, because standard-library
// distributions give different results on GCC, Clang and MSVC.
#pragma once

#include <cmath>
#include <cstdint>
#include <vector>

namespace ensgen {

// SplitMix64: used to seed xoshiro256** and to derive a run's seed from (rng.seed, slot, attempt).
inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

class Rng {
public:
    explicit Rng(uint64_t seed = 1) { reseed(seed); }

    // Seed of one run's stream: depends only on the master seed, the slot and the attempt number.
    static uint64_t run_seed(int64_t master, int64_t slot, int64_t attempt) {
        uint64_t x = static_cast<uint64_t>(master);
        uint64_t a = splitmix64(x);
        x = a ^ static_cast<uint64_t>(slot);
        uint64_t b = splitmix64(x);
        x = b ^ static_cast<uint64_t>(attempt);
        return splitmix64(x);
    }

    void reseed(uint64_t seed) {
        uint64_t x = seed;
        for (auto& w : s_) w = splitmix64(x);
        has_spare_ = false;
    }

    // xoshiro256** (Blackman and Vigna).
    uint64_t next() {
        const uint64_t result = rotl(s_[1] * 5, 7) * 9;
        const uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }

    // Uniform in [0, 1), 53 random bits.
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
    double uniform(double lo, double hi) { return lo + (hi - lo) * uniform(); }
    // Log-uniform in [lo, hi], lo > 0.
    double log_uniform(double lo, double hi) { return lo == hi ? lo : std::exp(uniform(std::log(lo), std::log(hi))); }
    bool chance(double p) { return uniform() < p; }

    // Uniform integer in [0, n), n > 0, without modulo bias: values below 2^64 mod n are rejected, so the
    // accepted range is a whole number of copies of [0, n).
    uint64_t below(uint64_t n) {
        const uint64_t threshold = (0 - n) % n;
        for (;;) {
            uint64_t x = next();
            if (x >= threshold) return x % n;
        }
    }
    int index(size_t n) { return static_cast<int>(below(static_cast<uint64_t>(n))); }

    // Standard normal, Marsaglia polar method.
    double normal() {
        if (has_spare_) {
            has_spare_ = false;
            return spare_;
        }
        double u, v, s;
        do {
            u = 2 * uniform() - 1;
            v = 2 * uniform() - 1;
            s = u * u + v * v;
        } while (s >= 1 || s == 0);
        double f = std::sqrt(-2 * std::log(s) / s);
        spare_ = v * f;
        has_spare_ = true;
        return u * f;
    }

    // Index drawn with probability proportional to weights (non-negative, not all zero); -1 if all are zero.
    int weighted(const std::vector<double>& w) {
        double total = 0;
        for (double x : w) total += x;
        if (!(total > 0)) return -1;
        double r = uniform() * total;
        for (size_t i = 0; i < w.size(); ++i) {
            if (r < w[i]) return static_cast<int>(i);
            r -= w[i];
        }
        for (size_t i = w.size(); i-- > 0;)
            if (w[i] > 0) return static_cast<int>(i);
        return -1;
    }

private:
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t s_[4];
    bool has_spare_ = false;
    double spare_ = 0;
};

}  // namespace ensgen
