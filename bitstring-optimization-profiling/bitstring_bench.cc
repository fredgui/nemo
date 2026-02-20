/**
 * bitstring_bench.cc
 * Micro-benchmark for bitstring::count() — hardware POPCNT vs. byte-table lookup.
 *
 * Build (from this directory):
 *   Baseline (lookup table):
 *     g++ -std=c++11 -O3 -I../src -o bench_baseline bitstring_bench.cc ../src/bitstring.cc
 *
 *   Hardware POPCNT:
 *     g++ -std=c++11 -O3 -mpopcnt -I../src -o bench_popcnt bitstring_bench.cc ../src/bitstring.cc
 *
 * Run both and compare: counts must be identical, timing should differ.
 */

#include <chrono>
#include <iostream>
#include <iomanip>
#include <cstring>
#include "bitstring.h"

// Fill every word with pseudo-random data (LCG), then mask the last partial word
// so that count() reflects exactly _size bits (matching what Nemo guarantees at init).
static void fill_random(bitstring& bs, unsigned long seed = 0xDEADBEEFCAFEUL)
{
    unsigned long x = seed;
    const size_t nw = bs.nb_words();
    for (size_t i = 0; i < nw; i++) {
        x = x * 6364136223846793005UL + 1442695040888963407UL;
        *bs.getword_atIdx(i) = x;
    }
    // Zero out the extra bits in the last word beyond _size
    size_t tail = bs.size() % 64;
    if (tail > 0) {
        unsigned long mask = (1UL << tail) - 1UL;
        *bs.getword_atIdx(nw - 1) &= mask;
    }
}

// Returns elapsed nanoseconds for `reps` calls to count().
// Uses `volatile` accumulator so the compiler cannot eliminate the calls.
static double bench_count(bitstring& bs, int reps)
{
    volatile unsigned long sink = 0;

    // Warmup — let branch predictor and cache settle
    for (int i = 0; i < 200; i++)
        sink += bs.count();

    auto t0 = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < reps; i++)
        sink += bs.count();
    auto t1 = std::chrono::high_resolution_clock::now();

    (void)sink;
    return std::chrono::duration<double, std::nano>(t1 - t0).count();
}

int main()
{
    std::cout << "=== bitstring::count() micro-benchmark ===\n\n";

#ifdef __POPCNT__
    std::cout << "Implementation : hardware __builtin_popcountl  (POPCNT instruction)\n\n";
#else
    std::cout << "Implementation : byte lookup-table  (8 lookups per 64-bit word)\n\n";
#endif

    std::cout << std::left
              << std::setw(10) << "bits"
              << std::setw(8)  << "words"
              << std::setw(10) << "count"
              << std::setw(10) << "reps"
              << std::setw(14) << "total(ms)"
              << std::setw(14) << "ns/call"
              << std::setw(12) << "ns/word"
              << "\n"
              << std::string(78, '-') << "\n";

    // Representative sizes: 64 bits (1 word) up to ~640k bits (10000 words)
    const size_t SIZES[]          = {  64,   640,  6400,  64000, 640000 };
    const int    REPS_PER_SIZE[]  = { 8000000, 4000000, 1000000, 100000, 10000 };

    for (int s = 0; s < 5; s++) {
        size_t bits = SIZES[s];
        int    reps = REPS_PER_SIZE[s];

        bitstring bs(bits);
        fill_random(bs);

        unsigned int cnt = bs.count();
        double ns        = bench_count(bs, reps);

        std::cout << std::left
                  << std::setw(10) << bits
                  << std::setw(8)  << bs.nb_words()
                  << std::setw(10) << cnt
                  << std::setw(10) << reps
                  << std::setw(14) << std::fixed << std::setprecision(2) << ns / 1e6
                  << std::setw(14) << std::setprecision(2) << ns / reps
                  << std::setw(12) << std::setprecision(3) << ns / reps / (double)bs.nb_words()
                  << "\n";
    }

    std::cout << "\n";
    return 0;
}
