
# Proposed Hardware Optimizations for the Bitstring Implementation

### Context

Nemo's `bitstring` class (bitstring.h) and the `TTQuanti_diallelic_bitstring` quantitative trait hierarchy (ttquanti_bitstring.h/.cc) use bit-level encoding for di-allelic loci, achieving 64x memory compression vs the continuous `double` model. However, the current implementation does not exploit the hardware-level operations that this encoding makes possible. Below are concrete optimization proposals ordered from simplest to most complex, with expected impact and implementation details.

A key precedent already exists in the codebase: the **deleterious mutations** trait (`ttdeletmutations_bitstring.cc`) uses bulk bitwise operations for fitness computation:

```cpp
// XOR detects heterozygous loci
(*_htz) = *sequence[0] ^ *sequence[1];
_nb_htz_mutations = _htz->count();

// AND detects homozygous derived loci
(*_hmz) = *sequence[0] & *sequence[1];
_nb_hmz_mutations = _hmz->count();

// Fitness from counts alone (no per-locus loop):
// viability_multi: W = (1-s)^hmz * (1-hs)^htz
// viability_epist: W = 1 - s*(hmz + h*htz)
```

The quantitative trait bitstring classes should adopt the same pattern where applicable.

---

### Optimization 1: Hardware POPCNT in `bitstring::local_popcountl`

**Complexity**: Trivial (one-line change)
**Impact**: Moderate — speeds up every call to `count()` across all bitstring users
**Applicability**: Universal (deleterious mutations, BDMI, quantitative traits)

**Current code** (bitstring.h, line 237):
```cpp
unsigned int local_popcountl (_ul wd) {
    unsigned char* c = (unsigned char*)&wd;
    unsigned short cnt = 0;
    for(unsigned int i = 0; i < sizeof(_ul); i++)
        cnt += _bit_count[ (unsigned int)c[i] ];
    return (unsigned int) cnt;
}
```

This iterates 8 bytes, performing 8 table lookups per 64-bit word.

**Proposed replacement**:
```cpp
unsigned int local_popcountl (_ul wd) {
    return (unsigned int) __builtin_popcountl(wd);
}
```

`__builtin_popcountl` compiles to a single `POPCNT` instruction on x86-64 (available since Intel Nehalem/2008, AMD Barcelona/2007) when compiled with `-mpopcnt` or `-march=native`. This is a single-cycle instruction vs ~16 cycles for the lookup table approach.

**Fallback for portability**:
```cpp
#ifdef __POPCNT__
unsigned int local_popcountl (_ul wd) {
    return (unsigned int) __builtin_popcountl(wd);
}
#else
unsigned int local_popcountl (_ul wd) {
    // existing lookup table implementation
    unsigned char* c = (unsigned char*)&wd;
    unsigned short cnt = 0;
    for(unsigned int i = 0; i < sizeof(_ul); i++)
        cnt += _bit_count[ (unsigned int)c[i] ];
    return (unsigned int) cnt;
}
#endif
```

The `__POPCNT__` macro is defined by GCC/Clang when `-mpopcnt` or a suitable `-march=` flag is used.

**Side benefit**: The static `_bit_count[256]` table can be removed when using the hardware path, eliminating 256 bytes of static data and one source of potential cache pollution.

---

### Optimization 2: Partial-range popcount in `bitstring`

**Complexity**: Low (new method, ~20 lines)
**Impact**: Enables Optimizations 3-5 below
**Applicability**: All bitstring users needing range-based counting

**Proposed new method** in `bitstring`:
```cpp
/**Count set bits in the range [from, to). */
unsigned int count (size_t from, size_t to) const
{
    assert(from < to && to <= _size);

    unsigned int cnt = 0;
    size_t start_w = from / BITS_PER_WORD;
    size_t end_w   = to   / BITS_PER_WORD;
    size_t start_l = from % BITS_PER_WORD;
    size_t end_l   = to   % BITS_PER_WORD;

    if (start_w == end_w) {
        _ul mask = (MASK << start_l) & (MASK >> (BITS_PER_WORD - end_l));
        return local_popcountl(_data[start_w] & mask);
    }

    // first partial word
    cnt += local_popcountl(_data[start_w] & (MASK << start_l));

    // full words in between
    for (size_t i = start_w + 1; i < end_w; ++i)
        cnt += local_popcountl(_data[i]);

    // last partial word
    if (end_l > 0)
        cnt += local_popcountl(_data[end_w] & (MASK >> (BITS_PER_WORD - end_l)));

    return cnt;
}
```

This mirrors the structure of the existing `copy(b, from, to)` method but counts instead of copying. With hardware POPCNT (Optimization 1), each word costs a single instruction.

---

### Optimization 3: Bulk additive genotype for equal-effect loci (no dominance)

**Complexity**: Moderate
**Impact**: High — transforms O(L) per-bit loop into O(L/64) popcount calls
**Applicability**: Di-allelic loci with uniform allelic effects, the most common case

**The opportunity**: When `quanti_allele_value` is a scalar (not a matrix), all loci share the same allelic values `val_0` and `val_1`. The current code (ttquanti_bitstring.cc, line 234) loops per-locus:

```cpp
for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );  // bit extract + lookup
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );  // bit extract + lookup
}
```

Each iteration performs: 2 bit extractions (division + shift + AND), 2 array lookups, 2 floating-point additions. For L=10,000 loci: 20,000 bit extractions + 20,000 lookups + 20,000 additions = ~60,000 operations.

**The mathematical reduction**: When `val_0` and `val_1` are constant across loci:

```
genotype = sum_j [ val(seq0[j]) + val(seq1[j]) ]
         = L*val_0 + count(seq0, from, to)*(val_1 - val_0)
           + L*val_0 + count(seq1, from, to)*(val_1 - val_0)
         = 2*L*val_0 + (count(seq0, from, to) + count(seq1, from, to)) * (val_1 - val_0)
```

For the symmetrical model (`val_0 = +a`, `val_1 = -a`), this further simplifies to:

```
genotype = 2*L*a + (n0 + n1)*(-2a)   where n0, n1 = popcount of each chromosome
         = 2*a*(L - n0 - n1)
```

**Proposed implementation**:

1. At initialization time in `TProtoQuanti`, detect the equal-effect case:
```cpp
bool _equal_effects;         // flag: all loci have same (val_0, val_1)
double _equal_val_0, _equal_val_1;  // the shared values
double _equal_val_diff;      // val_1 - val_0, precomputed
```

Set these in `set_diallele_values()` after populating `_allele_value`:
```cpp
_equal_effects = true;
_equal_val_0 = _allele_value.get(0, 0);
_equal_val_1 = _allele_value.get(0, 1);
for (unsigned int i = 1; i < _num_locus; ++i) {
    if (_allele_value.get(i, 0) != _equal_val_0 ||
        _allele_value.get(i, 1) != _equal_val_1) {
        _equal_effects = false;
        break;
    }
}
_equal_val_diff = _equal_val_1 - _equal_val_0;
```

2. Add fast path in `TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype`:
```cpp
double TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype (const unsigned int trait) const
{
    unsigned int L = _myProto->get_num_locus(trait);
    unsigned int pos = _myProto->get_locus_seq_pos(0, trait);

    if (_myProto->has_equal_effects()) {
        unsigned int n0 = _sequence[0].count(pos, pos + L);
        unsigned int n1 = _sequence[1].count(pos, pos + L);
        return 2.0 * L * _myProto->get_equal_val_0()
             + (n0 + n1) * _myProto->get_equal_val_diff();
    }

    // existing per-locus fallback
    double genotype = 0;
    for(unsigned int j = 0; j < L; ++j, ++pos) {
        genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );
        genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
    }
    return genotype;
}
```

**Performance estimate** for L=10,000 loci:
- Current: ~60,000 operations (bit extract + lookup + add per locus per chromosome)
- Proposed: ~313 popcount operations (10,000/64 words × 2 chromosomes) + 4 floating-point ops
- Speedup: ~50-100x for the genotype computation inner loop
- With hardware POPCNT: each popcount is 1 cycle, so ~313 cycles vs ~60,000+ cycles

This is the single highest-impact optimization because genotype computation is called N_individuals × N_traits times per generation, and the equal-effect scenario is the default case (scalar `quanti_allele_value`).

---

### Optimization 4: Bulk genotype with dominance for equal-effect loci

**Complexity**: Moderate
**Impact**: High for models with dominance
**Applicability**: Equal-effect loci with uniform dominance coefficient

**The opportunity**: When both allelic effects AND dominance coefficient `k` are constant across loci, genotype computation can use bulk classification of loci into three categories:

- **Homozygous ancestral** (bit=0 on both chromosomes): genotype contribution = `2*val_0`
- **Heterozygous** (bits differ): genotype contribution = `val_0 + val_1 + k*|val_1 - val_0|`
- **Homozygous derived** (bit=1 on both): genotype contribution = `2*val_1`

Following the deleterious mutations pattern:

```cpp
double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_bulk (const unsigned int trait) const
{
    unsigned int L   = _myProto->get_num_locus(trait);
    unsigned int pos = _myProto->get_locus_seq_pos(0, trait);

    // Temporary bitstrings for classification (could be cached per-individual)
    bitstring htz(_sequence[0]);       // copy chrom 0 range
    htz ^= _sequence[1];              // XOR: heterozygous loci have bit=1
    unsigned int n_htz  = htz.count(pos, pos + L);

    bitstring hmz1(_sequence[0]);
    hmz1 &= _sequence[1];             // AND: homozygous derived loci have bit=1
    unsigned int n_hmz1 = hmz1.count(pos, pos + L);

    unsigned int n_hmz0 = L - n_htz - n_hmz1;  // remainder are homozygous ancestral

    double val_0 = _myProto->get_equal_val_0();
    double val_1 = _myProto->get_equal_val_1();
    double k     = _myProto->get_dominance(0, trait);  // uniform k

    return n_hmz0 * 2.0 * val_0
         + n_htz  * (val_0 + val_1 + k * fabs(val_1 - val_0))
         + n_hmz1 * 2.0 * val_1;
}
```

**Note on temporary bitstrings**: The XOR and AND operations create modified copies. To avoid per-call allocation, the `_htz` / `_hmz` helper bitstrings could be added to `TTQuanti_diallelic_bitstring` as persistent members (as already done in `TTDeletMutations_bitstring`). Since their content changes with every mutation/recombination event, they would be recomputed in `set_value()` rather than on every genotype call.

**Optimization variant for per-locus dominance with constant effects**: Even when `k` varies per locus, if allelic effects are equal, the hmz0 and hmz1 contributions can still use bulk counting. Only heterozygous loci need per-locus processing, and heterozygous loci are often a small fraction of total loci:

```cpp
// Bulk part (homozygous loci)
double genotype = n_hmz0 * 2.0 * val_0 + n_hmz1 * 2.0 * val_1;

// Per-locus part (only heterozygous loci — iterate over set bits in htz)
for (size_t w = pos/BITS_PER_WORD; w <= (pos+L-1)/BITS_PER_WORD; ++w) {
    _ul word = *htz.getword_atIdx(w);  // only heterozygous bits
    while (word) {
        unsigned int bit = __builtin_ctzl(word);   // find lowest set bit
        unsigned int locus = w * BITS_PER_WORD + bit;
        double k = _myProto->get_dominance(locus, trait);
        genotype += val_0 + val_1 + k * fabs(val_1 - val_0);
        word &= word - 1;  // clear lowest set bit
    }
}
```

This approach iterates only over heterozygous loci — if 20% of loci are heterozygous, it processes 80% fewer loci than the current implementation.

---

### Optimization 5: Word-level processing for per-locus effects (no dominance)

**Complexity**: Moderate
**Impact**: Moderate — reduces bit extraction overhead by 64x
**Applicability**: Di-allelic loci with locus-specific effects (when Optimization 3 does not apply)

When allelic effects differ per locus (matrix `quanti_allele_value`), the per-locus values must still be looked up individually. However, the current implementation extracts each bit individually with a division and a shift. A word-level approach can process 64 loci at a time using `__builtin_ctzl` (count trailing zeros) to iterate only over set bits:

```cpp
double get_additive_genotype_wordlevel (const unsigned int trait) const
{
    unsigned int L   = _myProto->get_num_locus(trait);
    unsigned int pos = _myProto->get_locus_seq_pos(0, trait);
    double genotype  = 0;

    // Start with all-zero contribution (val_0 for every locus on every chromosome)
    for (unsigned int j = 0; j < L; ++j)
        genotype += _myProto->get_seq_diallele_value(pos + j, 0);
    genotype *= 2.0;  // both chromosomes start as "all ancestral"

    // Now add the difference (val_1 - val_0) for every set bit
    double* diff = _myProto->get_diallele_diff_values();  // precomputed val_1[pos] - val_0[pos]

    // Chromosome 0
    size_t start_w = pos / BITS_PER_WORD;
    size_t end_w   = (pos + L - 1) / BITS_PER_WORD;
    for (size_t w = start_w; w <= end_w; ++w) {
        _ul word = *_sequence[0].getword_atIdx(w);
        // mask out bits outside [pos, pos+L)
        // ... (boundary masking as in bitstring::copy)
        while (word) {
            unsigned int bit = __builtin_ctzl(word);
            genotype += diff[w * BITS_PER_WORD + bit];
            word &= word - 1;
        }
    }

    // Chromosome 1 (same pattern)
    for (size_t w = start_w; w <= end_w; ++w) {
        _ul word = *_sequence[1].getword_atIdx(w);
        while (word) {
            unsigned int bit = __builtin_ctzl(word);
            genotype += diff[w * BITS_PER_WORD + bit];
            word &= word - 1;
        }
    }

    return genotype;
}
```

This is most beneficial when derived alleles are sparse (few bits set). For 10,000 loci with 30% derived allele frequency, the set-bit iteration processes ~3,000 additions instead of 20,000 lookups + additions. When derived alleles are very frequent (>50%), the complement can be used instead.

**Required infrastructure**: A precomputed `_diallele_diff_values[pos]` array = `val_1[pos] - val_0[pos]` stored in `TProtoQuanti`.

---

### Optimization 6: Aligned memory allocation for SIMD

**Complexity**: Low
**Impact**: Enables future SIMD paths; marginal improvement for current scalar code
**Applicability**: All bitstring operations
**Practical priority**: Low — the real wins come from Optimizations 1-4; this is future-proofing

**Current allocation** (bitstring.h, line 126):
```cpp
_data = new _ul [_words];
```

`new` provides at most `alignof(max_align_t)` alignment (typically 16 bytes on most platforms), which is insufficient for AVX2 (32 bytes) or AVX-512 (64 bytes).

#### Portability considerations

A hardcoded alignment value (e.g., `#define BITSTRING_ALIGNMENT 64`) is machine-specific. The optimal alignment depends on the platform's SIMD instruction set and cache line size:

| Platform | Cache line | SIMD alignment |
|---|---|---|
| x86-64 (SSE) | 64 bytes | 16 bytes |
| x86-64 (AVX/AVX2) | 64 bytes | 32 bytes |
| x86-64 (AVX-512) | 64 bytes | 64 bytes |
| ARM (NEON) | 64 bytes (usually) | 16 bytes |
| ARM (SVE) | 64 bytes (usually) | vector-length dependent |
| POWER | 128 bytes | 16 bytes |

**Portable alignment detection** via architecture-specific preprocessor macros:

```cpp
#ifndef BITSTRING_ALIGNMENT
  #if defined(__AVX512F__)
    #define BITSTRING_ALIGNMENT 64
  #elif defined(__AVX__) || defined(__AVX2__)
    #define BITSTRING_ALIGNMENT 32
  #else
    #define BITSTRING_ALIGNMENT alignof(std::max_align_t)  // typically 16
  #endif
#endif
```

The `#ifndef` guard allows user override via compile flag (e.g., `-DBITSTRING_ALIGNMENT=64`). The `__AVX512F__`, `__AVX__`, and `__AVX2__` macros are defined by GCC, Clang, and ICC when the corresponding instruction sets are enabled (e.g., via `-march=native` or `-mavx2`). When no SIMD extensions are detected, `alignof(std::max_align_t)` provides the platform's maximum fundamental alignment, which is always safe.

**Portable allocation function**: The allocation API also varies across C++ standards and platforms:

```cpp
#include <cstdlib>
#include <cstddef>

namespace bitstring_alloc {

inline void* aligned_malloc(size_t alignment, size_t size) {
#if __cplusplus >= 201703L
    // C++17: std::aligned_alloc requires size to be a multiple of alignment
    size_t aligned_size = ((size + alignment - 1) / alignment) * alignment;
    return std::aligned_alloc(alignment, aligned_size);
#elif defined(_POSIX_VERSION)
    // POSIX (Linux, macOS)
    void* ptr = nullptr;
    posix_memalign(&ptr, alignment, size);
    return ptr;
#elif defined(_MSC_VER)
    // Windows
    return _aligned_malloc(size, alignment);
#else
    // Fallback: standard allocation (no extra alignment guarantee)
    return std::malloc(size);
#endif
}

inline void aligned_free(void* ptr) {
#if defined(_MSC_VER) && __cplusplus < 201703L
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}

} // namespace bitstring_alloc
```

Usage in `bitstring`:
```cpp
// Constructor:
_data = (_ul*) bitstring_alloc::aligned_malloc(BITSTRING_ALIGNMENT, _words * sizeof(_ul));

// Destructor:
if(_data != NULL) bitstring_alloc::aligned_free(_data);
```

**Important**: All allocation/deallocation sites must be updated consistently: constructors, `reset(size_t)`, `operator=`, and the destructor. The `delete[]` calls must become `aligned_free()`.

#### Practical recommendation

In practice, this optimization has **the lowest priority** among the seven proposed. The reasons:

1. `new unsigned long[N]` already guarantees 8-byte alignment, which is sufficient for scalar `__builtin_popcountl` (Optimization 1).
2. glibc's `malloc` (underlying `new[]` on Linux) returns 16-byte aligned memory in practice, sufficient for SSE and ARM NEON.
3. Modern x86 CPUs handle misaligned AVX loads with no penalty when the data doesn't straddle a cache line boundary.
4. GCC/Clang with `-march=native -O3` auto-vectorize the `count()` loop and insert alignment-handling preambles automatically when needed.
5. Explicit alignment only becomes strictly necessary for hand-written SIMD intrinsics (Optimization 7), which is the lowest priority item.

**Therefore**: implement Optimizations 1-4 first (which work with the existing `new[]` allocation), measure performance, and only add aligned allocation if profiling shows that alignment-related stalls are a bottleneck — or if hand-written SIMD intrinsics (Optimization 7) are pursued.

---

### Optimization 7: SIMD popcount (AVX2 / AVX-512)

**Complexity**: High
**Impact**: High for very large locus counts (L > 10,000)
**Applicability**: `count()`, `count(from, to)`, and derived operations

For bitstrings spanning many words, SIMD instructions can process multiple words simultaneously. The Harley-Seal algorithm achieves near-theoretical throughput:

**AVX2 (256-bit)**: Processes 4 × 64-bit words per iteration using `vpshufb` (byte-level parallel lookup) + `vpsadbw` (sum of absolute byte differences for horizontal accumulation). Achieves ~1 cycle per 64 bits.

**AVX-512 VPOPCNT** (Ice Lake+): Direct `_mm512_popcnt_epi64` processes 8 × 64-bit words in a single instruction.

A practical approach is to use the compiler-provided vectorization:

```cpp
// With -mavx2 -mpopcnt, GCC/Clang will auto-vectorize this loop:
unsigned int count () const {
    unsigned int cnt = 0;
    for(size_t i = 0; i < _words; i++)
        cnt += __builtin_popcountl(_data[i]);
    return cnt;
}
```

With aligned memory (Optimization 6) and `-march=native`, modern compilers will often auto-vectorize this loop. For guaranteed SIMD, intrinsics can be used explicitly but at significant code complexity cost.

**Recommendation**: Apply Optimization 1 (hardware POPCNT) first and compile with `-march=native -O3`. Test whether the compiler auto-vectorizes the `count()` loop (inspect assembly with `-S` or use `perf`). Aligned allocation (Optimization 6) may help auto-vectorization but is often unnecessary since glibc's `malloc` already provides 16-byte alignment and the compiler inserts alignment-handling preambles. Only write explicit SIMD intrinsics if auto-vectorization does not achieve satisfactory throughput and profiling confirms that popcount is the bottleneck.

---

### Summary and Prioritization

| # | Optimization | Complexity | Impact | Prerequisite | Portability |
|---|---|---|---|---|---|
| 1 | Hardware POPCNT | Trivial | Moderate | None | Excellent (`__builtin_popcountl` on GCC/Clang/ICC; all major architectures) |
| 2 | Range popcount `count(from, to)` | Low | Enables 3-5 | Optimization 1 | Excellent (pure C++) |
| 3 | Bulk additive genotype (equal effects) | Moderate | **Very high** | Optimizations 1-2 | Excellent (pure C++) |
| 4 | Bulk dominance genotype (equal effects + k) | Moderate | High | Optimizations 1-2 | Excellent (pure C++) |
| 5 | Word-level per-locus effects | Moderate | Moderate | None | Good (`__builtin_ctzl` on GCC/Clang/ICC) |
| 6 | Aligned memory allocation | Low | Low (future-proofing) | None | Requires platform-specific allocation wrappers |
| 7 | SIMD popcount | High | High (large L) | Optimization 1 | Poor (architecture-specific intrinsics or relies on compiler auto-vectorization) |

**Recommended implementation order**: 1 → 2 → 3 → 4 → 5 → (6 → 7 only if profiling warrants)

Optimizations 1-4 together would transform the genotype computation for the most common use case (equal-effect di-allelic loci, with or without dominance) from O(L) per-bit operations to O(L/64) bulk word operations — a ~50-100x speedup on the inner loop. These four optimizations are fully portable across platforms using standard compiler builtins and pure C++, requiring no platform-specific allocation or SIMD intrinsics. Since genotype computation is performed N_individuals × N_traits times per generation, this directly reduces the most frequent computational bottleneck in quantitative trait simulations with bitstring encoding.

Optimizations 6 and 7 (aligned allocation and explicit SIMD) should only be pursued after measuring performance with Optimizations 1-4 in place. In most scenarios, the compiler's auto-vectorization with `-march=native -O3` will handle SIMD transparently, making hand-written intrinsics and explicit alignment unnecessary.
