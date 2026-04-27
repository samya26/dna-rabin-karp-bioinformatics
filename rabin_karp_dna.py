"""
DNA Sequence Matching using Rabin-Karp Rolling Hash Algorithm
=============================================================
SRM Institute of Science and Technology
Dept. of Computer Science & Engineering
Authors: Samya Chadha | Pratham Akhare
Faculty Guide: Dr. Prabhu Chakkaravarthy
"""

# DNA alphabet encoding: A=1, T=2, G=3, C=4
DNA_ENCODE = {'A': 1, 'T': 2, 'G': 3, 'C': 4}
D = 4       # Alphabet size (4 bases)
Q = 101     # Prime modulus (reduces spurious hits)


def rabin_karp_dna(text: str, pattern: str, d: int = D, q: int = Q) -> dict:
    """
    Rabin-Karp single-pattern search on a DNA string.

    Parameters
    ----------
    text    : genome / DNA text  (characters in {A,T,G,C})
    pattern : mutation / motif to search for
    d       : alphabet size (default 4 for DNA)
    q       : prime modulus  (default 101)

    Returns
    -------
    dict with keys:
        matches       – list of 0-based start positions (true matches)
        spurious_hits – positions where hash matched but chars did not
        comparisons   – total character comparisons performed
        hash_checks   – total hash comparisons performed
    """
    n, m = len(text), len(pattern)
    if m > n:
        return {"matches": [], "spurious_hits": [], "comparisons": 0, "hash_checks": 0}

    # Precompute h = d^(m-1) mod q  (high-order coefficient)
    h = pow(d, m - 1, q)

    # Compute initial hashes for pattern and first window
    p_hash = 0
    t_hash = 0
    for i in range(m):
        p_hash = (d * p_hash + DNA_ENCODE[pattern[i]]) % q
        t_hash = (d * t_hash + DNA_ENCODE[text[i]]) % q

    matches = []
    spurious_hits = []
    comparisons = 0
    hash_checks = 0

    for s in range(n - m + 1):
        hash_checks += 1
        if p_hash == t_hash:                        # Hash match → verify
            comparisons += m
            if text[s:s + m] == pattern:
                matches.append(s)
            else:
                spurious_hits.append(s)             # False positive

        # Rolling hash: remove leftmost, add next char
        if s < n - m:
            t_hash = (d * (t_hash - DNA_ENCODE[text[s]] * h) + DNA_ENCODE[text[s + m]]) % q
            if t_hash < 0:
                t_hash += q

    return {
        "matches": matches,
        "spurious_hits": spurious_hits,
        "comparisons": comparisons,
        "hash_checks": hash_checks,
    }


def rabin_karp_multi(text: str, patterns: list[str], d: int = D, q: int = Q) -> dict:
    """
    Multi-pattern Rabin-Karp: search for several mutations in one pass
    (all patterns must have the same length for a single-pass scan).

    For mixed lengths, runs separate passes per unique length group.
    """
    from collections import defaultdict

    # Group patterns by length
    by_length = defaultdict(list)
    for p in patterns:
        by_length[len(p)].append(p)

    all_results = {}
    for m, group in by_length.items():
        pattern_hashes = {}
        for pat in group:
            ph = 0
            for ch in pat:
                ph = (d * ph + DNA_ENCODE[ch]) % q
            pattern_hashes[ph] = pat          # hash → pattern (collision-safe via verify)

        h = pow(d, m - 1, q)
        t_hash = 0
        for ch in text[:m]:
            t_hash = (d * t_hash + DNA_ENCODE[ch]) % q

        for s in range(len(text) - m + 1):
            if t_hash in pattern_hashes:
                candidate = pattern_hashes[t_hash]
                if text[s:s + m] == candidate:
                    all_results.setdefault(candidate, []).append(s)

            if s < len(text) - m:
                t_hash = (d * (t_hash - DNA_ENCODE[text[s]] * h) + DNA_ENCODE[text[s + m]]) % q
                if t_hash < 0:
                    t_hash += q

    return all_results


def naive_search(text: str, pattern: str) -> list[int]:
    """Brute-force O(n·m) search — for complexity comparison."""
    n, m = len(text), len(pattern)
    return [i for i in range(n - m + 1) if text[i:i + m] == pattern]


def benchmark(genome_len: int = 100_000, pattern_len: int = 10, runs: int = 3) -> None:
    """Quick timing benchmark: Naive vs Rabin-Karp on a synthetic genome."""
    import random
    import time

    bases = list(DNA_ENCODE.keys())
    genome  = ''.join(random.choices(bases, k=genome_len))
    pattern = ''.join(random.choices(bases, k=pattern_len))

    # Naive
    t0 = time.perf_counter()
    for _ in range(runs):
        naive_search(genome, pattern)
    naive_ms = (time.perf_counter() - t0) / runs * 1000

    # Rabin-Karp
    t0 = time.perf_counter()
    for _ in range(runs):
        rabin_karp_dna(genome, pattern)
    rk_ms = (time.perf_counter() - t0) / runs * 1000

    print(f"\n{'='*52}")
    print(f"  Benchmark  |  Genome: {genome_len:,} bp  |  Pattern: {pattern_len} bp")
    print(f"{'='*52}")
    print(f"  Naive      : {naive_ms:8.3f} ms")
    print(f"  Rabin-Karp : {rk_ms:8.3f} ms")
    print(f"  Speedup    : {naive_ms / rk_ms:.2f}×")
    print(f"{'='*52}\n")


# ---------------------------------------------------------------------------
# Demo / CLI
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    print("\n" + "="*60)
    print("  DNA Sequence Matching — Rabin-Karp Algorithm Demo")
    print("="*60)

    # --- Example from poster ---
    genome  = "ATGCTATG"
    pattern = "ATG"
    result  = rabin_karp_dna(genome, pattern)

    print(f"\n[Single Pattern]")
    print(f"  Genome  : {genome}")
    print(f"  Pattern : {pattern}")
    print(f"  Matches at positions : {result['matches']}")
    print(f"  Spurious hits        : {result['spurious_hits']}")
    print(f"  Hash checks  : {result['hash_checks']}")
    print(f"  Char compares: {result['comparisons']}")

    # --- Cancer mutation screening (multi-pattern) ---
    patient_dna = "ATGCATGCTTAACGTACGTATGCATGCAATTCCGGAATTCCGGATGCAAGT"

    mutations = ["ATGC", "AATT", "CCGG", "AACG"]
    multi_result = rabin_karp_multi(patient_dna, mutations)

    print(f"\n[Multi-Pattern — Cancer Mutation Panel]")
    for pat, positions in multi_result.items():
        print(f"  Pattern {pat} found at: {positions}")

    # --- Benchmark ---
    benchmark(genome_len=500_000, pattern_len=15)
