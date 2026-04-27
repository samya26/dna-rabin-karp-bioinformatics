# 🧬 DNA Sequence Matching — Rabin-Karp in Bioinformatics

> **Rabin-Karp Rolling Hash Algorithm · String Matching · Genomic Pattern Search**  
> Department of Computer Science & Engineering  
> SRM Institute of Science and Technology, Kattankulathur, Chennai — 603202  
> **Authors:** Samya Chadha | Pratham Akhare  
> **Faculty Guide:** Dr. Prabhu Chakkaravarthy  
> *Design and Analysis of Algorithms — Unit V*

---

## 📌 Overview

The human genome contains over **3 billion base pairs**. Detecting a disease-causing mutation using brute-force search would require trillions of comparisons — infeasible in clinical time.

This project implements the **Rabin-Karp rolling hash algorithm** for efficient DNA pattern matching, achieving **O(n + m)** average-case time complexity vs **O(n·m)** for naive search.

---

## 🔬 Real-World Applications

| Application | How Rabin-Karp Helps |
|---|---|
| 🏥 Cancer Detection (BRCA1/BRCA2) | Scans biopsy DNA for known oncogene patterns |
| 🦠 COVID-19 Variant ID | Matches WHO variant signatures (Delta, Omicron) in seconds |
| 🔍 Forensic DNA Analysis | Matches STR profiles across fragmented sequences |
| 💊 Drug Target Discovery | Screens millions of protein-coding sequences |
| 🌍 Ancestry Testing | Matches genetic markers against reference panels |

---

## ⚙️ How It Works

### DNA Alphabet Encoding

| Base | Value | Pairs With |
|------|-------|------------|
| A (Adenine) | 1 | T |
| T (Thymine) | 2 | A |
| G (Guanine) | 3 | C |
| C (Cytosine) | 4 | G |

### Hash Formula

```
hash(s) = (s[0]·d^(m-1) + s[1]·d^(m-2) + … + s[m-1]) mod q
```

### Rolling Update (O(1) per window slide)

```
h(s+1) = (d · (h(s) − s[0]·h) + s[m]) mod q
```

Where `d = 4` (DNA alphabet size), `q = 101` (prime modulus), `h = d^(m-1) mod q`

### Algorithm Phases

1. **Preprocessing** — Compute hash of pattern P and first window. Time: O(m)
2. **Sliding Window** — Update hash in O(1) per step, compare with pattern hash
3. **Verification** — On hash match, confirm character-by-character (eliminates spurious hits)

---

## 🚀 Getting Started

### Prerequisites

```bash
Python 3.9+
```

No external dependencies required for the core algorithm.

### Installation

```bash
git clone https://github.com/YOUR_USERNAME/dna-rabin-karp-bioinformatics.git
cd dna-rabin-karp-bioinformatics
```

### Run the Demo

```bash
python rabin_karp_dna.py
```

**Expected output:**

```
============================================================
  DNA Sequence Matching — Rabin-Karp Algorithm Demo
============================================================

[Single Pattern]
  Genome  : ATGCTATG
  Pattern : ATG
  Matches at positions : [0, 5]
  Spurious hits        : []
  Hash checks  : 6
  Char compares: 6

[Multi-Pattern — Cancer Mutation Panel]
  Pattern ATGC found at: [0, 4, 8]
  ...

====================================================
  Benchmark  |  Genome: 500,000 bp  |  Pattern: 15 bp
====================================================
  Naive      :   312.441 ms
  Rabin-Karp :    18.203 ms
  Speedup    :   17.17×
```

---

## 📁 File Structure

```
dna-rabin-karp-bioinformatics/
│
├── rabin_karp_dna.py   # Core algorithm (single + multi-pattern + benchmark)
├── tests.py            # Unit tests for all functions
├── requirements.txt    # No external deps (stdlib only)
└── README.md
```

---

## 🧪 Running Tests

```bash
python tests.py
```

---

## 📊 Time Complexity

| Method | Best | Average | Multi-Pattern? |
|--------|------|---------|---------------|
| Naive | O(n) | O(n·m) | No |
| KMP | O(n+m) | O(n+m) | No |
| **Rabin-Karp** | **O(n+m)** | **O(n+m)** | **Yes ✓** |

On a **3B base-pair genome**:
- Naive ≈ **18 trillion** operations
- Rabin-Karp ≈ **3 billion** operations

---

## 🔗 Related Tools

- [NCBI BLAST](https://blast.ncbi.nlm.nih.gov) — uses hash-based seed matching
- [Bowtie](http://bowtie-bio.sourceforge.net) — rolling hash seeds for alignment
- [Illumina NovaSeq](https://www.illumina.com) — 6B reads/run using rolling hash

---

## 📚 References

- Cormen, Leiserson, Rivest, Stein — *Introduction to Algorithms (CLRS)*, Ch. 32
- Rabin, M.O. & Karp, R.M. (1987) — *Efficient randomized pattern-matching algorithms*, IBM J. Research
- NCBI BLAST — https://blast.ncbi.nlm.nih.gov
- GeeksForGeeks — Rabin-Karp Algorithm
- Illumina — NovaSeq 6000 System Documentation

---

## 📜 License

MIT License — free to use for educational and research purposes.
