"""
Unit tests for rabin_karp_dna.py
Run: python tests.py
"""
import unittest
from rabin_karp_dna import rabin_karp_dna, rabin_karp_multi, naive_search


class TestRabinKarpDNA(unittest.TestCase):

    def test_basic_match(self):
        r = rabin_karp_dna("ATGCTATG", "ATG")
        self.assertEqual(r["matches"], [0, 5])

    def test_no_match(self):
        r = rabin_karp_dna("AAAAAAA", "GGG")
        self.assertEqual(r["matches"], [])

    def test_full_genome_match(self):
        r = rabin_karp_dna("ATGC", "ATGC")
        self.assertEqual(r["matches"], [0])

    def test_pattern_longer_than_text(self):
        r = rabin_karp_dna("AT", "ATGC")
        self.assertEqual(r["matches"], [])

    def test_single_char_pattern(self):
        r = rabin_karp_dna("AATAA", "A")
        self.assertEqual(r["matches"], [0, 1, 3, 4])

    def test_matches_naive(self):
        genome  = "GCATGCGCAGAGAGTATACAGTACG"
        pattern = "GCAG"
        rk = rabin_karp_dna(genome, pattern)["matches"]
        nv = naive_search(genome, pattern)
        self.assertEqual(sorted(rk), sorted(nv))

    def test_all_same_bases(self):
        r = rabin_karp_dna("AAAA", "AA")
        self.assertEqual(r["matches"], [0, 1, 2])

    def test_covid_variant(self):
        # Simulated viral RNA snippet with Omicron-like marker
        genome  = "AACGTTAACGTTOMICRONAACGT".replace("O","A").replace("M","T") \
                                                .replace("I","G").replace("C","C") \
                                                .replace("R","A").replace("N","T")
        pattern = "AACGT"
        r = rabin_karp_dna(genome, pattern)
        self.assertTrue(len(r["matches"]) > 0)

    def test_multi_pattern_basic(self):
        genome   = "ATGCATGCAATTCCGG"
        patterns = ["ATGC", "AATT", "CCGG"]
        results  = rabin_karp_multi(genome, patterns)
        self.assertIn("ATGC", results)
        self.assertIn("AATT", results)
        self.assertIn("CCGG", results)
        self.assertEqual(results["ATGC"], [0, 4])

    def test_spurious_hits_counted(self):
        # With very small modulus q=2, expect spurious hits
        r = rabin_karp_dna("ATGCTATG", "ATG", d=4, q=2)
        # True matches must still be correct
        self.assertIn(0, r["matches"])
        self.assertIn(5, r["matches"])


class TestNaiveSearch(unittest.TestCase):

    def test_basic(self):
        self.assertEqual(naive_search("ATGCTATG", "ATG"), [0, 5])

    def test_no_match(self):
        self.assertEqual(naive_search("CCCC", "ATG"), [])


if __name__ == "__main__":
    suite = unittest.TestLoader().loadTestsFromModule(__import__("__main__"))
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    if result.wasSuccessful():
        print("\n✅ All tests passed!")
    else:
        print(f"\n❌ {len(result.failures)} test(s) failed.")
