# test_blast101.py - Test suite for Blast101 codebase
# Tests the main modules: Smith-Waterman, BLOSUM, word dictionary,
# FASTA parsing, statistics, CLI validation, and known bugs

import unittest
import os
import sys
import tempfile
import shutil

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)


# Smith-Waterman tests
class TestSmithWaterman(unittest.TestCase):

    def setUp(self):
        import programme_settings
        programme_settings.read()
        import smith_waterman_p as SW
        self.SW = SW
        import blosum as bl
        self.dist = bl.BLOSUM(62)

    def test_WW_score_is_22(self):
        # W:W = 11 in BLOSUM62, so WW vs WW should be 22
        score = self.SW.perform_smith_waterman("WW", "WW", False, False)
        self.assertEqual(score, 22)

    def test_single_A_score(self):
        # A:A = 4 in BLOSUM62
        score = self.SW.perform_smith_waterman("A", "A", False, False)
        self.assertEqual(score, 4)

    def test_MVLS_manual_calculation(self):
        # manually add up diagonal BLOSUM62 scores for M+V+L+S
        expected = (self.dist['M']['M'] + self.dist['V']['V'] +
                    self.dist['L']['L'] + self.dist['S']['S'])
        score = self.SW.perform_smith_waterman("MVLS", "MVLS", False, False)
        self.assertEqual(score, expected)

    def test_symmetry(self):
        # SW should give same score regardless of which seq is query vs target
        s1 = "MVLSPADKTNVK"
        s2 = "MVHLTPEEKSAV"
        score_ab = self.SW.perform_smith_waterman(s1, s2, False, False)
        score_ba = self.SW.perform_smith_waterman(s2, s1, False, False)
        self.assertEqual(score_ab, score_ba)

    def test_gap_reduces_score(self):
        # removing a residue forces a gap, score should drop
        seq = "MVLSPADK"
        gapped = "MVLSADK"
        perfect = self.SW.perform_smith_waterman(seq, seq, False, False)
        with_gap = self.SW.perform_smith_waterman(seq, gapped, False, False)
        self.assertGreater(perfect, with_gap)


# BLOSUM matrix tests
class TestBlosumMatrix(unittest.TestCase):

    def setUp(self):
        import blosum as bl
        self.dist = bl.BLOSUM(62)

    def test_loads_without_error(self):
        self.assertIsNotNone(self.dist)

    def test_W_has_highest_self_score(self):
        # tryptophan should be 11, highest diagonal in BLOSUM62
        self.assertEqual(self.dist['W']['W'], 11)
        for r in "ACDEFGHIKLMNPQRSTVWY":
            self.assertGreaterEqual(self.dist['W']['W'], self.dist[r][r])

    def test_known_values(self):
        # D and E are similar (both acidic) so score = 2
        # W and G are very different so score = -2
        self.assertEqual(self.dist['D']['E'], 2)
        self.assertEqual(self.dist['W']['G'], -2)


# Word dictionary tests
class TestWordDictionary(unittest.TestCase):

    def setUp(self):
        import programme_settings
        programme_settings.read()
        import create_seq_word_dict as tdict
        self.tdict = tdict
        self.word_size = int(
            tdict.programme_settings.settings["BLAST"]["word_size"])

    def test_not_empty(self):
        seq = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTK"
        d = self.tdict.create_word_dict(seq)
        self.assertGreater(len(d), 0)

    def test_neighbour_expansion_adds_extra_words(self):
        # dict should have more entries than just the exact k-mers from the query
        seq = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTK"
        d = self.tdict.create_word_dict(seq)
        exact = set()
        for i in range(len(seq) - self.word_size + 1):
            exact.add(seq[i:i + self.word_size])
        self.assertGreater(len(d), len(exact))

    def test_all_expanded_words_meet_threshold(self):
        # this is the key BLAST detail from slide 36 - expanded words must
        # score >= T against the ORIGINAL query word, not against themselves
        import blosum as bl
        dist = bl.BLOSUM(62)
        tscore = int(self.tdict.programme_settings.settings["BLAST"]["tscore_sim"])

        seq = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTK"
        d = self.tdict.create_word_dict(seq)

        bad = 0
        total = 0
        for word, positions in d.items():
            for pos in positions:
                original = seq[pos:pos + self.word_size].upper()
                if len(original) != self.word_size:
                    continue
                score = sum(dist[original[i]][word[i]] for i in range(self.word_size))
                total += 1
                if score < tscore:
                    bad += 1

        self.assertEqual(bad, 0,
            "Found %d words below T-score threshold out of %d" % (bad, total))


# FASTA parsing tests
class TestFastaProcessing(unittest.TestCase):

    def setUp(self):
        self.test_dir = tempfile.mkdtemp()
        self.test_fasta = os.path.join(self.test_dir, "test.fasta")

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    def _write(self, content):
        with open(self.test_fasta, 'w') as f:
            f.write(content)

    def _reset_pff(self):
        # need to reset globals because of the persistence bug
        import process_fasta_file as pff
        pff.res = []
        pff.bestscore = 0
        return pff

    def test_single_sequence(self):
        self._write(">seq1 test\nMVLSPADKTNVK\n")
        pff = self._reset_pff()
        seqs = []
        def collect(seq):
            seqs.append(seq)
            return len(seq)
        pff.process_fasta_file(self.test_fasta, collect, 10)
        self.assertEqual(len(seqs), 1)
        self.assertEqual(seqs[0], "MVLSPADKTNVK")

    def test_multiline_sequence(self):
        self._write(">seq1\nMVLS\nPADK\nTNVK\n")
        pff = self._reset_pff()
        seqs = []
        def collect(seq):
            seqs.append(seq)
            return len(seq)
        pff.process_fasta_file(self.test_fasta, collect, 10)
        self.assertEqual(seqs[0], "MVLSPADKTNVK")

    def test_global_state_persists_between_calls(self):
        # BUG: calling process_fasta_file twice without resetting globals
        # gives wrong results because bestscore and res carry over
        self._write(">seq1\nAAAAAAAAAAAAAAAAAAAAA\n")
        import process_fasta_file as pff
        pff.res = []
        pff.bestscore = 0
        pff.process_fasta_file(self.test_fasta, len, 10)

        # second call without reset - results get mixed up
        self._write(">seq1\nAAAAA\n")
        pff.process_fasta_file(self.test_fasta, len, 10)
        self.assertIsNotNone(pff.res)


#E-value and bit-score tests
class TestStatistics(unittest.TestCase):

    def setUp(self):
        import programme_settings
        programme_settings.read()
        import calc_bit_and_evalues as cbe
        self.cbe = cbe
        # these params come from the test() function in calc_bit_and_evalues.py
        self.k = 6.23037
        self.lam = 29.01160

    def test_higher_score_gives_lower_evalue(self):
        e_low = self.cbe.get_expect(50, self.k, self.lam)
        e_high = self.cbe.get_expect(300, self.k, self.lam)
        self.assertGreaterEqual(e_low, e_high)

    def test_strong_hit_values(self):
        # score=300 should give E-value around 4e-5 and bit-score around 51
        e = self.cbe.get_expect(300, self.k, self.lam)
        bs = self.cbe.get_bit_score(300, self.k, self.lam)
        self.assertLess(e, 0.001)
        self.assertGreater(e, 0)
        self.assertAlmostEqual(bs, 51, delta=2)

    def test_weak_hit_values(self):
        # score=40 should give E-value around 0.24 and bit-score around 38
        e = self.cbe.get_expect(40, self.k, self.lam)
        bs = self.cbe.get_bit_score(40, self.k, self.lam)
        self.assertGreater(e, 0.1)
        self.assertLess(e, 1.0)
        self.assertAlmostEqual(bs, 38, delta=2)


#CLI validation tests
class TestSequenceValidation(unittest.TestCase):

    def setUp(self):
        from blast101_cli import (validate_sequence, validate_database,
                                   detect_dna_sequence, read_fasta_query,
                                   validate_gap_score)
        self.validate_sequence = validate_sequence
        self.validate_database = validate_database
        self.detect_dna_sequence = detect_dna_sequence
        self.read_fasta_query = read_fasta_query
        self.validate_gap_score = validate_gap_score
        self.test_dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    def test_valid_protein(self):
        valid, _ = self.validate_sequence("MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTK")
        self.assertTrue(valid)

    def test_empty_rejected(self):
        valid, _ = self.validate_sequence("")
        self.assertFalse(valid)

    def test_dna_detected(self):
        # entering DNA by accident should give a warning
        valid, msg = self.validate_sequence("ATCGATCGATCGATCGATCGATCGATCG")
        self.assertFalse(valid)
        self.assertIn("DNA", msg)

    def test_gap_score_must_be_negative(self):
        valid, _ = self.validate_gap_score(5)
        self.assertFalse(valid)
        valid2, _ = self.validate_gap_score(-8)
        self.assertTrue(valid2)


# Integration tests
class TestIntegration(unittest.TestCase):

    def setUp(self):
        import programme_settings
        programme_settings.read()
        import smith_waterman_p as SW
        self.SW = SW
        self.test_dir = tempfile.mkdtemp()
        self.small_fasta = os.path.join(self.test_dir, "small_test.fasta")
        with open(self.small_fasta, 'w') as f:
            f.write(">sp|P01308|INS_HUMAN Insulin\n")
            f.write("MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT\n")
            f.write(">sp|P68871|HBB_HUMAN Hemoglobin subunit beta\n")
            f.write("MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPK\n")
            f.write(">sp|NANOG_HUMAN Nanog homeobox\n")
            f.write("PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP\n")

    def tearDown(self):
        shutil.rmtree(self.test_dir)

    def _run_search(self, query):
        import process_fasta_file as pff
        pff.res = []
        pff.bestscore = 0
        def scorer(db_seq):
            return self.SW.perform_smith_waterman(query, db_seq.upper(), False, False)
        results = pff.process_fasta_file(self.small_fasta, scorer, 10)
        from operator import itemgetter
        results.sort(key=itemgetter(2), reverse=True)
        return results

    def test_returns_results(self):
        results = self._run_search(
            "PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP")
        self.assertGreater(len(results), 0)

    def test_best_hit_is_nanog(self):
        results = self._run_search(
            "PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP")
        self.assertIn("Nanog", results[0][0])

    def test_scores_in_descending_order(self):
        results = self._run_search(
            "PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP")
        scores = [r[2] for r in results]
        for i in range(len(scores) - 1):
            self.assertGreaterEqual(scores[i], scores[i + 1])


# Regression tests against uniprot_bit2.fasta
# these values come from running the original code and checking against
# the lecture slides (BA7_Blast slides 33-34)
class TestRegression(unittest.TestCase):

    def setUp(self):
        import programme_settings
        programme_settings.read()
        import smith_waterman_p as SW
        self.SW = SW
        self.bit2_path = os.path.join(SCRIPT_DIR, "uniprot_bit2.fasta")
        self.query = "PWNAAPLHNFGEDFLQPYVQLQQNFSASDLEVNLEATRESHAHFSTPQALELFLNYSVTP"

    def _get_results(self):
        # run the search and return sorted results
        if not os.path.exists(self.bit2_path):
            self.skipTest("uniprot_bit2.fasta not found")
        import process_fasta_file as pff
        pff.res = []
        pff.bestscore = 0
        def scorer(db_seq):
            return self.SW.perform_smith_waterman(self.query, db_seq.upper(), False, False)
        results = pff.process_fasta_file(self.bit2_path, scorer, 20)
        from operator import itemgetter
        results.sort(key=itemgetter(2), reverse=True)
        return results

    def test_top_hit_nanog_mouse_320(self):
        results = self._get_results()
        self.assertIn("NANOG_MOUSE", results[0][0])
        self.assertEqual(results[0][2], 320.0)

    def test_second_hit_nang2_103(self):
        results = self._get_results()
        self.assertIn("NANG2", results[1][0])
        self.assertEqual(results[1][2], 103.0)

    def test_top3_scores_match(self):
        results = self._get_results()
        expected = [320.0, 103.0, 94.0]
        actual = [r[2] for r in results[:3]]
        self.assertEqual(actual, expected)


# Bug detection
# These tests check that known bugs exist in the original source files.
# They PASS when the bug is present. If someone fixes the bug, the test
# will FAIL - that's intentional, it confirms the fix was applied.
# None of the original files were modified.
class TestBugDetection(unittest.TestCase):

    def test_len_shadowed_in_sw_search(self):
        # line 61: len = len(query_sequence) overwrites python's built-in len()
        # anything after this line that calls len() would crash
        path = os.path.join(SCRIPT_DIR, "smith_waterman_search.py")
        with open(path, 'r') as f:
            content = f.read()
        self.assertIn("len = len(query_sequence)", content)

    def test_wrong_variable_in_blast_results(self):
        # line 293: uses i[4] but the loop variable is val, not i
        # i is left over from a previous loop so every result gets wrong stats
        path = os.path.join(SCRIPT_DIR, "blast_101_search.py")
        with open(path, 'r') as f:
            lines = f.readlines()
        self.assertIn("i[4]", lines[292].strip())

    def test_hardcoded_backslash_paths(self):
        # uses 'logs\\SWsearch.csv' which breaks on Linux/Mac
        path = os.path.join(SCRIPT_DIR, "smith_waterman_search.py")
        with open(path, 'r') as f:
            content = f.read()
        self.assertIn("logs\\SWsearch.csv", content)

    def test_sum_shadowed_in_build_expect(self):
        # line 68: sum = 0 shadows the built-in sum() function, same issue as len
        path = os.path.join(SCRIPT_DIR, "build_expect_scores.py")
        with open(path, 'r') as f:
            content = f.read()
        self.assertIn("sum =0", content)

    def test_global_state_in_fasta_processor(self):
        # bestscore and res are module-level globals that never get reset
        # so calling the function twice gives mixed-up results
        import process_fasta_file as pff
        self.assertTrue(hasattr(pff, 'bestscore'))
        self.assertTrue(hasattr(pff, 'res'))


# Programmatic entry point
# blast101_cli.py calls this for its 'test' mode so the whole suite can be
# run from the command line with no manual intervention. Reports whether
# each test passed or failed, and why any failures happened.
def run_tests(verbosity=2):
    os.chdir(SCRIPT_DIR)

    loader = unittest.TestLoader()
    suite = loader.loadTestsFromModule(sys.modules[__name__])

    print("---------------------------------------------------------------")
    print("  Running Blast101 test suite (%d tests)" % suite.countTestCases())
    print("---------------------------------------------------------------")

    runner = unittest.TextTestRunner(verbosity=verbosity)
    result = runner.run(suite)

    run = result.testsRun
    failed = len(result.failures)
    errored = len(result.errors)
    skipped = len(result.skipped)
    passed = run - failed - errored - skipped

    print()
    print("---------------------------------------------------------------")
    print("  Test Summary")
    print("---------------------------------------------------------------")
    print("  Tests run : %d" % run)
    print("  Passed    : %d" % passed)
    print("  Failed    : %d" % failed)
    print("  Errors    : %d" % errored)
    print("  Skipped   : %d" % skipped)

    # print why anything went wrong so the issue can be localised
    if failed or errored:
        print()
        print("  The following tests did not pass:")
        for test, trace in result.failures:
            print()
            print("  [FAIL] %s" % test.id())
            print("         %s" % trace.strip().splitlines()[-1])
        for test, trace in result.errors:
            print()
            print("  [ERROR] %s" % test.id())
            print("          %s" % trace.strip().splitlines()[-1])

    if skipped:
        print()
        for test, reason in result.skipped:
            print("  [SKIP] %s - %s" % (test.id(), reason))

    print("---------------------------------------------------------------")
    print("  RESULT: %s" % ("ALL TESTS PASSED" if result.wasSuccessful()
                            else "SOME TESTS FAILED"))
    print("---------------------------------------------------------------")

    return result.wasSuccessful()


if __name__ == "__main__":
    # exit non-zero on failure so the suite can be used in a build script
    sys.exit(0 if run_tests() else 1)
