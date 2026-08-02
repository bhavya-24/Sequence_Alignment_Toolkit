# blast101_cli.py - CLI for the Blast101 application
# provides a single entry point for blast search, sw search, stats and tests
# validates user input before passing it to the search modules

import argparse
import os
import sys
import tempfile
import shutil

VALID_PROTEIN_RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")
DNA_RESIDUES = set("ATCGN")
VALID_BLOSUM_MATRICES = [45, 50, 62, 80, 90]
BANNER = """
===============================================================================
     Blast101 - Basic Local Alignment Search Tool (Teaching Version)
     Bioinformatics Algorithms - University of Edinburgh
===============================================================================
"""


def validate_sequence(sequence):
    # checks the sequence only has valid protein residues
    # returns (True/False, message)
    sequence = sequence.upper().strip()

    if len(sequence) == 0:
        return False, "Error: Query sequence is empty."

    if len(sequence) < 3:
        return False, "Error: Query sequence is too short (minimum 3 residues)."

    # check if user accidentally put in DNA instead of protein
    if len(sequence) > 10:
        dna_count = sum(1 for r in sequence if r in DNA_RESIDUES)
        dna_fraction = dna_count / len(sequence)
        if dna_fraction > 0.85:
            return False, (
                "Error: The sequence appears to be DNA (%.0f%% A/T/C/G/N), "
                "not protein. BLAST101 performs protein searches only. "
                "Please provide a protein sequence." % (dna_fraction * 100)
            )

    invalid = set(sequence) - VALID_PROTEIN_RESIDUES
    if invalid:
        return False, (
            "Error: Sequence contains invalid residues: %s. "
            "Valid protein residues are: %s"
            % (", ".join(sorted(invalid)),
               "".join(sorted(VALID_PROTEIN_RESIDUES)))
        )

    return True, "Sequence is valid (%d residues)." % len(sequence)


def detect_dna_sequence(sequence):
    # returns True if >85% of residues are ATCGN (probably DNA not protein)
    sequence = sequence.upper().strip()
    if len(sequence) < 10:
        return False
    dna_count = sum(1 for r in sequence if r in DNA_RESIDUES)
    return (dna_count / len(sequence)) > 0.85


def read_fasta_query(filepath):
    # reads the first sequence from a FASTA file and returns it as a string
    if not os.path.exists(filepath):
        return None, "Error: Query file '%s' not found." % filepath

    seq_lines = []
    found_header = False

    try:
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    if found_header:
                        break
                    found_header = True
                    continue
                if found_header and len(line) > 0:
                    seq_lines.append(line)
    except Exception as e:
        return None, "Error: Could not read query file: %s" % str(e)

    if not seq_lines:
        return None, "Error: No sequence data found in '%s'." % filepath

    return "".join(seq_lines).upper(), "OK"


def validate_database(db_path):
    # checks the database file exists, isnt empty, and starts with >
    if not os.path.exists(db_path):
        return False, "Error: Database file '%s' not found." % db_path
    if os.path.getsize(db_path) == 0:
        return False, "Error: Database file '%s' is empty." % db_path

    try:
        with open(db_path, 'r') as f:
            for line in f:
                line = line.strip()
                if len(line) > 0:
                    if not line.startswith('>'):
                        return False, (
                            "Warning: Database file '%s' does not appear to be "
                            "in FASTA format (first line does not start with '>')."
                            % db_path
                        )
                    break
    except Exception as e:
        return False, "Error: Could not read database file: %s" % str(e)

    return True, "Database file '%s' is valid." % db_path


def validate_gap_score(gap_score):
    if gap_score >= 0:
        return False, "Error: Gap score should be negative (got %d)." % gap_score
    return True, "Gap score: %d" % gap_score


def build_parser():
    parser = argparse.ArgumentParser(
        prog="blast101_cli",
        description="Blast101 CLI - unified entry point for searches, stats and tests",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python blast101_cli.py blast -q MVLSPADKTNVK -d uniprot_bit2.fasta\n"
            "  python blast101_cli.py blast -f query.fasta -d uniprot_bit2.fasta\n"
            "  python blast101_cli.py sw -q MVLSPADKTNVK -d uniprot_bit2.fasta\n"
            "  python blast101_cli.py stats\n"
            "  python blast101_cli.py test\n"
            "  python blast101_cli.py interactive\n"
        ),
    )

    subparsers = parser.add_subparsers(dest="mode", help="Run mode")

    # blast search
    blast_p = subparsers.add_parser("blast", help="BLAST heuristic search")
    _add_search_args(blast_p)

    # smith-waterman search
    sw_p = subparsers.add_parser("sw", help="Full Smith-Waterman search (slow)")
    _add_search_args(sw_p)

    # stats
    stats_p = subparsers.add_parser(
        "stats", help="Random SW simulation (optionally fit the Gumbel distribution)")
    stats_p.add_argument("--loops", type=int, default=None, help="Number of random trials")
    stats_p.add_argument("--show-fit", action="store_true", default=False,
                         help="Fit the Gumbel distribution to the simulation data and plot it")

    # test
    subparsers.add_parser("test", help="Run the test suite")

    # interactive
    subparsers.add_parser("interactive", help="Guided interactive mode")

    return parser


def _add_search_args(parser):
    # arguments shared between blast and sw modes
    group = parser.add_mutually_exclusive_group()
    group.add_argument("-q", "--query", type=str, default=None, help="Protein query sequence")
    group.add_argument("-f", "--fasta-query", type=str, default=None, help="Query from FASTA file")
    parser.add_argument("-d", "--database", type=str, default=None, help="FASTA database file")
    parser.add_argument("-g", "--gap", type=int, default=None, help="Gap penalty (negative)")
    parser.add_argument("-b", "--blosum", type=int, choices=VALID_BLOSUM_MATRICES,
                        default=None, help="BLOSUM matrix (45/50/62/80/90)")
    parser.add_argument("--max-scores", type=int, default=None, help="Max top scores to keep")
    parser.add_argument("--max-alignments", type=int, default=None, help="Max alignments to show")


def print_run_summary(args, settings):
    # prints what settings are being used before the search starts
    qseq = settings["DEFAULT"]["query_sequence"]
    print("---------------------------------------------------------------")
    print("  Run Configuration")
    print("---------------------------------------------------------------")
    print("  Mode              : %s" % args.mode.upper())
    print("  Database          : %s" % settings["DEFAULT"]["database"])
    if len(qseq) > 50:
        print("  Query sequence    : %s..." % qseq[:50])
    else:
        print("  Query sequence    : %s" % qseq)
    print("  Query length      : %d residues" % len(qseq))
    print("  BLOSUM matrix     : BLOSUM%s" % settings["DEFAULT"]["blosum"])
    print("  Gap penalty       : %s" % settings["DEFAULT"]["seq_gap"])

    if args.mode == "blast":
        print("  Word size         : %s" % settings["BLAST"]["word_size"])
        print("  T-score threshold : %s" % settings["BLAST"]["tscore"])
        print("  Max extension     : %s" % settings["BLAST"]["max_extension_length"])
        print("  Max scores        : %s" % settings["BLAST"]["max_scores"])
        print("  Max alignments    : %s" % settings["BLAST"]["max_alignments"])
    elif args.mode == "sw":
        print("  Max SW scores     : %s" % settings["SWSEARCH"]["max_sw_scores"])

    print("---------------------------------------------------------------\n")


def run_interactive():
    # step by step guided mode for users who dont know the CLI args
    print("---------------------------------------------------------------")
    print("  Welcome to Blast101 Interactive Mode")
    print("---------------------------------------------------------------")
    print()
    print("  This will guide you through running a search step by step.")
    print()

    print("  Search modes:")
    print("    1. BLAST search  (fast heuristic)")
    print("    2. Smith-Waterman search (slow, exhaustive)")
    print("    3. Run tests")
    print("    4. Exit")
    print()

    while True:
        choice = input("  Enter your choice [1-4]: ").strip()
        if choice in ("1", "2", "3", "4"):
            break
        print("  Invalid choice. Please enter 1, 2, 3, or 4.")

    if choice == "4":
        print("  Goodbye!")
        return
    if choice == "3":
        import test_blast101
        test_blast101.run_tests()
        return

    mode = "blast" if choice == "1" else "sw"

    # get query sequence
    print()
    print("  How do you want to provide the query?")
    print("    1. Type/paste a protein sequence")
    print("    2. Read from a FASTA file")
    print("    3. Use default from settings.ini")
    print()

    while True:
        seq_choice = input("  Enter your choice [1-3]: ").strip()
        if seq_choice in ("1", "2", "3"):
            break
        print("  Invalid choice.")

    query_seq = None
    if seq_choice == "1":
        while True:
            query_seq = input("\n  Enter protein sequence: ").strip()
            valid, msg = validate_sequence(query_seq)
            if valid:
                break
            print("  %s" % msg)
    elif seq_choice == "2":
        while True:
            fasta_path = input("\n  Enter path to FASTA file: ").strip()
            seq, msg = read_fasta_query(fasta_path)
            if seq is not None:
                valid, vmsg = validate_sequence(seq)
                if valid:
                    query_seq = seq
                    break
                print("  %s" % vmsg)
            else:
                print("  %s" % msg)

    # get database
    print()
    print("  Available databases:")
    print("    1. uniprot_sprot.fasta (full SwissProt)")
    print("    2. uniprot_bit2.fasta  (small test set)")
    print("    3. Enter a custom path")
    print("    4. Use default from settings.ini")
    print()

    while True:
        db_choice = input("  Enter your choice [1-4]: ").strip()
        if db_choice in ("1", "2", "3", "4"):
            break
        print("  Invalid choice.")

    database = None
    if db_choice == "1":
        database = "uniprot_sprot.fasta"
    elif db_choice == "2":
        database = "uniprot_bit2.fasta"
    elif db_choice == "3":
        database = input("  Enter database path: ").strip()

    if database:
        valid, msg = validate_database(database)
        if not valid:
            print("  %s" % msg)
            database = None

    argv = [mode]
    if query_seq:
        argv.extend(["-q", query_seq])
    if database:
        argv.extend(["-d", database])

    main(argv)


def apply_settings_overrides(args, settings_path="settings.ini"):
    # the search modules re-read settings.ini on import, so we need to
    # write our overrides to disk before importing them. we save the
    # original content so we can put it back after the search finishes.
    import programme_settings
    programme_settings.read()
    settings = programme_settings.settings

    with open(settings_path, 'r') as f:
        original_content = f.read()

    modified = False

    # query from fasta file
    if hasattr(args, 'fasta_query') and args.fasta_query is not None:
        seq, msg = read_fasta_query(args.fasta_query)
        if seq is None:
            print(msg)
            sys.exit(1)
        valid, vmsg = validate_sequence(seq)
        if not valid:
            print(vmsg)
            sys.exit(1)
        settings["DEFAULT"]["query_sequence"] = seq
        modified = True

    # query typed on command line
    if hasattr(args, 'query') and args.query is not None:
        seq = args.query.upper().strip()
        valid, msg = validate_sequence(seq)
        if not valid:
            print(msg)
            sys.exit(1)
        settings["DEFAULT"]["query_sequence"] = seq
        modified = True

    if hasattr(args, 'database') and args.database is not None:
        valid, msg = validate_database(args.database)
        if not valid:
            print(msg)
            sys.exit(1)
        settings["DEFAULT"]["database"] = args.database
        modified = True

    if hasattr(args, 'gap') and args.gap is not None:
        valid, msg = validate_gap_score(args.gap)
        if not valid:
            print(msg)
            sys.exit(1)
        settings["DEFAULT"]["seq_gap"] = str(args.gap)
        modified = True

    if hasattr(args, 'blosum') and args.blosum is not None:
        settings["DEFAULT"]["blosum"] = str(args.blosum)
        modified = True

    if hasattr(args, 'max_scores') and args.max_scores is not None:
        if args.mode == "blast":
            settings["BLAST"]["max_scores"] = str(args.max_scores)
        else:
            settings["SWSEARCH"]["max_sw_scores"] = str(args.max_scores)
        modified = True

    if hasattr(args, 'max_alignments') and args.max_alignments is not None:
        if args.mode == "blast":
            settings["BLAST"]["max_alignments"] = str(args.max_alignments)
        modified = True

    # validate whatever ended up in settings (could be defaults from ini)
    seq = settings["DEFAULT"]["query_sequence"].upper().strip()
    valid, msg = validate_sequence(seq)
    if not valid:
        print(msg)
        sys.exit(1)

    db = settings["DEFAULT"]["database"]
    valid, msg = validate_database(db)
    if not valid:
        print(msg)
        sys.exit(1)

    # write to disk so the module-level imports pick up our changes
    if modified:
        programme_settings.write()

    return original_content, settings


def restore_settings(original_content, settings_path="settings.ini"):
    with open(settings_path, 'w') as f:
        f.write(original_content)


def main(argv=None):
    print(BANNER)

    parser = build_parser()
    args = parser.parse_args(argv)

    if args.mode is None:
        parser.print_help()
        print("\nPlease choose a mode: blast, sw, stats, test, or interactive.")
        sys.exit(0)

    if args.mode == "test":
        import test_blast101
        # exit non-zero on failure so the tests are usable in a build script
        sys.exit(0 if test_blast101.run_tests() else 1)

    if args.mode == "interactive":
        run_interactive()
        return

    if args.mode in ("blast", "sw"):
        original_content, settings = apply_settings_overrides(args)

        try:
            print_run_summary(args, settings)

            if args.mode == "blast":
                import blast_101_search
            elif args.mode == "sw":
                import smith_waterman_search
        finally:
            restore_settings(original_content)

    elif args.mode == "stats":
        import programme_settings
        programme_settings.read()
        settings = programme_settings.settings

        if args.loops is not None and args.loops < 1:
            print("Error: --loops must be a positive integer (got %d)." % args.loops)
            sys.exit(1)

        # build_expect_scores calls programme_settings.read() when it is
        # imported, which re-reads settings.ini from disk and wipes any
        # in-memory overrides. So write them to disk first (the same
        # approach the blast/sw modes use) and put the file back after.
        with open("settings.ini", 'r') as f:
            original_content = f.read()

        if args.loops is not None:
            settings["BUILD_EXPECT"]["random_loops"] = str(args.loops)
        settings["BUILD_EXPECT"]["show_fit"] = "True" if args.show_fit else "False"
        programme_settings.write()

        try:
            print("---------------------------------------------------------------")
            print("  Run Configuration")
            print("---------------------------------------------------------------")
            print("  Mode              : STATS")
            print("  Database          : %s" % settings["DEFAULT"]["database"])
            print("  Random trials     : %s" % settings["BUILD_EXPECT"]["random_loops"])
            print("  Simulation file   : %s" % settings["BUILD_EXPECT"]["random_file"])
            print("  Fit Gumbel + plot : %s" % ("Yes" if args.show_fit else "No"))
            print("---------------------------------------------------------------\n")

            import build_expect_scores

            # show_fit is only read by calc_bit_and_evalues.build_fit(), which
            # build_expect_scores never calls- so the fit has to be run here.
            if args.show_fit:
                import calc_bit_and_evalues as cbe
                cbe.build_fit()
        finally:
            restore_settings(original_content)


if __name__ == "__main__":
    main()
