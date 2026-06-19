import argparse
import os

from comparator import diff_lines, levenshtein
from test_reader import parse_dna_attribute, sort_key, prefix_key
from runner import run_program


def main():
    parser = argparse.ArgumentParser(description='Test genetic program with DNA files.')
    parser.add_argument('program', help='Python program to run (e.g., genetic.py)')
    parser.add_argument('--dir', default='.', help='Directory containing XML files')
    parser.add_argument('--file', help='Specific XML file to test')
    parser.add_argument('--runs', type=int, default=3, help='Number of runs per file')
    parser.add_argument('--max_time', type=int, default=100, help='Maximum time in seconds to run each program (default: 100)')
    parser.add_argument('--show', action='store_true', help='Show detailed diff for each run')
    args = parser.parse_args()

    if args.file:
        files = [args.file]
    else:
        files = [os.path.join(args.dir, f) for f in os.listdir(args.dir) if f.endswith('.xml')]

    print(f"{'File':28s}  {'R':1s}  {'Exact':7s}  {'Compare':7s}  {'Dist':5s}  {'Time':9s}")
    for xml_file in sorted(files, key=sort_key):
        for run in range(args.runs):
            print(f"{os.path.basename(xml_file):28s}  {run + 1}", end='', flush=True)
            exact_status, dist_status, dist_rel, elapsed_time, expected, actual = run_program(args.program, xml_file, timeout=args.max_time)
            print(f"  {exact_status:7s}  {dist_status:7s}  {dist_rel:.3f}  {elapsed_time:8.4f}")
            if args.show:
                print("Expected:", expected)
                print("Got     :", actual)
                print("Diff    :", diff_lines(expected, actual)[2])
                print("Lev dist:", levenshtein(expected, actual))
    print()


if __name__ == '__main__':
    main()
