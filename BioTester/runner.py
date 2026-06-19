import subprocess
import time

from comparator import TestCaseComparator


def run_program(program, xml_path, timeout=100, compare_treshold=0.3):
    comparator = TestCaseComparator(xml_path)

    start = time.time()
    try:
        result = subprocess.run(
            ['python', program, xml_path], capture_output=True, text=True, timeout=timeout
        )
        end = time.time()

        elapsed_time = end - start

        output = result.stdout.strip().splitlines()[0] if result.stdout else ''

        _, dist_rel = comparator.compare_distance(output)

        ok, _ = comparator.validate_oligo_sets(output)

        exact_status = 'Yes' if ok else 'No'

        if dist_rel == 0.0:
            dist_status = 'Exact'
        elif dist_rel <= compare_treshold:
            dist_status = 'Partial'
        else:
            dist_status = 'Mismatch'
        

        return exact_status, dist_status, dist_rel, elapsed_time, comparator.expected_dna, output
    except subprocess.TimeoutExpired:
        end = time.time()
        return 'Timeout', 'Timeout', 1.0, end - start, '', ''
