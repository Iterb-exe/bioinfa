import xml.etree.ElementTree as ET


def diff_lines(expected, actual):
    """Return lines visualising differences between expected and actual DNA."""
    m, n = len(expected), len(actual)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if expected[i - 1] == actual[j - 1]:
                dp[i][j] = dp[i - 1][j - 1]
            else:
                dp[i][j] = 1 + min(dp[i - 1][j], dp[i][j - 1], dp[i - 1][j - 1])

    i, j = m, n
    ops = []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i][j] == dp[i - 1][j - 1] + (expected[i - 1] != actual[j - 1]):
            if expected[i - 1] == actual[j - 1]:
                ops.append(('=', expected[i - 1]))
            else:
                ops.append(('~', expected[i - 1], actual[j - 1]))
            i -= 1
            j -= 1
        elif i > 0 and dp[i][j] == dp[i - 1][j] + 1:
            ops.append(('-', expected[i - 1]))
            i -= 1
        else:
            ops.append(('+', actual[j - 1]))
            j -= 1

    ops.reverse()

    exp_line = ''
    act_line = ''
    diff_line = ''
    for op in ops:
        if op[0] == '=':
            exp_line += op[1]
            act_line += op[1]
            diff_line += ' '
        elif op[0] == '~':
            exp_line += op[1]
            act_line += op[2]
            diff_line += '#'
        elif op[0] == '-':
            exp_line += op[1]
            act_line += ' '
            diff_line += '-'
        else:  # '+'
            exp_line += ' '
            act_line += op[1]
            diff_line += '+'

    return exp_line, act_line, diff_line


def levenshtein(s1, s2):
    """Compute Levenshtein distance between two strings."""
    if len(s1) < len(s2):
        return levenshtein(s2, s1)
    if len(s2) == 0:
        return len(s1)

    previous_row = range(len(s2) + 1)
    for i, c1 in enumerate(s1):
        current_row = [i + 1]
        for j, c2 in enumerate(s2):
            insertions = previous_row[j + 1] + 1
            deletions = current_row[j] + 1
            substitutions = previous_row[j] + (c1 != c2)
            current_row.append(min(insertions, deletions, substitutions))
        previous_row = current_row

    return previous_row[-1]


class TestCaseComparator:
    """Compare calculated DNA against expected DNA and probe-derived oligonucleotide sets."""

    def __init__(self, xml_path):
        self.xml_path = xml_path
        self.n, self.k, self.sqpe, self.sqne, self.expected_dna, self.probe_patterns = self._read_test_file(xml_path)
        self.errors_count = 0

    def compare_distance(self, actual_dna):
        """Return absolute and relative Levenshtein distance to expected DNA."""
        distance = levenshtein(actual_dna, self.expected_dna)
        expected_len = len(self.expected_dna)
        relative = (distance / expected_len) if expected_len else float(distance > 0)
        return distance, relative

    def compare_oligo_sets(self, actual_dna):
        """Compare oligonucleotide sets created by cutting expected and actual DNA."""
        expected_set = self._build_oligo_set(self.expected_dna)
        actual_set = self._build_oligo_set(actual_dna)

        actual_is_subset = actual_set.issubset(expected_set)
        actual_is_superset = actual_set.issuperset(expected_set)

        if actual_is_subset and actual_is_superset:
            relation = 'equal'
        elif actual_is_subset:
            relation = 'actual_subset'
        elif actual_is_superset:
            relation = 'actual_superset'
        else:
            relation = 'incomparable'

        missing_in_actual = sorted(expected_set - actual_set)
        extra_in_actual = sorted(actual_set - expected_set)
        self.errors_count = self._estimate_errors_count(
            expected_count=len(expected_set),
            actual_count=len(actual_set),
            missing_count=len(missing_in_actual),
            extra_count=len(extra_in_actual),
        )

        return {
            'relation': relation,
            'actual_is_subset': actual_is_subset,
            'actual_is_superset': actual_is_superset,
            'missing_in_actual': missing_in_actual,
            'extra_in_actual': extra_in_actual,
            'expected_count': len(expected_set),
            'actual_count': len(actual_set),
            'n': self.n,
            'k': self.k,
            'errors_count': self.errors_count,
        }

    def validate_oligo_sets(self, actual_dna):
        """Validate set relation for actual error mode.

        Modes:
        - negative: actual set must contain all expected elements (actual is superset)
        - positive: actual set must be subset of expected set
        - none: sets must be equal
        """

        error_mode = 'negative' if self.sqne else 'positive' if self.sqpe else 'none'

        comparison = self.compare_oligo_sets(actual_dna)
        if error_mode == 'negative':
            ok = comparison['actual_is_superset'] or (comparison['actual_is_subset'] and len(comparison['missing_in_actual']) <= self.sqne)
        elif error_mode == 'positive':
            ok = comparison['actual_is_subset']
        elif error_mode == 'none':
            ok = comparison['relation'] == 'equal'
        else:
            raise ValueError("error_mode must be one of: 'negative', 'positive', 'none'")

        return ok, comparison

    def _estimate_errors_count(self, expected_count, actual_count, missing_count, extra_count):
        """Estimate number of set errors using n, k and oligonucleotide set sizes."""
        windows_per_pattern = max(self.n - self.k + 1, 0)
        size_diff = abs(expected_count - actual_count)

        # Mismatch mass from set differences, bounded by theoretical windows count.
        mismatch_mass = min(missing_count + extra_count, windows_per_pattern)
        return max(size_diff, mismatch_mass)

    def _read_test_file(self, xml_path):
        tree = ET.parse(xml_path)
        root = tree.getroot()
        expected_dna = root.attrib.get('dna', '')
        n = len(expected_dna)
        k = int(root.attrib.get('k', '4'))
        sqpe = int(root.attrib.get('sqpe', '0'))
        sqne = int(root.attrib.get('sqne', '0'))
        patterns = [probe.attrib.get('pattern', '') for probe in root.findall('.//probe')]
        patterns = [pattern for pattern in patterns if pattern]
        return n, k, sqpe, sqne, expected_dna, patterns

    def _build_oligo_set(self, dna):
        oligos = set()
        for pattern in self.probe_patterns:
            k = len(pattern)
            if k == 0 or len(dna) < k:
                continue
            for i in range(0, len(dna) - k + 1):
                window = dna[i : i + k]
                oligos.add(self._apply_pattern(window, pattern))
        return oligos

    @staticmethod
    def _apply_pattern(window, pattern):
        out = []
        for nucleotide, code in zip(window, pattern):
            if code == 'N':
                out.append(nucleotide)
            elif code == 'X':
                out.append('X')
            elif code == 'Z':
                out.append('W' if nucleotide in ('A', 'T') else 'S')
            elif code == 'P':
                out.append('R' if nucleotide in ('A', 'G') else 'Y')
            else:
                out.append(nucleotide)
        return ''.join(out)
