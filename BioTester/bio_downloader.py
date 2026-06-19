import argparse
import os
from dataclasses import dataclass
from urllib.parse import urlencode
from urllib.request import urlopen


BASE_URL = 'https://www.cs.put.poznan.pl/pwawrzyniak/bio/bio.php'


@dataclass(frozen=True)
class ModeConfig:
    mode: str
    intensity: int
    position: int
    posep: int


MODE_MAP = {
    'a': ModeConfig(mode='alternating', intensity=0, position=0, posep= 0),
    'b': ModeConfig(mode='binary'     , intensity=0, position=0, posep= 0),
    'p': ModeConfig(mode='basic'      , intensity=0, position=1, posep=20),
    'r': ModeConfig(mode='basic'      , intensity=1, position=0, posep= 0),
}


def parse_args():
    parser = argparse.ArgumentParser(
        description='Download XML test instances from cs.put.poznan.pl bio endpoint.'
    )
    parser.add_argument('-f', '--folder', required=True, help='Target output folder')
    parser.add_argument('-r', '--repetitions', type=int, required=False, default=1, help='Number of repetitions per generated test')
    parser.add_argument('-n', '--n', type=int, required=True, help='Sequence length n (16-65536)')
    parser.add_argument('-k', '--k', type=int, required=True, help='Probe length k (4-10)')
    parser.add_argument(
        '-m',
        '--mode',
        choices=sorted(MODE_MAP.keys()),
        required=True,
        help='Mode shortcut: a (alternating), b (binary), p (position), r (repetition)',
    )
    parser.add_argument(
        '-t',
        '--error-type',
        choices=['p', 'n'],
        required=True,
        help='Error type: p (positive/sqpep) or n (negative/sqnep)',
    )
    parser.add_argument('-e', '--e', type=int, required=True, help='Error percentage value (0-100)')
    parser.add_argument(
        '-a',
        '--attribute',
        choices=['n', 'k', 'e'],
        required=False,
        default='n',
        help='Changed attribute for iterations: n, k, or e',
    )
    parser.add_argument('-s', '--step', type=int, required=False, default=0, help='Step used for the changed attribute')
    parser.add_argument('-i', '--iterations', type=int, required=False, default=1, help='Number of iteration steps (>=1)')
    parser.add_argument(
        '--showDNA',
        action='store_true',
        required=False,
        default=True,
        help='Include showDNA=1 in request (for debugging only)',
    )
    return parser.parse_args()


def validate_args(args):
    if args.repetitions < 1:
        raise ValueError('repetitions must be >= 1')
    if args.iterations < 1:
        raise ValueError('iterations must be >= 1')
    if args.step == 0:
        raise ValueError('step must be non-zero')


def ensure_constraints(n, k, e):
    if not (16 <= n <= 65536):
        raise ValueError(f'n out of range: {n} (allowed 16-65536)')
    if not (4 <= k <= 10):
        raise ValueError(f'k out of range: {k} (allowed 4-10)')
    if not (0 <= e <= 100):
        raise ValueError(f'e out of range: {e} (allowed 0-100)')

    quarter_n = n // 4
    if e > quarter_n:
        raise ValueError(f'e={e} exceeds n/4={quarter_n} for n={n}')


def values_for_iteration(base, step, iterations):
    return [base + idx * step for idx in range(iterations)]


def build_query(n, k, m, t, e, show_dna):
    mode_cfg = MODE_MAP[m]
    sqpep = e if t == 'p' else 0
    sqnep = e if t == 'n' else 0

    params = {
        'n': n,
        'k': k,
        'mode': mode_cfg.mode,
        'intensity': mode_cfg.intensity,
        'position': mode_cfg.position,
        'posep': mode_cfg.posep,
        'sqpep': sqpep,
        'sqnep': sqnep,
    }
    if show_dna:
        params['showDNA'] = 1
    return params


def download_xml(url, out_path):
    with urlopen(url, timeout=60) as response:
        content = response.read()
    with open(out_path, 'wb') as out_file:
        out_file.write(content)


def main():
    args = parse_args()
    validate_args(args)

    os.makedirs(args.folder, exist_ok=True)

    changed_values = values_for_iteration(getattr(args, args.attribute), args.step, args.iterations)
    generated = 0

    for changed in changed_values:
        n_value = args.n
        k_value = args.k
        e_value = args.e

        if args.attribute == 'n':
            n_value = changed
        elif args.attribute == 'k':
            k_value = changed
        else:
            e_value = changed

        ensure_constraints(n_value, k_value, e_value)

        query = build_query(n_value, k_value, args.mode, args.error_type, e_value, args.showDNA)
        query_string = urlencode(query)
        url = f'{BASE_URL}?{query_string}'

        for rep in range(1, args.repetitions + 1):
            file_name = (
                f'bio_{args.mode}{args.error_type}_n{n_value}_k{k_value}_e{e_value}_i{rep}.xml'
            )
            out_path = os.path.join(args.folder, file_name)
            print(f'Downloading {file_name}')
            print(f'URL: {url}')
            download_xml(url, out_path)
            generated += 1

    print(f'Generated {generated} file(s) in: {args.folder}')


if __name__ == '__main__':
    main()
