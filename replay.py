"""Replay the finite reduction, failing on any unclosed case or unexpected model."""
from ast import literal_eval
from collections import Counter
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def replay():
    out = ROOT / 'replay-logs'
    out.mkdir(exist_ok=True)
    py = sys.executable
    commands = {}
    for t in range(1, 5):
        commands[f'generic-{t}'] = ['generic_resolve.py', '--sweep', str(t)]
    for j in range(6):
        commands[f'exception-{j}'] = ['exception_x.py', '--j', str(j), '--timeout', '15000']
    for x in (0, 1):
        commands[f'fixed-{x}'] = ['exception_x.py', '--fixed', str(x), '--timeout', '15000']
    for name, args in commands.items():
        with (out / f'{name}.log').open('w') as dest:
            subprocess.run([py, *args], cwd=ROOT, stdout=dest, check=True)
        print(name, 'complete', flush=True)
    check(out)
    subprocess.run([py, 'verify_distances.py'], cwd=ROOT, check=True)


def check(out):
    generic_cases, exception_cases = set(), set()
    generic_tally = Counter()
    fixed_cases = {0: set(), 1: set()}
    models = []
    for name in [*(f'generic-{t}' for t in range(1, 5)), *(f'exception-{j}' for j in range(6)), *(f'fixed-{x}' for x in (0, 1))]:
        lines = (out / f'{name}.log').read_text().splitlines()
        assert lines[-1].startswith('Counter('), (name, 'incomplete log')
        for s in lines:
            assert not s.startswith('open '), (name, s)
            if name.startswith('generic-'):
                m = re.match(r'^(\d) (\d) ({.*}) exceptions', s)
                assert not s.startswith('model '), (name, s)
                if m:
                    j, z = map(int, m.groups()[:2])
                    stats = literal_eval(m[3])
                    assert set(stats) <= {'incompat', 'same radius', 'same bin', 'gcd const'}, stats
                    generic_tally.update(stats)
                    generic_cases.add((j, z))
            else:
                m = re.match(r'^done (\d) (\d) ({.*}) ', s)
                if m:
                    j, z = map(int, m.groups()[:2])
                    stats = literal_eval(m[3])
                    assert set(stats) <= {'linear incompatible','free 0','free 1','free 2','nondistinct','nonpos','const eq','zero pos','gcd const','unit ideal','unsat'}, stats
                    (exception_cases if name.startswith('exception-') else fixed_cases[int(name[-1])]).add((j, z))
                if s.startswith('models '):
                    models.append(s)
    allcases = {(j, z) for j in range(6) for z in range(6)}
    assert generic_cases == exception_cases == allcases
    assert fixed_cases == {0: {(j,z) for j in range(6) for z in (1,2,4,5)}, 1: {(j,z) for j in range(6) for z in (3,4,5)}}
    assert len(models) == 1
    assert models[0].startswith('models 0 3 2*x - 3 ')
    _, expr = models[0].split(')) ', 1)
    R1 = [2,3,8,11,11,11,11,5,4,11,11,11,11]
    R2 = R1[:7] + [4,5] + R1[9:]
    rv, coords = expr.rsplit(' [', 1)
    assert literal_eval(rv) == [R1, R2]
    assert literal_eval('[' + coords) == ['3.0', '(root-obj (+ (* 3 (^ x 2)) (* (- 9) x) 4) 1)', '(root-obj (+ (* 3 (^ x 2)) (* (- 9) x) 4) 2)']
    print('coverage verified:', len(generic_cases), 'generic positions,', len(exception_cases), 'exceptional positions, x=0 and x=1')
    print('generic layouts:', sum(generic_tally.values()), generic_tally)
    print('one R=4 radius triple, both signs checked. No unclosed case.')


if __name__ == '__main__':
    if sys.argv[1:] == ['--saved-logs']:
        check(ROOT / 'logs')
    else:
        assert not sys.argv[1:]
        replay()
