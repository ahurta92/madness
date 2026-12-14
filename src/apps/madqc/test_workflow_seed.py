#!/usr/bin/env python3
"""DALTON seeds across launches of a run folder (water, the DALTON run in
test_data/h2o_tpa_seeded/dalton). Loose gates: where each state starts is checked, not its accuracy.

Ground state (--wf=scf, `seed dalton` in the dft block):
  1. a fresh run starts from the seed, written to seeds/ground_state/;
  2. a repeat launch takes the saved ground state as it is, even with the seed
     folder removed, and leaves the record in states/ground_state/archive unchanged;
  3. a seed whose geometry differs from the deck's is refused, and no ground
     state is saved.
Response (seed_from_dalton, then --wf=response):
  4. seed_from_dalton writes an excited-state seed into a run folder;
  5. a response with no `seed` key ignores it, with one line;
  6. a response with `seed dalton` starts the set from it."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

p = argparse.ArgumentParser()
p.add_argument('--binary', required=True)
p.add_argument('--tool', required=True, help='the seed_from_dalton executable')
p.add_argument('--source', required=True)
p.add_argument('--ranks', type=int, default=1)
p.add_argument('--mpiexec', default='mpiexec')
a = p.parse_args()
dalton = (Path(a.source) / 'src/apps/madqc/test_data/h2o_tpa_seeded/dalton').resolve()
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', OMPI_MCA_hwloc_base_binding_policy='none')
env.setdefault('MAD_NUM_THREADS', '2')
launch = [] if a.ranks == 1 else [a.mpiexec, '-n', str(a.ranks)]
madqc = str(Path(a.binary).resolve())

dft = '''dft
 xc hf
 k 6
 l 200.0
 protocol [1e-4]
 localize canon
 maxiter 1
 convergence.bsh_residual 1000
 convergence.density_change 1000
 convergence.energy_change 1000
{seed}end
'''
molecule = '''molecule
 eprec 1e-6
 units atomic
 no_orient true
 O 0.0000000000 0.0000005943 0.1925923500
 H 0.0000000000 1.4214240411 -0.8721230117
 H 0.0000000000 -1.4214246355 -0.8721234678
end
'''
seeded_dft = dft.format(seed=' seed dalton\n') + f'io\n dalton.dir {dalton}\nend\n'


def response(extra_io, extra_response):
    return dft.format(seed='') + extra_io + f'''response
 excited.num_states 2
 excited.tda false
 excited.maxiter 1
 convergence.bsh_residual 1000
 convergence.density_change 1000
 convergence.energy_change 1000
{extra_response}end
''' + molecule


def run(work, args, text=None, use_launch=True):
    if text is not None:
        (work / 'input.in').write_text(text)
    return subprocess.run((launch if use_launch else []) + args, cwd=work, env=env,
                          capture_output=True, text=True, timeout=900)


def record(root, state):
    """The record of `state`, as the read-only overview `madqc --states --json` shows it."""
    r = subprocess.run([madqc, '--states=' + str(root), '--json'], env=env, capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stdout + r.stderr
    entry = next(e for e in json.loads(r.stdout)['states'] if e['state'] == state)
    assert entry['status'] == 'saved', entry
    return entry['record']


def ground_start(root):
    results = json.loads((root / 'results.json').read_text())
    return next(c for c in results['calculations'] if c['calculation_id'] == 'ground_state')['start']


with tempfile.TemporaryDirectory(prefix='madqc-seed-') as scratch:
    work = Path(scratch)

    # 1. A fresh ground state starts from the DALTON seed.
    first = run(work, [madqc, 'input.in', '--wf=scf', '--prefix=seeded'], seeded_dft + molecule)
    assert first.returncode == 0, first.stdout + first.stderr
    root = work / 'seeded'
    start = ground_start(root)
    assert start['from'] == 'seed' and start['seed']['kind'] == 'dalton', start
    seed_node = record(root, 'seeds/ground_state')
    assert seed_node['kind'] == 'seed' and seed_node['details']['n_occ'] == 5, seed_node
    saved = root / 'states/ground_state/archive/record.cbor'
    previous = saved.read_bytes()

    # 2. The saved ground state wins over the seed, even after the seed is removed.
    shutil.rmtree(root / 'seeds/ground_state')
    repeated = run(work, [madqc, 'input.in', '--wf=scf', '--prefix=seeded'])
    assert repeated.returncode == 0, repeated.stdout + repeated.stderr
    assert ground_start(root)['from'] == 'restart', ground_start(root)
    assert saved.read_bytes() == previous, 'a reusing launch rewrote ' + str(saved)
    assert '[DALTON-SEED] GS: seeding' not in repeated.stdout, repeated.stdout

    # 3. A seed computed at another geometry is refused.
    moved = run(work, [madqc, 'input.in', '--wf=scf', '--prefix=moved'],
                seeded_dft + molecule.replace('0.1925923500', '0.3925923500'))
    assert moved.returncode != 0 and 'GEOMETRY FINGERPRINT MISMATCH' in moved.stdout + moved.stderr, \
        moved.stdout + moved.stderr
    assert not (work / 'moved/states/ground_state/archive').exists()

    # 4. seed_from_dalton writes an excited-state seed into a run folder.
    scf = run(work, [madqc, 'input.in', '--wf=scf', '--prefix=run'], dft.format(seed='') + molecule)
    assert scf.returncode == 0, scf.stdout + scf.stderr
    tool = run(work, [str(Path(a.tool).resolve()), f'--rspvec={dalton}/RSPVEC', f'--molden={dalton}/molden.inp',
                      '--n-occ=5', '--roots=0,1', '--omegas=0.32186,0.38334', '--run-dir=run', '--full'],
               use_launch=False)
    assert tool.returncode == 0, tool.stdout + tool.stderr
    seed = record(work / 'run', 'seeds/response/excited-full')
    assert seed['kind'] == 'seed' and seed['lineage']['kind'] == 'dalton', seed['lineage']
    assert seed['details']['writer'] == 'seed_from_dalton', seed['details']
    shutil.copytree(work / 'run', work / 'named')
    shutil.move(work / 'run', work / 'unnamed')

    # 5. No `seed` key: the tool-written seed is ignored, with one line.
    unnamed = run(work, [madqc, 'input.in', '--wf=response', '--prefix=unnamed'], response('', ''))
    assert unnamed.returncode == 0, unnamed.stdout + unnamed.stderr
    ignored = ('Ignored: seeds/response/excited-full is a seed from dalton; '
               'to start from it, set `seed dalton` in the response block')
    assert unnamed.stdout.count(ignored) == 1, unnamed.stdout + unnamed.stderr
    assert 'from the seed in seeds/response/excited-full' not in unnamed.stdout, unnamed.stdout
    lineage = record(work / 'unnamed', 'states/response/excited-full')['lineage']
    assert 'guess' not in lineage, lineage

    # 6. `seed dalton`: the set starts from the tool-written seed, left as the tool wrote it.
    named = run(work, [madqc, 'input.in', '--wf=response', '--prefix=named'],
                response(f'io\n dalton.dir {dalton}\nend\n', ' seed dalton\n'))
    assert named.returncode == 0, named.stdout + named.stderr
    assert 'Start: excited-full, from the seed in seeds/response/excited-full' in named.stdout, \
        named.stdout + named.stderr
    assert 'Ignored: seeds/response' not in named.stdout, named.stdout
    lineage = record(work / 'named', 'states/response/excited-full')['lineage']
    assert lineage['guess']['seed'] == 'seeds/response/excited-full' and lineage['guess']['kind'] == 'dalton', lineage
    after = record(work / 'named', 'seeds/response/excited-full')
    assert after['details']['writer'] == 'seed_from_dalton', after['details']
print('madqc seed contract passed')
