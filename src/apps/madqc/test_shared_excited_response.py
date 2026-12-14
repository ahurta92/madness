#!/usr/bin/env python3
"""An excited-state set across launches of one run folder: reuse, tighten,
add a root, reuse again. Loose gates test the wiring, not excitation accuracy.

The set is one node, states/response/excited-<model>/; the record in its
archive (archive/record.cbor) holds the roots and the measurements a restart
needs, and `madqc --states --json` shows it. A launch that reuses the set
leaves that record byte for byte as it was."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

p = argparse.ArgumentParser()
p.add_argument('--binary', required=True)
p.add_argument('--full', action='store_true', help='RPA instead of TDA')
p.add_argument('--ranks', type=int, default=1)
p.add_argument('--mpiexec', default='mpiexec')
a = p.parse_args()
work = Path(tempfile.mkdtemp(prefix='shared-excited-'))
print('artifacts:', work, flush=True)
(work / 'input.in').write_text(f'''dft
 xc hf
 localize canon
 protocol [1e-4,1e-5]
 l 30
 maxiter 1
 convergence.bsh_residual 1000
 convergence.density_change 1000
 convergence.energy_change 1000
end
response
 properties [polarizability]
 dipole.directions z
 dipole.frequencies [0.0]
 excited.tda {str(not a.full).lower()}
 excited.num_states 2
 freq.maxiter 1
 excited.maxiter 1
 convergence.bsh_residual 1000
 convergence.density_change 1000
 convergence.energy_change 1000
end
molecule
 units angstrom
 no_orient true
 H 0 0 -0.37
 H 0 0 0.37
end
''')
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', OMPI_MCA_hwloc_base_binding_policy='none')
env.setdefault('MAD_NUM_THREADS', '2')
launch = [] if a.ranks == 1 else [a.mpiexec, '-n', str(a.ranks)]
cmd = launch + [str(Path(a.binary).resolve()), 'input.in', '--wf=response', '--prefix=run']
root = work / 'run'
node = 'excited-' + ('full' if a.full else 'tda')
record_file = root / 'states/response' / node / 'archive/record.cbor'
final = {'threshold': 1e-5, 'k': 8}
change_metrics = ['energy_change', 'density_change', 'kinetic_change']


def run(label, options='', success=True):
    r = subprocess.run(cmd + (['--response=' + options] if options else []), cwd=work, env=env,
                       capture_output=True, text=True, timeout=600)
    (work / f'{label}.log').write_text(r.stdout + r.stderr)
    assert (r.returncode == 0) == success, (label, r.returncode, r.stdout[-4500:], r.stderr)
    return r


def response():
    results = json.loads((root / 'results.json').read_text())
    return next(c for c in results['calculations'] if c['calculation_id'] == 'response')


def saved():
    return record_file.read_bytes()


def overview_record():
    """The set's record, as the read-only overview shows it."""
    r = subprocess.run([str(Path(a.binary).resolve()), '--states=' + str(root), '--json'], cwd=work, env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, (r.stdout, r.stderr)
    states = json.loads(r.stdout)['states']
    entry = next(e for e in states if e['state'] == 'states/response/' + node)
    assert entry['status'] == 'saved', entry
    return entry['record']


def check_set(n_roots, updates):
    """The saved set at the final protocol with n_roots roots, solved this launch,
    `updates` updates at that protocol, and every change metric measured (each
    root has a predecessor)."""
    record = overview_record()
    assert record['kind'] == 'excited_set', record['kind']
    assert record['level_finished'], record
    assert record['details']['n_roots'] == n_roots, record['details']
    metrics = response()['state_metrics'][node]
    assert metrics['protocol'] == final, metrics['protocol']
    assert not metrics['reused'], metrics
    assert metrics['updates'] == updates, metrics
    assert sorted(metrics['subjects']) == [f'es_root_{i:04d}' for i in range(n_roots)], metrics['subjects']
    for subject, record in metrics['subjects'].items():
        for metric in change_metrics:
            assert metric in record['values'] and metric not in record['availability'], (subject, metric, record)


def check_reused(before):
    assert saved() == before, 'a reusing launch rewrote ' + str(record_file)
    metrics = response()['state_metrics'][node]
    assert metrics['reused'] and metrics['status'] == 'complete', metrics


run('initial')
check_set(2, 1)
assert response()['run']['stop_reason'] == 'complete', response()['run']
first = saved()

run('reuse')
check_reused(first)

# A gate no state can pass: one more update at the final protocol, then a
# non-zero exit.
run('tighten', 'convergence.bsh_residual=0;freq.maxiter=1;excited.maxiter=1', success=False)
metrics = response()['state_metrics'][node]
assert metrics['updates'] == 2 and metrics['status'] == 'unconverged', metrics
assert response()['run']['stop_reason'] != 'complete', response()['run']

# Adding a root: the set is extended at the final protocol, and the added root
# needs one update before its energy change can be judged.
run('add-root', 'excited.num_states=3')
check_set(3, 3)
expanded = saved()

run('expanded-reuse', 'excited.num_states=3')
check_reused(expanded)
roots = response()['properties']['excited_states']['values']
assert [r['root'] for r in roots] == ['es_root_0000', 'es_root_0001', 'es_root_0002'], roots
assert all(r['status'] == 'complete' and r['excitation_energy'] > 0 for r in roots), roots
print('shared excited-state set restart checks passed', flush=True)
