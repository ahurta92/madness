#!/usr/bin/env python3
"""A seed in seeds/response/ is used only when the response `seed` names the
source its lineage records. seed_from_dalton writes an excited-state seed
(source dalton) into a run folder; a response run with no `seed` key ignores it
with one line, and one with `seed dalton` starts the set from it."""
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
a = p.parse_args()
dalton = (Path(a.source) / 'src/examples/qc/response_h2o_tpa_seeded/dalton').resolve()
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', OMPI_MCA_hwloc_base_binding_policy='none')
env.setdefault('MAD_NUM_THREADS', '2')
# The ground state need not be converged: only where the response starts is checked.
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
 print_level 0
end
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


def response(extra_io, extra_response):
    return dft + extra_io + f'''response
 requested_properties []
 excited.enable true
 excited.num_states 2
 excited.tda false
 maxiter 1
{extra_response}end
''' + molecule


def run(work, args, text=None):
    if text is not None:
        (work / 'input.in').write_text(text)
    result = subprocess.run(args, cwd=work, env=env, capture_output=True, text=True, timeout=900)
    return result


with tempfile.TemporaryDirectory(prefix='madqc-response-seed-') as scratch:
    work = Path(scratch)
    madqc = str(Path(a.binary).resolve())
    scf = run(work, [madqc, 'input.in', '--wf=scf', '--prefix=run'], dft + molecule)
    assert scf.returncode == 0, scf.stdout + scf.stderr
    tool = run(work, [str(Path(a.tool).resolve()), f'--rspvec={dalton}/RSPVEC', f'--molden={dalton}/molden.inp',
                      '--n-occ=5', '--roots=0,1', '--omegas=0.32186,0.38334', '--run-dir=run', '--full'])
    assert tool.returncode == 0, tool.stdout + tool.stderr
    seed = json.loads((work / 'run/seeds/response/excited-full/description.json').read_text())
    assert seed['kind'] == 'seed' and seed['lineage']['kind'] == 'dalton', seed['lineage']
    assert seed['details']['writer'] == 'seed_from_dalton', seed['details']
    shutil.copytree(work / 'run', work / 'named')
    shutil.move(work / 'run', work / 'unnamed')

    # No `seed` key: the tool-written seed is ignored, with one line.
    unnamed = run(work, [madqc, 'input.in', '--wf=response', '--prefix=unnamed'], response('', ''))
    ignored = ('Ignored: seeds/response/excited-full is a seed from dalton; '
               'to start from it, set `seed dalton` in the response block')
    assert unnamed.stdout.count(ignored) == 1, unnamed.stdout + unnamed.stderr
    assert 'from the seed in seeds/response/excited-full' not in unnamed.stdout, unnamed.stdout
    lineage = json.loads((work / 'unnamed/states/response/excited-full/description.json').read_text())['lineage']
    assert 'guess' not in lineage, lineage

    # `seed dalton`: the set starts from the tool-written seed, left as the tool wrote it.
    named = run(work, [madqc, 'input.in', '--wf=response', '--prefix=named'],
                response(f'io\n dalton.dir {dalton}\nend\n', ' seed dalton\n'))
    assert 'Start: excited-full, from the seed in seeds/response/excited-full' in named.stdout, \
        named.stdout + named.stderr
    assert 'Ignored: seeds/response' not in named.stdout, named.stdout
    lineage = json.loads((work / 'named/states/response/excited-full/description.json').read_text())['lineage']
    assert lineage['guess']['seed'] == 'seeds/response/excited-full' and lineage['guess']['kind'] == 'dalton', lineage
    after = json.loads((work / 'named/seeds/response/excited-full/description.json').read_text())
    assert after['details']['writer'] == 'seed_from_dalton', after['details']
    print('a tool-written seed is ignored without `seed dalton` and used with it')
