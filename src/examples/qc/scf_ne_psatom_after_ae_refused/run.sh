#!/bin/sh
# An all-electron ground state is saved, then a psNe run under the same prefix
# must be refused: it may not reuse the all-electron state.
${MADQC:-madqc} --wf=scf --prefix=scf_ne_psatom_after_ae_refused scf_ne_ae.in || exit 1
exec ${MADQC:-madqc} --wf=scf --prefix=scf_ne_psatom_after_ae_refused scf_ne_psatom.in
