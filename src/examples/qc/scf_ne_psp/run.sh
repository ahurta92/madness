#!/bin/sh
exec ${MADQC:-madqc} --wf=scf scf_ne_psp.in
