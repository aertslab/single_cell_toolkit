#!/bin/bash
#
# Copyright (C) 2022-2026 - Gert Hulselmans
#
# Purpose:
#   Run codon scripts that require the seq plugin easily:
#     - Codon:
#       - Github: https://github.com/exaloop/codon
#       - Documentation: https://docs.exaloop.io/
#     - Seq plugin:
#       - Github: https://github.com/exaloop/seq
#       - Documentation (before it became a plugin): https://docs.seq-lang.org/
#       - Install seq tarbal under "lib/codon/plugins/" dir of codon.



run_codon_seq_script () {
    if [ ${#@} -lt 1 ] ; then
        printf 'Usage: run_codon_seq_script script.codon [program_args]\n';
        return 1;
    fi

    OMP_NUM_THREADS=4 codon run -plugin seq -release "${@}";
}



run_codon_seq_script "${@}";
