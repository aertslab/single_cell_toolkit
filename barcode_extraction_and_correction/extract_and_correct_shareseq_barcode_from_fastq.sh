#!/bin/bash
#
# Copyright (C) 2020-2026 - Gert Hulselmans
#
# Purpose:
#   Read SHARE-seq (ATAC or RNA) index 1 FASTQ file with raw barcode reads and
#   correct them according to the provided whitelist.
#
#   For each FASTQ record, return:
#     - read name
#     - raw barcode sequences (CR:Z:bc_raw_seq)
#     - raw barcode qualities (CY:Z:bc_raw_qual)
#     - corrected barcode sequences (CB:z:bc_name-bc_suffix)
#       (if raw barcode sequence was correctable.)


set -e
set -o pipefail


CODON_RUN_DEFAULT_CMD="codon run -plugin seq -release";
CODON_RUN_CMD="${CODON_RUN_CMD:-${CODON_RUN_DEFAULT_CMD}}";



extract_and_correct_shareseq_barcode_from_fastq () {
    local shareseq_bc_whitelist_filename="${1}";
    local fastq_with_raw_bc_filename="${2}";
    local corrected_bc_filename="${3}";
    local bc_suffix="${4:-1}";
    local max_mismatches="${5:-1}";
    local min_frac_bcs_to_find="${6:-0.5}";
    local max_spacer_mismatches_frac="${7:-0.25}";

    if [ ${#@} -lt 3 ] ; then
        printf 'Usage:\n';
        printf '    extract_and_correct_shareseq_barcode_from_fastq \\\n';
        printf '        shareseq_bc_whitelist_file fastq_with_raw_bc_file corrected_bc_file \\\n';
        printf '        [bc_suffix] [max_mismatches] [min_frac_bcs_to_find] \\\n';
        printf '        [max_spacer_mismatches_frac]\n\n';
        printf 'Purpose:\n';
        printf '    Read index 1 FASTQ file with raw SHARE-seq (ATAC or RNA) barcode reads and\n';
        printf '    correct them according to the provided whitelist.\n\n';
        printf '    Index 1 read layout (99bp, with N the 8bp barcode parts):\n';
        printf '      TCGGACGATCATGGGNNNNNNNNCAAGTATGCAGCGCGCTCAAGCACGTGGATNNNNNNNN\n';
        printf '      AGTCGTACGCCGATGCGAAACATCGGCCACNNNNNNNN\n\n';
        printf '    For each FASTQ record, return:\n';
        printf '      - read name\n';
        printf '      - raw barcode sequences (CR:Z:bc_raw_seq)\n';
        printf '      - raw barcode qualities (CY:Z:bc_raw_qual)\n';
        printf '      - corrected barcode sequences (CB:z:bc_name-bc_suffix)\n';
        printf '        with bc_name the barcode name of the corrected barcode sequence\n';
        printf '        (if raw barcode sequence was correctable.)\n\n';
        printf 'Arguments:\n';
        printf '    shareseq_bc_whitelist_file:\n';
        printf '        File with SHARE-seq barcode whitelist to use to correct raw barcode sequences.\n';
        printf '        TSV file without header with 5 columns: barcode name, full barcode (24bp),\n';
        printf '        barcode part 1 (8bp), barcode part 2 (8bp) and barcode part 3 (8bp).\n';
        printf '        Barcode name is written as corrected barcode (CB:Z:bc_name-bc_suffix).\n';
        printf '    fastq_with_raw_bc_file:\n';
        printf '        FASTQ index 1 file with raw barcode reads to correct.\n';
        printf '    corrected_bc_file:\n';
        printf '        Output file with read name, raw barcode sequence, raw barcode quality\n';
        printf '        and corrected barcode name (if correctable) for each FASTQ record\n';
        printf '        in FASTQ index 1 file.\n';
        printf '    bc_suffix:\n';
        printf '        Barcode suffix to add after corrected barcode name.\n';
        printf '        Default: "1"\n';
        printf '    max_mismatches\n';
        printf '        Maximum amount of mismatches allowed between each raw barcode part and\n';
        printf '        whitelist.\n';
        printf '        Default: 1\n';
        printf '    min_frac_bcs_to_find\n';
        printf '        Minimum fraction of reads that need to have a barcode that matches the\n';
        printf '        whitelist.\n';
        printf '        Default: 0.5\n';
        printf '    max_spacer_mismatches_frac\n';
        printf '        Maximum fraction of mismatches allowed between each spacer in the read\n';
        printf '        and the expected spacer sequence (Ns are not counted as mismatches).\n';
        printf '        Default: 0.25\n';
        return 1;
    fi

    if [ ! -e "${shareseq_bc_whitelist_filename}" ] ; then
        printf 'Error: SHARE-seq barcode whitelist file "%s" could not be found.\n' "${shareseq_bc_whitelist_filename}" >&2;
        return 1;
    fi

    if [ ! -e "${fastq_with_raw_bc_filename}" ] ; then
        printf 'Error: FASTQ file with raw barcodes "%s" could not be found.\n' "${fastq_with_raw_bc_filename}" >&2;
        return 1;
    fi


    if ! type "${CODON_RUN_CMD%% *}" > /dev/null 2>&1 ; then
        printf 'Error: "%s" not found or executable.\n' "${CODON_RUN_CMD%% *}";
        return 1;
    fi

    if ! type zstd > /dev/null 2>&1 ; then
        printf 'Error: "zstd" not found or executable.\n';
        return 1;
    fi


    local first_line='';

    # Read first line from barcode whitelist file.
    if [ "${shareseq_bc_whitelist_filename%.gz}" == "${shareseq_bc_whitelist_filename}" ] ; then
        # Uncompressed file.
        read -r first_line < "${shareseq_bc_whitelist_filename}";
    else
        # Unset pipefail.
        set +o pipefail

        # Gzip compressed file.
        first_line=$(gzip -c -d "${shareseq_bc_whitelist_filename}" | head -n 1);

        # Set pipefail.
        set -o pipefail
    fi

    # Split first line in columns:
    #   1) barcode name, 2) full barcode (24bp), 3) barcode part 1 (8bp),
    #   4) barcode part 2 (8bp) and 5) barcode part 3 (8bp).
    local -a columns;
    IFS=$'\t' read -r -a columns <<< "${first_line}";

    if [ ${#columns[@]} -lt 5 ] ; then
        printf 'Error: The first line of "%s" does not contain 5 columns.\n' "${shareseq_bc_whitelist_filename}" >&2;
        return 1;
    fi

    local -i column_idx;
    local -i expected_bc_length;
    local barcode='';

    # Check if the full barcode (column 2) is 24bp and the barcode parts (column 3, 4
    # and 5) are 8bp and only contain ACGT and no other characters.
    for column_idx in 1 2 3 4 ; do
        case "${column_idx}" in
            1)
                # Full barcode.
                expected_bc_length=24;;
            *)
                # Barcode parts.
                expected_bc_length=8;;
        esac

        barcode="${columns[${column_idx}]}";

        if [[ ${#barcode} -ne ${expected_bc_length} || "${barcode}" != "${barcode//[^ACGT]/}" ]] ; then
            printf 'Error: Column %d of the first line of "%s" does not contain a valid %dbp barcode: "%s".\n' \
                $((column_idx + 1)) \
                "${shareseq_bc_whitelist_filename}" \
                ${expected_bc_length} \
                "${barcode}" \
                >&2;
            return 1;
        fi
    done

    # Get script dir.
    local script_dir="$(cd $(dirname "${BASH_SOURCE}") && pwd)";

    # Extract and correct SHARE-seq barcodes in index 1 FASTQ file:
    ${CODON_RUN_CMD} \
        "${script_dir}/extract_and_correct_shareseq_barcode_from_fastq.codon" \
            "${shareseq_bc_whitelist_filename}" \
            "${fastq_with_raw_bc_filename}" \
            "/dev/stdout" \
            "${corrected_bc_filename%.zst}.corrected_bc_stats.tsv" \
            "${bc_suffix}" \
            "${max_mismatches}" \
            "${min_frac_bcs_to_find}" \
            "${max_spacer_mismatches_frac}" \
      | zstd -6 -T4 -q -f -o "${corrected_bc_filename%.zst}.zst";
}



extract_and_correct_shareseq_barcode_from_fastq "${@}";
