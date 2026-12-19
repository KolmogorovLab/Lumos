#!/usr/bin/env python3
"""
phase_somatic_mutations.py

Given a VCF of somatic mutations and a haplotagged BAM, produce a TSV with
per-variant haplotype phase assignment and coverage — equivalent to the
phasing_data/*.tsv files that add_hp_coverage.py and add_ref_alt.py produce
from pre-phased input — or, with --out-vcf, a phased copy of the input VCF
instead of the TSV.

Output TSV columns
------------------
  CHR            chromosome
  POSITION       1-based position
  REF            reference allele (from VCF)
  ALT            first alternate allele (from VCF)
  TOTAL_COVERAGE total reads at position (passing filters)
  HP_COUNTS      HP1/HP2/HP0 counts of ALT-supporting reads
  HP_ASSIGNMENT  HP1 | HP2 | BOTH | AMBIGUOUS | UNPHASED
  BAM_HP_COV     HP1/HP2/HP0 total coverage at position
  PS             majority phase set (PS tag) of phased ALT reads, or '.'

Downstream scripts use only HP1/HP2; every other status is treated as
unphased.

Phase assignment
----------------
With a1, a2 = ALT reads tagged HP1, HP2 and t1, t2 = all reads tagged HP1, HP2:

  UNPHASED   a1 + a2 < --min-alt-reads
  BOTH       a1 >= --min-alt-reads and a2 >= --min-alt-reads, and
             a1/t1 >= --min-hp-vaf and a2/t2 >= --min-hp-vaf
             (ALT on both haplotypes, e.g. a somatic SNV that predates
             LOH/duplication, or a germline variant that escaped filtering)
  HP1 / HP2  the majority haplotype carries >= --min-hp-frac of a1 + a2
  AMBIGUOUS  otherwise (ALT reads split between haplotypes)

HP0 (untagged) reads never count toward the assignment.

The old behaviour (strict majority, ties -> unphased) is reproduced with
  --min-alt-reads 1 --min-hp-frac 0 --min-hp-vaf 2

Phased VCF (--out-vcf)
----------------------
Every input record is written. Records that are not processed (non-PASS,
indels without --include-indels) are copied byte-for-byte.

With --drop-non-pass, records whose FILTER is neither PASS nor '.' are omitted
instead of copied, making the output equivalent to having piped the input
through `bcftools view -f PASS` first. PASS records the phaser skips (indels,
by default) are still copied through, so the flag removes only what the FILTER
column rejects. This lets a caller hand over a full gVCF -- DeepSomatic's
ds.merged.vcf.gz is ~12M records of which ~90k are PASS -- without needing a
separate filtering step upstream. Processed records
get INFO HP_ALT, HP_COV, PHASE_STATUS, and in the sample column -- the VCF's
only one, or --sample to choose among several, an error otherwise:
  HP1 -> GT 1|0, HP2 -> GT 0|1, BOTH -> GT 1|1, plus PS ('.' if the BAM
  has no PS tags);
  anything else -> the original GT made unphased ('0/1' if missing).
Allele 1 is the first ALT. Writes BGZF when the name ends in .gz.

Only PASS variants are processed by default (--all-variants to override).
Multi-allelic records use the first ALT allele.
Non-SNV records (indels, MNVs) are skipped by default (--include-indels to
keep them; HP_COUNTS will be 0/0/0 because ALT-read counting is not done for
non-SNV alleles, so they are always UNPHASED).

Usage
-----
  python phase_somatic_mutations.py somatic.vcf tumour.bam -o phasing.tsv
  python phase_somatic_mutations.py somatic.vcf.gz tumour.bam \\
      --sample TUMOR --out-vcf somatic.phased.vcf.gz
"""

import argparse
import gzip
import multiprocessing as mp
import sys
from collections import Counter

import pysam


# ── VCF I/O ───────────────────────────────────────────────────────────────────

def open_text(path):
    if path.endswith('.gz') or path.endswith('.bgz'):
        return gzip.open(path, 'rt')
    return open(path)


class TextWriter:
    """Plain or BGZF text output, chosen by file extension."""
    def __init__(self, path):
        if path.endswith('.gz') or path.endswith('.bgz'):
            self.fh = pysam.BGZFile(path, 'wb')
            self.binary = True
        else:
            self.fh = open(path, 'w')
            self.binary = False

    def write(self, s):
        self.fh.write(s.encode() if self.binary else s)

    def close(self):
        self.fh.close()


def is_selected(parts, pass_only, include_indels):
    """True if a split VCF record should be phased."""
    if len(parts) < 8:
        return False
    ref, alt_field, filt = parts[3], parts[4], parts[6]
    if pass_only and filt not in ('PASS', '.'):
        return False
    alt = alt_field.split(',')[0]
    if alt in ('.', '*') or alt.startswith('<'):
        return False
    if not include_indels and (len(ref) != 1 or len(alt) != 1):
        return False
    return True


NEW_INFO = [
    '##INFO=<ID=HP_ALT,Number=3,Type=Integer,Description="ALT-supporting reads tagged HP1,HP2,untagged (phase_somatic_mutations.py)">',
    '##INFO=<ID=HP_COV,Number=3,Type=Integer,Description="All reads tagged HP1,HP2,untagged (phase_somatic_mutations.py)">',
    '##INFO=<ID=PHASE_STATUS,Number=1,Type=String,Description="HP1|HP2|BOTH|AMBIGUOUS|UNPHASED (phase_somatic_mutations.py)">',
]
NEW_INFO_IDS = ('HP_ALT', 'HP_COV', 'PHASE_STATUS')
NEW_FORMAT = {
    'GT': '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    'PS': '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
}


def build_header(meta_lines, chrom_line, cmdline):
    """Add our INFO/FORMAT definitions (replacing same-ID INFO lines)."""
    out = []
    have_fmt = set()
    for ln in meta_lines:
        if any(ln.startswith(f'##INFO=<ID={i},') for i in NEW_INFO_IDS):
            continue
        for fid in NEW_FORMAT:
            if ln.startswith(f'##FORMAT=<ID={fid},'):
                have_fmt.add(fid)
        out.append(ln)
    out.extend(NEW_INFO)
    out.extend(v for k, v in NEW_FORMAT.items() if k not in have_fmt)
    out.append(f'##phase_somatic_mutationsCommand={cmdline}')
    out.append(chrom_line)
    return out


def update_info(info, fields):
    kept = [] if info == '.' else [
        kv for kv in info.split(';') if kv.split('=', 1)[0] not in NEW_INFO_IDS]
    return ';'.join(kept + fields)


def update_sample(parts, sample_col, status, ps):
    """Set GT (and PS) in parts[sample_col]; keep other samples consistent."""
    n_samples = len(parts) - 9
    keys = [] if parts[8] == '.' else parts[8].split(':')
    samples = []
    for s in parts[9:]:
        vals = [] if s == '.' else s.split(':')
        vals += ['.'] * (len(keys) - len(vals))
        samples.append(vals)
    if 'GT' not in keys:                        # GT must be first
        keys.insert(0, 'GT')
        for vals in samples:
            vals.insert(0, '.')
    if 'PS' not in keys:
        keys.append('PS')
        for vals in samples:
            vals.append('.')
    gi, pi = keys.index('GT'), keys.index('PS')

    target = samples[sample_col - 9]
    if status == 'HP1':
        target[gi], target[pi] = '1|0', ps
    elif status == 'HP2':
        target[gi], target[pi] = '0|1', ps
    elif status == 'BOTH':
        target[gi], target[pi] = '1|1', ps
    else:
        old = target[gi]
        target[gi] = '0/1' if old in ('.', './.', '.|.') else old.replace('|', '/')
        target[pi] = '.'

    assert len(samples) == n_samples
    parts[8] = ':'.join(keys)
    for j, vals in enumerate(samples):
        parts[9 + j] = ':'.join(vals)


# ── BAM pileup ────────────────────────────────────────────────────────────────

def query_position(bam, chrom, pos1, alt_base,
                   min_mapq, skip_dup, skip_secondary):
    """
    Count reads at a single 1-based SNV position, stratified by HP tag.

    Returns:
      hp_alt  {0,1,2: n}  — ALT-supporting reads by haplotype
      hp_tot  {0,1,2: n}  — all reads at position by haplotype
      total               — total reads passing filters
      ps                  — majority PS tag of HP1/HP2 ALT reads, or '.'
    """
    hp_alt = {0: 0, 1: 0, 2: 0}
    hp_tot = {0: 0, 1: 0, 2: 0}
    total  = 0
    ps_counts = Counter()

    try:
        for col in bam.pileup(chrom, pos1 - 1, pos1,
                              min_mapping_quality=min_mapq,
                              ignore_overlaps=False,
                              truncate=True):
            if col.reference_pos != pos1 - 1:
                continue
            for pu in col.pileups:
                if pu.is_del or pu.is_refskip:
                    continue
                aln = pu.alignment
                if skip_dup and aln.is_duplicate:
                    continue
                if skip_secondary and (aln.is_secondary or aln.is_supplementary):
                    continue
                total += 1
                try:
                    hp = int(aln.get_tag('HP'))
                    if hp not in (1, 2):
                        hp = 0
                except KeyError:
                    hp = 0
                hp_tot[hp] += 1
                if (pu.query_position is not None
                        and aln.query_sequence[pu.query_position].upper() == alt_base):
                    hp_alt[hp] += 1
                    if hp and aln.has_tag('PS'):
                        ps_counts[aln.get_tag('PS')] += 1
    except (ValueError, KeyError):
        pass  # contig absent from BAM → return zeros

    ps = str(ps_counts.most_common(1)[0][0]) if ps_counts else '.'
    return hp_alt, hp_tot, total, ps


# ── parallel BAM queries ──────────────────────────────────────────────────────

CHUNK_SIZE = 500    # variants per worker task

_worker = {}


def _init_worker(bam_path, min_mapq, skip_dup, skip_secondary):
    _worker['bam'] = pysam.AlignmentFile(bam_path, 'rb')
    _worker['opts'] = (min_mapq, skip_dup, skip_secondary)


def _query_chunk(chunk):
    bam, opts = _worker['bam'], _worker['opts']
    return [query_position(bam, chrom, pos1, alt_base, *opts)
            for chrom, pos1, alt_base in chunk]


def query_all(tasks, bam_path, threads, min_mapq, skip_dup, skip_secondary):
    """
    Run query_position for every (chrom, pos1, alt_base) in `tasks`, using
    `threads` worker processes (each with its own BAM handle). Results are
    returned in input order.
    """
    n = len(tasks)
    chunks = [tasks[k:k + CHUNK_SIZE] for k in range(0, n, CHUNK_SIZE)]
    init_args = (bam_path, min_mapq, skip_dup, skip_secondary)
    results = []

    def collect(chunk_results):
        for res in chunk_results:
            results.extend(res)
            print(f'  {len(results):,} / {n:,}', file=sys.stderr, end='\r')

    if threads <= 1:
        _init_worker(*init_args)
        collect(_query_chunk(c) for c in chunks)
        _worker['bam'].close()
    else:
        with mp.Pool(threads, initializer=_init_worker,
                     initargs=init_args) as pool:
            collect(pool.imap(_query_chunk, chunks))
    print(f'  {len(results):,} / {n:,}', file=sys.stderr)
    return results


# ── phase assignment ──────────────────────────────────────────────────────────

def assign_hp(a1, a2, t1, t2, min_alt_reads, min_hp_frac, min_hp_vaf):
    if a1 + a2 < min_alt_reads:
        return 'UNPHASED'
    if (a1 >= min_alt_reads and a2 >= min_alt_reads
            and a1 / max(t1, 1) >= min_hp_vaf
            and a2 / max(t2, 1) >= min_hp_vaf):
        return 'BOTH'
    frac = max(a1, a2) / (a1 + a2)
    if a1 > a2 and frac >= min_hp_frac:
        return 'HP1'
    if a2 > a1 and frac >= min_hp_frac:
        return 'HP2'
    return 'AMBIGUOUS'


# ── main ──────────────────────────────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(
        description='Phase somatic mutations from a VCF using a haplotagged BAM.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('vcf',         help='Somatic VCF file (plain or .gz)')
    p.add_argument('bam',         help='Haplotagged, indexed BAM file')
    p.add_argument('-o', '--output', default=None,
                   help='Output TSV (default: stdout)')
    p.add_argument('--out-vcf', default=None,
                   help='Write a phased copy of the input VCF instead of the '
                        'TSV (BGZF-compressed if the name ends in .gz)')
    p.add_argument('--sample', default=None,
                   help='VCF sample column to receive GT/PS (default: the '
                        'only sample column; an error if the VCF has several)')
    p.add_argument('--all-variants', action='store_true',
                   help='Include non-PASS variants (default: PASS only)')
    p.add_argument('--drop-non-pass', action='store_true',
                   help='With --out-vcf, omit non-PASS records instead of '
                        'copying them through (equivalent to piping the input '
                        'through `bcftools view -f PASS`)')
    p.add_argument('--include-indels', action='store_true',
                   help='Include indel/MNV records (HP_COUNTS set to 0/0/0 '
                        'as ALT-read counting is not done for non-SNV alleles)')
    p.add_argument('--min-alt-reads', type=int, default=3,
                   help='Minimum HP-tagged ALT reads to phase a variant '
                        '(also the minimum per haplotype for BOTH)')
    p.add_argument('--min-hp-frac', type=float, default=0.7,
                   help='Minimum fraction of HP-tagged ALT reads on the '
                        'majority haplotype for HP1/HP2')
    p.add_argument('--min-hp-vaf', type=float, default=0.2,
                   help='Minimum ALT fraction on each haplotype for BOTH')
    p.add_argument('-t', '--threads', type=int, default=1,
                   help='Worker processes for BAM queries')
    p.add_argument('--min-mapq',  type=int, default=20,
                   help='Minimum mapping quality')
    p.add_argument('--keep-dup',  action='store_true',
                   help='Count duplicate-flagged reads (default: skip)')
    p.add_argument('--keep-secondary', action='store_true',
                   help='Count secondary/supplementary alignments (default: skip)')
    args = p.parse_args()
    if args.output and args.out_vcf:
        p.error('-o/--output and --out-vcf are mutually exclusive '
                '(--out-vcf writes only the VCF)')
    return args


def main():
    args = parse_args()
    pass_only = not args.all_variants

    # Pass 1: header, and the sites to process
    meta, chrom_line, tasks = [], None, []
    with open_text(args.vcf) as fh:
        for line in fh:
            if line.startswith('##'):
                meta.append(line.rstrip('\n'))
                continue
            if line.startswith('#'):
                chrom_line = line.rstrip('\n')
                continue
            parts = line.rstrip('\n').split('\t')
            if is_selected(parts, pass_only, args.include_indels):
                ref, alt = parts[3], parts[4].split(',')[0].upper()
                # alt_base='' never matches → coverage only for indels
                is_snv = (len(ref) == 1 and len(alt) == 1)
                tasks.append((parts[0], int(parts[1]), alt if is_snv else ''))
    if chrom_line is None:
        sys.exit(f'Error: no #CHROM header line in {args.vcf}')
    n = len(tasks)
    print(f'  {n:,} variants to process', file=sys.stderr)

    # Sample column for GT/PS
    header_cols = chrom_line.lstrip('#').split('\t')
    sample_names = header_cols[9:]
    sample_col = None
    if args.sample:
        if args.sample not in sample_names:
            sys.exit(f'Error: sample {args.sample!r} not in VCF '
                     f'(samples: {", ".join(sample_names) or "none"})')
        sample_col = 9 + sample_names.index(args.sample)
    elif len(sample_names) > 1:
        # Refuse to guess. A somatic VCF carries the one tumour sample, so more
        # than one column means this is not the file the caller thinks it is -
        # and picking the wrong one would silently phase the wrong sample.
        sys.exit(f'Error: {args.vcf} has {len(sample_names)} sample columns '
                 f'({", ".join(sample_names)}); expected one. '
                 f'Use --sample to choose explicitly.')
    elif sample_names:
        sample_col = 9
    if args.out_vcf:
        if sample_col is None:
            print('  Warning: VCF has no sample columns; '
                  'writing INFO annotations only', file=sys.stderr)
        else:
            print(f'  GT/PS written to sample {header_cols[sample_col]}',
                  file=sys.stderr)

    results = query_all(tasks, args.bam, args.threads, args.min_mapq,
                        skip_dup=not args.keep_dup,
                        skip_secondary=not args.keep_secondary)

    out = vcf_out = None
    if not args.out_vcf:
        out = open(args.output, 'w') if args.output else sys.stdout
        out.write('\t'.join(['CHR', 'POSITION', 'REF', 'ALT', 'TOTAL_COVERAGE',
                             'HP_COUNTS', 'HP_ASSIGNMENT', 'BAM_HP_COV',
                             'PS']) + '\n')
    else:
        vcf_out = TextWriter(args.out_vcf)
        for ln in build_header(meta, chrom_line, ' '.join(sys.argv)):
            vcf_out.write(ln + '\n')

    # Pass 2: assign phase and write, in input order
    status_counts = Counter()
    results_iter = iter(results)
    with open_text(args.vcf) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            # Computed before the is_selected branch so the two filters stay
            # independent: --drop-non-pass removes non-PASS records only, and
            # never a PASS record the phaser merely skipped (an indel, say),
            # which is what `bcftools view -f PASS` would also have kept.
            drop = args.drop_non_pass and len(parts) > 6 \
                   and parts[6] not in ('PASS', '.')
            if not is_selected(parts, pass_only, args.include_indels):
                if vcf_out and not drop:
                    vcf_out.write(line if line.endswith('\n') else line + '\n')
                continue

            chrom, pos1 = parts[0], int(parts[1])
            ref, alt = parts[3].upper(), parts[4].split(',')[0].upper()
            hp_alt, hp_tot, total, ps = next(results_iter)
            # Consume the result first: under --all-variants a selected record
            # can be non-PASS, and skipping it earlier would desync the iterator.
            if drop:
                continue
            a1, a2, a0 = hp_alt[1], hp_alt[2], hp_alt[0]
            t1, t2, t0 = hp_tot[1], hp_tot[2], hp_tot[0]

            status = assign_hp(a1, a2, t1, t2, args.min_alt_reads,
                               args.min_hp_frac, args.min_hp_vaf)
            status_counts[status] += 1

            if out:
                out.write('\t'.join([
                    chrom, str(pos1), ref, alt, str(total),
                    f'{a1}/{a2}/{a0}', status, f'{t1}/{t2}/{t0}', ps,
                ]) + '\n')
            else:
                info = [f'HP_ALT={a1},{a2},{a0}', f'HP_COV={t1},{t2},{t0}',
                        f'PHASE_STATUS={status}']
                parts[7] = update_info(parts[7], info)
                if sample_col is not None:
                    update_sample(parts, sample_col, status, ps)
                vcf_out.write('\t'.join(parts) + '\n')

    for s in ('HP1', 'HP2', 'BOTH', 'AMBIGUOUS', 'UNPHASED'):
        if status_counts[s]:
            print(f'  {s:<10} {status_counts[s]:,}', file=sys.stderr)

    if args.output:
        out.close()
        print(f'Saved → {args.output}', file=sys.stderr)
    if vcf_out:
        vcf_out.close()
        print(f'Saved → {args.out_vcf}', file=sys.stderr)


if __name__ == '__main__':
    main()
