"""Biallelic variant filtering, F2 / MutMap+ exact PMF & null simulation, and SNP-index computation."""

from functools import lru_cache
import gzip
import math
import os
import re
import sys

import numpy as np

from mutmap.exec import timestamp

ANN_RE = re.compile(r'(?:^|;)ANN=([^;]+)')
MQ_RE = re.compile(r'(?:^|;)MQ=([0-9]+(?:\.[0-9]+)?)')
MAX_QC_SAMPLES = 200_000
MUTMAP_PLUS_FIXED_ALT_CUTOFF = 0.9

FILTER_REASON_LABELS = (
    ('non_biallelic', 'Non-biallelic / multi-allelic'),
    ('missing_ad', 'Missing AD field'),
    ('not_homozygous', 'Cultivar not homozygous (0/0 or 1/1)'),
    ('monomorphic', 'Zero mutant allele in bulk / monomorphic'),
    ('fixed_alt', 'Fixed ALT in both bulks (MutMap+, >= 0.9)'),
    ('depth', 'Out of depth range (-d/-D)'),
    ('min_snpindex', 'Below --min-SNPindex'),
    ('strand_bias', 'Strand bias (-S)'),
)


def natural_chrom_key(name):
    """Sort key producing natural order (chr1, chr2, ..., chr10) instead of lexicographic."""
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r'(\d+)', str(name))]


def _append_qc_cap(buf, val, seen_count):
    if val is None:
        return
    if len(buf) < MAX_QC_SAMPLES:
        buf.append(val)
    elif seen_count % max(2, seen_count // MAX_QC_SAMPLES) == 0:
        buf[seen_count % MAX_QC_SAMPLES] = val


def _summarize_vals(vals):
    if not vals:
        return {}
    arr = np.asarray(vals, dtype=np.float64)
    p5, p25, med, p75, p95, p99 = np.percentile(arr, [5, 25, 50, 75, 95, 99])
    return {
        'n_sampled': int(arr.size),
        'mean': round(float(arr.mean()), 2),
        'p5': round(float(p5), 2),
        'p25': round(float(p25), 2),
        'median': round(float(med), 2),
        'p75': round(float(p75), 2),
        'p95': round(float(p95), 2),
        'p99': round(float(p99), 2),
    }


def _parse_ad_sum(ad_str):
    parts = ad_str.split(',')
    if len(parts) != 2 or '.' in parts:
        return None
    try:
        return int(parts[0]) + int(parts[1])
    except ValueError:
        return None


class VariantFilter:
    """Strictly biallelic MutMap (or MutMap+ two-bulk) variant filter."""

    def __init__(self, min_depth, max_depth, min_snpindex, strand_bias, mutmap_plus=False):
        self.min_depth = min_depth
        self.max_depth = max_depth
        self.min_snpindex = min_snpindex
        self.strand_bias = strand_bias
        self.mutmap_plus = mutmap_plus

    def filter_genotypes(self, sample1_gt, sample2_ad, sample1_ad=None):
        if self.mutmap_plus:
            wt_ads = (sample1_ad or '').split(',')
            mut_ads = sample2_ad.split(',')
            if len(wt_ads) != 2 or len(mut_ads) != 2:
                return {'type': 'discard', 'reason': 'non_biallelic'}
            if '.' in wt_ads or '.' in mut_ads:
                return {'type': 'discard', 'reason': 'missing_ad'}
            wt_ref, wt_alt = int(wt_ads[0]), int(wt_ads[1])
            mut_ref, mut_alt = int(mut_ads[0]), int(mut_ads[1])
            if (wt_ref == 0 and mut_ref == 0) or (wt_alt == 0 and mut_alt == 0):
                return {'type': 'discard', 'reason': 'monomorphic'}
            return {
                'type': 'keep',
                'wt_ref_AD': wt_ref,
                'wt_alt_AD': wt_alt,
                'bulk_ref_AD': mut_ref,
                'bulk_alt_AD': mut_alt,
            }

        if sample1_gt not in ('0/0', '0|0', '1/1', '1|1'):
            return {'type': 'discard', 'reason': 'not_homozygous'}

        ads = sample2_ad.split(',')
        if len(ads) != 2:
            return {'type': 'discard', 'reason': 'non_biallelic'}
        if '.' in ads:
            return {'type': 'discard', 'reason': 'missing_ad'}

        if sample1_gt in ('0/0', '0|0'):
            ref_ad, alt_ad = int(ads[0]), int(ads[1])
            c_gt = '0/0'
        else:
            ref_ad, alt_ad = int(ads[1]), int(ads[0])
            c_gt = '1/1'

        if alt_ad == 0:
            return {'type': 'discard', 'reason': 'monomorphic'}

        return {
            'type': 'keep',
            'cultivar_GT': c_gt,
            'bulk_ref_AD': ref_ad,
            'bulk_alt_AD': alt_ad,
        }

    def filter_depth(self, record, sample1_ad):
        if self.mutmap_plus:
            wt_depth = record['wt_ref_AD'] + record['wt_alt_AD']
            mut_depth = record['bulk_ref_AD'] + record['bulk_alt_AD']
            record['wt_depth'] = wt_depth
            record['bulk_depth'] = mut_depth
            if not (self.min_depth <= wt_depth <= self.max_depth):
                record['type'] = 'discard'
                record['reason'] = 'depth'
            elif not (self.min_depth <= mut_depth <= self.max_depth):
                record['type'] = 'discard'
                record['reason'] = 'depth'
            return record

        c_ads = sample1_ad.split(',')
        if len(c_ads) != 2 or '.' in c_ads:
            record['type'] = 'discard'
            record['reason'] = 'non_biallelic' if len(c_ads) != 2 else 'missing_ad'
            return record
        c_depth = int(c_ads[0]) + int(c_ads[1])
        b_depth = record['bulk_ref_AD'] + record['bulk_alt_AD']
        record['cultivar_depth'] = c_depth
        record['bulk_depth'] = b_depth

        if not (self.min_depth <= c_depth <= self.max_depth):
            record['type'] = 'discard'
            record['reason'] = 'depth'
        elif not (self.min_depth <= b_depth <= self.max_depth):
            record['type'] = 'discard'
            record['reason'] = 'depth'
        return record

    def filter_index(self, record):
        if self.mutmap_plus:
            wt_idx = record['wt_alt_AD'] / record['wt_depth']
            mut_idx = record['bulk_alt_AD'] / record['bulk_depth']
            record['wt_SNPindex'] = wt_idx
            record['mut_SNPindex'] = mut_idx
            if wt_idx >= MUTMAP_PLUS_FIXED_ALT_CUTOFF and mut_idx >= MUTMAP_PLUS_FIXED_ALT_CUTOFF:
                record['type'] = 'discard'
                record['reason'] = 'fixed_alt'
            elif wt_idx < self.min_snpindex and mut_idx < self.min_snpindex:
                record['type'] = 'discard'
                record['reason'] = 'min_snpindex'
            else:
                record['SNPindex'] = mut_idx - wt_idx
            return record

        snp_idx = record['bulk_alt_AD'] / record['bulk_depth']
        record['SNPindex'] = snp_idx
        if snp_idx < self.min_snpindex:
            record['type'] = 'discard'
            record['reason'] = 'min_snpindex'
        return record

    def filter_strand_bias(self, record, adfr):
        if self.mutmap_plus or self.strand_bias <= 0 or adfr is None:
            return record
        adf_parts = adfr[0].split(',')
        adr_parts = adfr[1].split(',')
        idx = 0 if record['cultivar_GT'] == '0/0' else 1
        if len(adf_parts) <= idx or len(adr_parts) <= idx:
            return record
        if adf_parts[idx] == '.' or adr_parts[idx] == '.':
            return record
        c_adf = int(adf_parts[idx])
        c_adr = int(adr_parts[idx])
        if (c_adf == 0 and c_adr > self.strand_bias) or (c_adr == 0 and c_adf > self.strand_bias):
            record['type'] = 'discard'
            record['reason'] = 'strand_bias'
        return record

    def apply(self, sample1_gt, sample1_ad, sample2_ad, adfr):
        record = self.filter_genotypes(sample1_gt, sample2_ad, sample1_ad=sample1_ad)
        if record['type'] != 'keep':
            return record
        record = self.filter_depth(record, sample1_ad)
        if record['type'] != 'keep':
            return record
        record = self.filter_index(record)
        if record['type'] != 'keep':
            return record
        return self.filter_strand_bias(record, adfr)


VALID_NULL_METHODS = ('exact', 'sim')


@lru_cache(maxsize=512)
def _log_factorial_array(n):
    return np.array([math.lgamma(i + 1) for i in range(n + 1)], dtype=np.float64)


def _log_comb_vec(n):
    k = np.arange(n + 1, dtype=np.int64)
    lg = _log_factorial_array(n)
    return lg[n] - lg[k] - lg[n - k]


@lru_cache(maxsize=1024)
def _stage1_f2_allele_pmf(n_bulk):
    """Exact Bin(2*n_bulk, 0.5) allele frequency grid and PMF for an F2 bulk."""
    m = 2 * int(n_bulk)
    k = np.arange(m + 1, dtype=np.int64)
    pk = np.exp(_log_comb_vec(m) - m * math.log(2.0))
    pk /= pk.sum()
    return k / float(m), pk


@lru_cache(maxsize=16384)
def _exact_f2_bulk_pmf(depth, n_bulk):
    """Exact Binomial-mixture read-count PMF over x=0..depth for an F2 bulk."""
    depth = int(depth)
    f, pk = _stage1_f2_allele_pmf(int(n_bulk))
    x = np.arange(depth + 1, dtype=np.int64)[:, None]
    lc_d = _log_comb_vec(depth)[:, None]
    out = np.zeros(depth + 1, dtype=np.float64)
    if np.any(f == 0.0):
        out[0] += float(pk[f == 0.0].sum())
    if np.any(f == 1.0):
        out[depth] += float(pk[f == 1.0].sum())
    mid = (f > 0.0) & (f < 1.0)
    if np.any(mid):
        fm = f[mid][None, :]
        pkm = pk[mid]
        log_b = lc_d + x * np.log(fm) + (depth - x) * np.log(1.0 - fm)
        out += np.exp(log_b) @ pkm
    out /= out.sum()
    return out


def _weighted_quantile(values, probs, quantiles=(0.99, 0.95)):
    """Compute discrete weighted quantiles from probability mass values."""
    if len(values) == 0 or len(probs) == 0:
        raise ValueError('Empty distribution for quantile computation.')
    total = float(probs.sum())
    if not math.isfinite(total) or total <= 0.0:
        raise ValueError('Zero probability mass under filtering constraints.')
    probs = probs / total
    order = np.argsort(values, kind='mergesort')
    v_sorted = values[order]
    cdf = np.cumsum(probs[order])
    res = []
    for q in quantiles:
        idx = min(int(np.searchsorted(cdf, q - 1e-12, side='left')), len(v_sorted) - 1)
        res.append(float(v_sorted[idx]))
    return tuple(res)


def exact_f2_depth(depth, n_bulk, min_snpindex):
    """Exact analytical F2 bulk null threshold (p99, p95) conditioned on polymorphic x>0 and s>=min_snpindex."""
    depth = int(depth)
    q = _exact_f2_bulk_pmf(depth, n_bulk)
    x = np.arange(depth + 1, dtype=np.int64)
    s = x.astype(np.float64) / float(depth)
    mask = (x > 0) & (s >= min_snpindex)
    if not np.any(mask) or float(q[mask].sum()) <= 0.0:
        raise ValueError(
            'Exact null distribution has zero probability mass for depth={} '
            'with --min-SNPindex {}. Please lower --min-SNPindex.'.format(depth, min_snpindex)
        )
    return _weighted_quantile(s[mask], q[mask], (0.99, 0.95))


def exact_mutmap_plus_pair(wt_depth, mut_depth, n_wt_bulk, n_mut_bulk, min_snpindex):
    """Exact analytical two-bulk F2 null threshold (p99, p95) for MutMap+ |s2 - s1|."""
    d1, d2 = int(wt_depth), int(mut_depth)
    q1 = _exact_f2_bulk_pmf(d1, n_wt_bulk)
    q2 = _exact_f2_bulk_pmf(d2, n_mut_bulk)
    x1 = np.arange(d1 + 1, dtype=np.int64)[:, None]
    x2 = np.arange(d2 + 1, dtype=np.int64)[None, :]
    s1 = x1.astype(np.float64) / float(d1)
    s2 = x2.astype(np.float64) / float(d2)
    joint = np.outer(q1, q2)
    mask = (
        ((s1 >= min_snpindex) | (s2 >= min_snpindex))
        & ~((x1 == 0) & (x2 == 0))
        & ~((x1 == d1) & (x2 == d2))
        & ~((s1 >= MUTMAP_PLUS_FIXED_ALT_CUTOFF) & (s2 >= MUTMAP_PLUS_FIXED_ALT_CUTOFF))
    )
    if not np.any(mask) or float(joint[mask].sum()) <= 0.0:
        raise ValueError(
            'MutMap+ exact null distribution has zero probability mass for depth=({}, {}).'.format(
                wt_depth, mut_depth
            )
        )
    diffs = np.abs(s2 - s1)[mask]
    return _weighted_quantile(diffs, joint[mask], (0.99, 0.95))


def simulate_f2_depth(rng, depth, n_bulk, n_rep, min_snpindex):
    """Vectorized F2 bulk null simulation returning (p99, p95)."""
    p99_idx = min(max(int(0.99 * n_rep) - 1, 0), n_rep - 1)
    p95_idx = min(max(int(0.95 * n_rep) - 1, 0), n_rep - 1)
    chunks = []
    collected = 0
    total_drawn = 0
    batch = max(int(n_rep * 1.25) + 64, 256)
    max_draws = max(n_rep * 2000, 5_000_000)
    n_alleles = 2 * n_bulk
    denom = float(n_alleles)

    while collected < n_rep:
        if total_drawn >= max_draws:
            raise ValueError(
                'Simulation could not collect {} replicates for depth={} '
                'with --min-SNPindex {}. Please lower --min-SNPindex.'.format(
                    n_rep, depth, min_snpindex
                )
            )
        freqs = rng.binomial(n_alleles, 0.5, size=batch) / denom
        x = rng.binomial(depth, freqs)
        indices = x / float(depth)
        kept = indices[(x > 0) & (indices >= min_snpindex)]
        if kept.size > 0:
            chunks.append(kept)
            collected += kept.size
        total_drawn += batch
        remaining = n_rep - collected
        if remaining > 0:
            pass_rate = max(collected / float(total_drawn), 1e-4)
            batch = min(max(int(remaining / pass_rate * 1.2) + 64, 256), 200_000)

    reps = np.concatenate(chunks)[:n_rep]
    kth = sorted({p95_idx, p99_idx})
    part = np.partition(reps, kth)
    return float(part[p99_idx]), float(part[p95_idx])


def simulate_mutmap_plus_pair(rng, wt_depth, mut_depth, n_wt_bulk, n_mut_bulk, n_rep, min_snpindex):
    """Vectorized two-bulk F2 null simulation for MutMap+ returning (p99, p95)."""
    p99_idx = min(max(int(0.99 * n_rep) - 1, 0), n_rep - 1)
    p95_idx = min(max(int(0.95 * n_rep) - 1, 0), n_rep - 1)
    chunks = []
    collected = 0
    total_drawn = 0
    batch = max(int(n_rep * 1.25) + 64, 256)
    max_draws = max(n_rep * 2000, 5_000_000)
    n1_alleles = 2 * n_wt_bulk
    n2_alleles = 2 * n_mut_bulk

    while collected < n_rep:
        if total_drawn >= max_draws:
            raise ValueError(
                'MutMap+ simulation could not collect {} replicates for depth=({}, {}).'.format(
                    n_rep, wt_depth, mut_depth
                )
            )
        f1 = rng.binomial(n1_alleles, 0.5, size=batch) / float(n1_alleles)
        f2 = rng.binomial(n2_alleles, 0.5, size=batch) / float(n2_alleles)
        x1 = rng.binomial(wt_depth, f1)
        x2 = rng.binomial(mut_depth, f2)
        s1 = x1 / float(wt_depth)
        s2 = x2 / float(mut_depth)
        mask = (
            ((s1 >= min_snpindex) | (s2 >= min_snpindex))
            & ~((x1 == 0) & (x2 == 0))
            & ~((x1 == wt_depth) & (x2 == mut_depth))
            & ~((s1 >= MUTMAP_PLUS_FIXED_ALT_CUTOFF) & (s2 >= MUTMAP_PLUS_FIXED_ALT_CUTOFF))
        )
        diffs = np.abs(s2[mask] - s1[mask])
        if diffs.size > 0:
            chunks.append(diffs)
            collected += diffs.size
        total_drawn += batch
        remaining = n_rep - collected
        if remaining > 0:
            pass_rate = max(collected / float(total_drawn), 1e-4)
            batch = min(max(int(remaining / pass_rate * 1.2) + 64, 256), 200_000)

    reps = np.concatenate(chunks)[:n_rep]
    kth = sorted({p95_idx, p99_idx})
    part = np.partition(reps, kth)
    return float(part[p99_idx]), float(part[p95_idx])


def _open_vcf(vcf_path):
    if vcf_path.endswith('.gz') or vcf_path.endswith('.bgz'):
        return gzip.open(vcf_path, 'rt')
    return open(vcf_path, 'r')


def _parse_format_positions(format_str):
    fields = format_str.split(':')
    try:
        gt_pos = fields.index('GT')
    except ValueError as exc:
        raise ValueError('No GT field in FORMAT column "{}"!'.format(format_str)) from exc
    try:
        ad_pos = fields.index('AD')
    except ValueError as exc:
        raise ValueError('No AD field in FORMAT column "{}"!'.format(format_str)) from exc
    if 'ADF' in fields and 'ADR' in fields:
        return gt_pos, ad_pos, fields.index('ADF'), fields.index('ADR')
    return gt_pos, ad_pos, None, None


def _parse_impact(info_str):
    matches = ANN_RE.findall(info_str)
    if not matches or matches[0] == '':
        return 'MODIFIER', False
    impacts = []
    for gene in matches[0].split(','):
        fields = gene.split('|')
        if len(fields) > 2 and fields[2]:
            impacts.append(fields[2])
    if not impacts:
        return 'MODIFIER', False
    for level in ('HIGH', 'MODERATE', 'LOW'):
        if level in impacts:
            return level, True
    return 'MODIFIER', True


def _write_filter_summary(out_dir, stats):
    total = max(1, stats['total_vcf_records'])
    summary_path = os.path.join(out_dir, 'filter_summary.tsv')
    rows = [
        ('total_vcf_records', stats['total_vcf_records']),
        ('kept_variants', stats['kept_variants']),
        ('kept_snps', stats['kept_snps']),
        ('kept_indels', stats['kept_indels']),
    ]
    for key, label in FILTER_REASON_LABELS:
        rows.append(('discard_' + key, stats['discard_reasons'].get(key, 0)))

    with open(summary_path, 'w') as fh:
        fh.write('stage\tcount\tpercent\n')
        for stage, count in rows:
            pct = (100.0 * count) / float(total)
            fh.write('{}\t{}\t{:.2f}\n'.format(stage, count, pct))

    print(
        '{} Filter summary: {} total VCF -> {} kept ({} SNPs, {} INDELs); '
        'discarded [non-biallelic={}, missing_AD={}, not_hom={}, mono={}, fixed_alt={}, depth={}, min_idx={}, strand={}].'.format(
            timestamp(),
            stats['total_vcf_records'],
            stats['kept_variants'],
            stats['kept_snps'],
            stats['kept_indels'],
            stats['discard_reasons'].get('non_biallelic', 0),
            stats['discard_reasons'].get('missing_ad', 0),
            stats['discard_reasons'].get('not_homozygous', 0),
            stats['discard_reasons'].get('monomorphic', 0),
            stats['discard_reasons'].get('fixed_alt', 0),
            stats['discard_reasons'].get('depth', 0),
            stats['discard_reasons'].get('min_snpindex', 0),
            stats['discard_reasons'].get('strand_bias', 0),
        ),
        flush=True,
    )


def compute_snp_index(
    vcf_path,
    out_dir,
    n_bulk=20,
    n_rep=5000,
    min_depth=8,
    max_depth=250,
    min_snpindex=0.3,
    strand_bias=7,
    has_annotation=False,
    mutmap_plus=False,
    n_wt_bulk=None,
    seed=None,
    null_method='exact',
):
    """Filter VCF records, compute exact or simulated null thresholds, write snp_index.tsv & filter_summary.tsv."""
    method = str(null_method or 'exact').strip().lower()
    if method not in VALID_NULL_METHODS:
        raise ValueError('Unsupported null_method "{}"; choose one of {}.'.format(
            null_method, ', '.join(VALID_NULL_METHODS)
        ))
    print(timestamp(), 'Calculating {}SNP-index.'.format('MutMap+ Δ' if mutmap_plus else ''), flush=True)
    has_header = False
    gt_pos = ad_pos = adf_pos = adr_pos = None

    with _open_vcf(vcf_path) as vcf:
        for line in vcf:
            if line.startswith('#CHROM'):
                has_header = True
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < 11:
                    sys.stderr.write(
                        '{} Error: VCF must contain at least 11 columns.\n\n'.format(timestamp())
                    )
                    sys.exit(1)
                if len(cols) - 9 > 2:
                    sys.stderr.write(
                        '{} Warning: VCF has {} samples; using the first two.\n'.format(
                            timestamp(), len(cols) - 9
                        )
                    )
            elif not line.startswith('#'):
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < 11:
                    sys.stderr.write('{} Error: VCF record has fewer than 11 columns.\n\n'.format(timestamp()))
                    sys.exit(1)
                gt_pos, ad_pos, adf_pos, adr_pos = _parse_format_positions(cols[8])
                if not mutmap_plus and (adf_pos is None or adr_pos is None):
                    sys.stderr.write(
                        '{} Warning: No ADF/ADR fields in VCF; strand bias filtering will be skipped.\n'.format(
                            timestamp()
                        )
                    )
                break

    if not has_header:
        sys.stderr.write('{} Error: No #CHROM header line found in "{}".\n\n'.format(timestamp(), vcf_path))
        sys.exit(1)
    if gt_pos is None:
        sys.stderr.write('{} Error: No variant records found in "{}".\n\n'.format(timestamp(), vcf_path))
        sys.exit(1)

    wt_n = n_wt_bulk if n_wt_bulk is not None else n_bulk
    vf = VariantFilter(min_depth, max_depth, min_snpindex, strand_bias, mutmap_plus=mutmap_plus)
    kept_records = []
    unique_depths = set()
    unique_pairs = set()
    last_fmt = None
    ann_found = 0
    n_variants = 0
    discard_counts = {}
    kept_snps = 0
    kept_indels = 0
    qc_mq = []
    qc_s1_dp = []
    qc_s2_dp = []
    qc_seen = 0

    try:
        with _open_vcf(vcf_path) as vcf:
            for line in vcf:
                if line.startswith('#'):
                    continue
                n_variants += 1
                cols = line.rstrip('\r\n').split('\t')
                if len(cols) < 11:
                    discard_counts['malformed'] = discard_counts.get('malformed', 0) + 1
                    continue
                if cols[8] != last_fmt:
                    gt_pos, ad_pos, adf_pos, adr_pos = _parse_format_positions(cols[8])
                    last_fmt = cols[8]

                if ',' in cols[4]:
                    discard_counts['non_biallelic'] = discard_counts.get('non_biallelic', 0) + 1
                    continue

                s1_fields = cols[9].split(':')
                s2_fields = cols[10].split(':')
                if len(s1_fields) <= max(gt_pos, ad_pos):
                    raise ValueError('FORMAT/sample mismatch in sample 1 column.')
                if len(s2_fields) <= ad_pos:
                    raise ValueError('FORMAT/sample mismatch in sample 2 column.')

                adfr = None
                if not mutmap_plus and adf_pos is not None and adr_pos is not None and len(s1_fields) > max(adf_pos, adr_pos):
                    adfr = (s1_fields[adf_pos], s1_fields[adr_pos])

                rec = vf.filter_genotypes(s1_fields[gt_pos], s2_fields[ad_pos], sample1_ad=s1_fields[ad_pos])
                if rec['type'] != 'keep':
                    reason = rec.get('reason', 'other')
                    discard_counts[reason] = discard_counts.get(reason, 0) + 1
                    continue

                qc_seen += 1
                mq_m = MQ_RE.search(cols[7])
                if mq_m:
                    _append_qc_cap(qc_mq, float(mq_m.group(1)), qc_seen)
                _append_qc_cap(qc_s1_dp, _parse_ad_sum(s1_fields[ad_pos]), qc_seen)
                _append_qc_cap(qc_s2_dp, rec['bulk_ref_AD'] + rec['bulk_alt_AD'], qc_seen)

                rec = vf.filter_depth(rec, s1_fields[ad_pos])
                if rec['type'] == 'keep':
                    rec = vf.filter_index(rec)
                if rec['type'] == 'keep':
                    rec = vf.filter_strand_bias(rec, adfr)
                if rec['type'] != 'keep':
                    reason = rec.get('reason', 'other')
                    discard_counts[reason] = discard_counts.get(reason, 0) + 1
                    continue

                variant = 'snp' if (len(cols[3]) == 1 and len(cols[4]) == 1) else 'indel'
                if variant == 'snp':
                    kept_snps += 1
                else:
                    kept_indels += 1

                depth = rec['bulk_depth']
                if mutmap_plus:
                    d1, d2 = rec['wt_depth'], depth
                    if wt_n == n_bulk and d2 < d1:
                        d1, d2 = d2, d1
                    unique_pairs.add((d1, d2))
                    sim_key = (d1, d2)
                else:
                    unique_depths.add(depth)
                    sim_key = depth

                if has_annotation:
                    impact, found = _parse_impact(cols[7])
                    if found:
                        ann_found += 1
                else:
                    impact = None

                kept_records.append((
                    cols[0], int(cols[1]), variant, impact, depth, sim_key, rec['SNPindex']
                ))
    except Exception as exc:
        sys.stderr.write('{} Error: Failed to parse VCF records: {}\n\n'.format(timestamp(), exc))
        sys.exit(1)

    if n_variants == 0:
        sys.stderr.write('{} Error: No variant records found in VCF body.\n\n'.format(timestamp()))
        sys.exit(1)

    s1_key = 'wt_bulk' if mutmap_plus else 'cultivar'
    filter_stats = {
        'total_vcf_records': n_variants,
        'kept_variants': len(kept_records),
        'kept_snps': kept_snps,
        'kept_indels': kept_indels,
        'discard_reasons': discard_counts,
        'variant_qc': {
            'mq': _summarize_vals(qc_mq),
            'depths': {
                s1_key: _summarize_vals(qc_s1_dp),
                'bulk': _summarize_vals(qc_s2_dp),
            },
        },
    }
    _write_filter_summary(out_dir, filter_stats)

    if has_annotation and kept_records and ann_found == 0:
        sys.stderr.write(
            '{} Warning: No ANN annotations found in kept variants; assigned "MODIFIER".\n'.format(
                timestamp()
            )
        )

    snp_path = os.path.join(out_dir, 'snp_index.tsv')
    if not kept_records:
        open(snp_path, 'w').close()
        print(timestamp(), 'SNP-index calculation completed (0 variants kept).', flush=True)
        return False, filter_stats

    if method == 'exact':
        print(timestamp(), 'Computing exact analytical null thresholds (--null-method exact).', flush=True)
        try:
            if mutmap_plus:
                thresholds = {
                    pair: exact_mutmap_plus_pair(pair[0], pair[1], wt_n, n_bulk, min_snpindex)
                    for pair in sorted(unique_pairs)
                }
            else:
                thresholds = {
                    dp: exact_f2_depth(dp, n_bulk, min_snpindex)
                    for dp in sorted(unique_depths)
                }
        except (ValueError, MemoryError) as exc:
            sys.stderr.write('{} Error: {}\n\n'.format(timestamp(), exc))
            sys.exit(1)
    else:
        print(
            timestamp(),
            'Simulating Monte Carlo null thresholds (--null-method sim, N_rep={}, seed={}).'.format(n_rep, seed),
            flush=True,
        )
        fallback_rng = None if seed is not None else np.random.default_rng()
        try:
            if mutmap_plus:
                thresholds = {
                    pair: simulate_mutmap_plus_pair(
                        np.random.default_rng(np.random.SeedSequence([int(seed), int(pair[0]), int(pair[1])]))
                        if seed is not None else fallback_rng,
                        pair[0], pair[1], wt_n, n_bulk, n_rep, min_snpindex,
                    )
                    for pair in sorted(unique_pairs)
                }
            else:
                thresholds = {
                    dp: simulate_f2_depth(
                        np.random.default_rng(np.random.SeedSequence([int(seed), int(dp)]))
                        if seed is not None else fallback_rng,
                        dp, n_bulk, n_rep, min_snpindex,
                    )
                    for dp in sorted(unique_depths)
                }
        except (ValueError, MemoryError) as exc:
            sys.stderr.write('{} Error: {}\n\n'.format(timestamp(), exc))
            sys.exit(1)

    kept_records.sort(key=lambda r: (natural_chrom_key(r[0]), r[1]))
    with open(snp_path, 'w') as out_fh:
        for (chrom, pos1, variant, impact, depth, sim_key, snp_idx) in kept_records:
            p99, p95 = thresholds[sim_key]
            if has_annotation:
                out_fh.write('{}\t{}\t{}\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(
                    chrom, pos1, variant, impact, depth, p99, p95, snp_idx
                ))
            else:
                out_fh.write('{}\t{}\t{}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\n'.format(
                    chrom, pos1, variant, depth, p99, p95, snp_idx
                ))

    print(timestamp(), 'SNP-index calculation completed successfully.', flush=True)
    return True, filter_stats
