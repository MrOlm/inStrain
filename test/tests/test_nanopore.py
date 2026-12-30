"""
Tests for running inStrain on error-prone long reads (e.g. Nanopore)

These simulate long, single-end reads with ~3% substitution errors and some indels from a mix of two
strains, so the expected SNVs are known exactly. They check that:

* with the default settings (Q30, which Nanopore bases rarely reach) almost nothing is counted
* lowering --min_base_quality without a matching error model calls many false SNVs
* lowering --min_base_quality with the matching error model calls the real SNVs and (almost) nothing else

Long reads are profiled with --skip_mm_profiling: each read has dozens of mismatches, so mm-level profiling is slow
and makes real SNVs flicker in and out at low mm levels, which marks them as 'cryptic'.
"""

import importlib
import logging
import os
import random

import numpy as np
import pandas as pd
import pysam
import pytest

import inStrain
import inStrain.argumentParser
import inStrain.controller
import inStrain.filter_reads
import inStrain.profile.snv_utilities
import inStrain.SNVprofile

BASES = 'ACGT'


def _mutate(base, rng):
    return rng.choice([b for b in BASES if b != base])


def simulate_long_reads(out_dir, seed=42, genome_length=20000, num_reads=600, read_length=(1500, 3000),
                        sub_rate=0.03, ins_rate=0.005, del_rate=0.005, base_quality=15,
                        num_snvs=25, strain_fraction=0.5):
    """
    Simulate a reference, a second strain carrying num_snvs SNVs, and error-prone single-end reads from a
    mix of the two strains. Reads are written directly as alignments (no aligner needed).

    Returns (fasta, bam, snv_positions) where snv_positions are the 0-based true SNV positions
    """
    rng = random.Random(seed)
    scaffold = 'sim_scaffold'
    reference = ''.join(rng.choice(BASES) for _ in range(genome_length))

    # Second strain
    snv_positions = sorted(rng.sample(range(500, genome_length - 500), num_snvs))
    strain2 = list(reference)
    for p in snv_positions:
        strain2[p] = _mutate(reference[p], rng)
    strain2 = ''.join(strain2)

    fasta = os.path.join(out_dir, 'sim.fasta')
    with open(fasta, 'w') as o:
        o.write(f'>{scaffold}\n{reference}\n')

    header = {'HD': {'VN': '1.6', 'SO': 'unsorted'}, 'SQ': [{'SN': scaffold, 'LN': genome_length}]}
    unsorted_bam = os.path.join(out_dir, 'sim.unsorted.bam')
    with pysam.AlignmentFile(unsorted_bam, 'wb', header=header) as out:
        for r in range(num_reads):
            source = strain2 if rng.random() < strain_fraction else reference
            length = rng.randint(*read_length)
            start = rng.randint(0, genome_length - length)

            seq, cigar, nm = [], [], 0
            ref_pos = start

            def add(op, n=1):
                if cigar and cigar[-1][0] == op:
                    cigar[-1] = (op, cigar[-1][1] + n)
                else:
                    cigar.append((op, n))

            while ref_pos < start + length:
                x = rng.random()
                if x < del_rate and seq:
                    add(2)  # deletion
                    nm += 1
                    ref_pos += 1
                    continue
                if x < del_rate + ins_rate and seq:
                    seq.append(rng.choice(BASES))
                    add(1)  # insertion
                    nm += 1
                    continue

                base = source[ref_pos]
                if rng.random() < sub_rate:
                    base = _mutate(base, rng)
                if base != reference[ref_pos]:
                    nm += 1
                seq.append(base)
                add(0)  # match / mismatch
                ref_pos += 1

            a = pysam.AlignedSegment()
            a.query_name = f'read_{r}'
            a.query_sequence = ''.join(seq)
            a.flag = 0
            a.reference_id = 0
            a.reference_start = start
            a.mapping_quality = 60
            a.cigartuples = cigar
            a.query_qualities = pysam.qualitystring_to_array(chr(base_quality + 33) * len(seq))
            a.set_tag('NM', nm)
            out.write(a)

    bam = os.path.join(out_dir, 'sim.bam')
    pysam.sort('-o', bam, unsorted_bam)
    pysam.index(bam)
    os.remove(unsorted_bam)

    return fasta, bam, snv_positions


@pytest.fixture(scope='module')
def sim(tmp_path_factory):
    out_dir = str(tmp_path_factory.mktemp('nanopore_sim'))
    fasta, bam, snv_positions = simulate_long_reads(out_dir)
    return {'dir': out_dir, 'fasta': fasta, 'bam': bam, 'snvs': set(snv_positions)}


def _profile(sim, name, extra_args):
    out = os.path.join(sim['dir'], name)
    importlib.reload(logging)  # so inStrain sets up its own log file (pytest installs a log handler)
    cmd = (f"profile {sim['bam']} {sim['fasta']} -o {out} -p 1 --skip_plot_generation "
           f"--pairing_filter non_discordant -l 0.9 {extra_args}")
    inStrain.controller.Controller().main(inStrain.argumentParser.parse_args(cmd.split()))
    IS = inStrain.SNVprofile.SNVprofile(out)

    sdb = IS.get_nonredundant_snv_table()
    called = set() if len(sdb) == 0 else set(sdb[sdb['allele_count'] >= 2]['position'].astype(int))
    scaffold_table = IS.get_nonredundant_scaffold_table()
    coverage = 0 if len(scaffold_table) == 0 else scaffold_table['coverage'].iloc[0]
    return called, coverage


def test_nanopore_default_settings_count_nothing(sim):
    """
    With the default Q30 cutoff the Q15 bases are not counted at all (the issue reported in #99)
    """
    called, coverage = _profile(sim, 'default', '')
    assert coverage < 1, coverage
    assert len(called) == 0, called

    # The user should be told how to fix it
    with open(os.path.join(sim['dir'], 'default', 'log', 'log.log')) as o:
        log = o.read()
    assert 'looks like long reads' in log
    assert '--min_base_quality' in log and '--skip_mm_profiling' in log


def test_nanopore_needs_matching_error_model(sim):
    """
    Counting Q15 bases but keeping the Illumina (Q30) error model calls many false SNVs
    """
    called, coverage = _profile(sim, 'wrong_model', '--min_base_quality 15 --error_rate 0.001 --skip_mm_profiling')
    assert coverage > 50, coverage
    false_positives = called - sim['snvs']
    assert len(false_positives) > 20, len(false_positives)


def test_nanopore_with_matching_error_model(sim):
    """
    Counting Q15 bases with the matching error model (calculated from --min_base_quality) finds the real
    SNVs and essentially nothing else
    """
    called, coverage = _profile(sim, 'right_model', '--min_base_quality 15 --skip_mm_profiling')
    assert coverage > 50, coverage

    found = called & sim['snvs']
    false_positives = called - sim['snvs']
    assert len(found) >= len(sim['snvs']) - 1, (len(found), len(sim['snvs']))
    assert len(false_positives) <= 2, sorted(false_positives)


def test_error_rate_model_matches_shipped_model():
    """
    The calculated model at a Q30 error rate should agree with the simulated table shipped with inStrain.
    The table is a Monte Carlo simulation, so allow a difference of one read up to 1000x coverage and a few
    reads beyond that (where the simulation runs out of resolution)
    """
    table = inStrain.profile.snv_utilities.load_null_model()
    calculated = inStrain.profile.snv_utilities.generate_error_rate_model(0.001)
    shared = [c for c in table if c > 0 and c in calculated]
    assert len(shared) > 9000
    assert all(abs(table[c] - calculated[c]) <= 1 for c in shared if c <= 1000)
    assert all(abs(table[c] - calculated[c]) <= 4 for c in shared)


def test_load_null_model_options():
    default = inStrain.profile.snv_utilities.load_null_model()
    legacy = inStrain.profile.snv_utilities.load_null_model(legacy_snv_thresholds=True)
    q20 = inStrain.profile.snv_utilities.load_null_model(min_base_quality=20)
    q20_explicit = inStrain.profile.snv_utilities.load_null_model(error_rate=0.01)

    assert all(legacy[c] == default[c] - 1 for c in default if c > 0)
    assert q20 == q20_explicit
    # Higher error rates need more supporting reads
    assert all(q20[c] >= default[c] for c in [10, 50, 100, 1000])

    with pytest.raises(ValueError):
        inStrain.profile.snv_utilities.generate_error_rate_model(0.9)


def _write_split_read_bam(out_dir, name, primary_only=False):
    """
    Write a .bam file of error-free long reads, some of which are split into several alignments (issue #235)

    * 20 reads with a single alignment to s0
    * split_2 and split_3: primary alignment on s0, supplementary alignments on 1 and 2 other scaffolds
    * same_near_* and same_far: primary and supplementary alignment both on s3. "far" has a much larger distance
      between the two than the others, which would fail the insert size filter if they were seen as a pair
    * overlap: the supplementary alignment covers the same positions as the primary alignment
    * secondary: has a secondary alignment without a sequence, like minimap2 writes
    """
    rng = random.Random(0)
    length = 40000
    scaffolds = ['s0', 's1', 's2', 's3']
    seqs = {s: ''.join(rng.choice(BASES) for _ in range(length)) for s in scaffolds}
    fasta = os.path.join(out_dir, f'{name}.fasta')
    with open(fasta, 'w') as o:
        for s, seq in seqs.items():
            o.write(f'>{s}\n{seq}\n')

    # (read name, scaffold, start, flag)
    supplementary, secondary = pysam.FSUPPLEMENTARY, pysam.FSECONDARY
    alignments = [(f'read_{i}', 's0', i * 100, 0) for i in range(20)]
    alignments += [('split_2', 's0', 1000, 0), ('split_2', 's1', 1000, supplementary)]
    alignments += [('split_3', 's0', 1000, 0), ('split_3', 's1', 5000, supplementary),
                   ('split_3', 's2', 5000, supplementary)]
    for i in range(5):
        alignments += [(f'same_near_{i}', 's3', 1000, 0), (f'same_near_{i}', 's3', 4500, supplementary)]
    alignments += [('same_far', 's3', 1000, 0), ('same_far', 's3', 35000, supplementary)]
    alignments += [('overlap', 's3', 1000, 0), ('overlap', 's3', 1000, supplementary)]
    alignments += [('secondary', 's3', 1000, 0), ('secondary', 's2', 1000, secondary),
                   ('secondary', 's3', 10000, secondary)]
    if primary_only:
        alignments = [a for a in alignments if a[3] == 0]

    header = {'HD': {'VN': '1.0', 'SO': 'coordinate'}, 'SQ': [{'SN': s, 'LN': length} for s in scaffolds]}
    bam = os.path.join(out_dir, f'{name}.bam')
    with pysam.AlignmentFile(bam, 'wb', header=header) as out:
        for read, scaffold, start, flag in sorted(alignments, key=lambda a: (a[1], a[2])):
            a = pysam.AlignedSegment()
            a.query_name = read
            a.flag = flag
            a.reference_id = scaffolds.index(scaffold)
            a.reference_start = start
            a.mapping_quality = 60
            a.cigartuples = [(0, 3000)]
            if flag != secondary:
                a.query_sequence = seqs[scaffold][start:start + 3000]
                a.query_qualities = pysam.qualitystring_to_array('I' * 3000)
            a.set_tag('NM', 0)
            out.write(a)
    pysam.index(bam)
    return fasta, bam


def test_split_reads_use_primary_alignment(tmp_path):
    """
    Reads split into several alignments are counted once, at their primary alignment (issue #235)
    """
    expected = {'s0': {f'read_{i}' for i in range(20)} | {'split_2', 'split_3'}, 's1': set(), 's2': set(),
                's3': {f'same_near_{i}' for i in range(5)} | {'same_far', 'overlap', 'secondary'}}
    fasta, bam = _write_split_read_bam(str(tmp_path), 'split')

    scaff2reads, RR = inStrain.filter_reads.load_paired_reads(bam, list(expected), processes=1, min_mapq=-1,
                                                              pairing_filter='non_discordant')
    assert {s: set(reads) for s, reads in scaff2reads.items()} == expected
    totals = RR.set_index('scaffold').loc['all_scaffolds']
    assert totals['unfiltered_reads'] == 30
    assert totals['unfiltered_pairs'] == 0


def test_split_reads_profile_matches_primary_only_bam(tmp_path):
    """
    Profiling a .bam with secondary and supplementary alignments gives the same coverage as removing them first
    """
    tables = []
    for name, primary_only in [('split', False), ('primary', True)]:
        fasta, bam = _write_split_read_bam(str(tmp_path), name, primary_only)
        out = os.path.join(str(tmp_path), name + '.IS')
        importlib.reload(logging)
        cmd = (f"profile {bam} {fasta} -o {out} -p 1 --skip_plot_generation --pairing_filter non_discordant "
               f"-l 0.9 --skip_mm_profiling")
        inStrain.controller.Controller().main(inStrain.argumentParser.parse_args(cmd.split()))
        table = inStrain.SNVprofile.SNVprofile(out).get_nonredundant_scaffold_table()
        tables.append(table.sort_values('scaffold').reset_index(drop=True))

    pd.testing.assert_frame_equal(*tables)
    coverage = tables[0].set_index('scaffold')['coverage'].to_dict()
    assert coverage['s0'] == pytest.approx(22 * 3000 / 40000)
    assert coverage['s3'] == pytest.approx(8 * 3000 / 40000)


def test_non_discordant_read_on_many_scaffolds():
    """
    Read names on 2 or more scaffolds are removed from all of them with non_discordant
    """
    info = np.array([0, -1, 60, 1000, 1, 0, 999])
    for n in [2, 3, 4]:
        scaff2pair2info = {f's{i}': {'shared': info, f'unique_{i}': info} for i in range(n)}
        filtered = inStrain.filter_reads.paired_read_filter(scaff2pair2info, pairing_filter='non_discordant')
        assert {s: list(r) for s, r in filtered.items()} == {f's{i}': [f'unique_{i}'] for i in range(n)}


def _write_low_coverage_bam(out_dir, columns):
    """
    Write a .fasta, .bam, and .gff (2 genes per scaffold) with 5 reads per scaffold

    columns = dictionary of scaffold -> the 5 bases that the reads have at position 150 (reference is A)
    """
    rng = random.Random(1)
    length = 1500
    seqs = {}
    for s in columns:
        seq = [rng.choice(BASES) for _ in range(length)]
        seq[150] = 'A'
        seqs[s] = ''.join(seq)

    fasta, gff, bam = [os.path.join(out_dir, f) for f in ['low.fasta', 'low.gff3', 'low.bam']]
    with open(fasta, 'w') as o, open(gff, 'w') as g:
        g.write('##gff-version 3\n')
        for s, seq in seqs.items():
            o.write(f'>{s}\n{seq}\n')
            for i, (start, end) in enumerate([(101, 400), (601, 900)]):
                g.write(f'{s}\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID={s}_{i + 1}\n')

    header = {'HD': {'VN': '1.0', 'SO': 'coordinate'}, 'SQ': [{'SN': s, 'LN': length} for s in seqs]}
    with pysam.AlignmentFile(bam, 'wb', header=header) as out:
        for i, (s, bases) in enumerate(columns.items()):
            for r, base in enumerate(bases):
                a = pysam.AlignedSegment()
                a.query_name = f'{s}_{r}'
                a.query_sequence = seqs[s][:150] + base + seqs[s][151:]
                a.flag = 0
                a.reference_id = i
                a.reference_start = 0
                a.mapping_quality = 60
                a.cigartuples = [(0, length)]
                a.query_qualities = pysam.qualitystring_to_array(chr(20 + 33) * length)
                a.set_tag('NM', int(base != 'A'))
                out.write(a)
    pysam.index(bam)
    return fasta, bam, gff


@pytest.mark.parametrize('columns', [
    {'no_alleles': 'AACCG', 'snv': 'CCCCC', 'no_sites': 'AAAAA'},
    {'no_alleles': 'AACCG'}], ids=['mixed', 'only_no_alleles'])
def test_genes_on_scaffolds_without_alleles(tmp_path, columns):
    """
    Genes on scaffolds where the only divergent sites have no alleles passing the filters are reported (issue #236)
    """
    fasta, bam, gff = _write_low_coverage_bam(str(tmp_path), columns)
    out = os.path.join(str(tmp_path), 'low.IS')
    importlib.reload(logging)
    cmd = (f"profile {bam} {fasta} -o {out} -g {gff} -p 1 --skip_plot_generation --min_base_quality 20 "
           f"--skip_mm_profiling --pairing_filter non_discordant -l 0.9")
    inStrain.controller.Controller().main(inStrain.argumentParser.parse_args(cmd.split()))

    # Make sure this tests what it's supposed to
    snvs = pd.read_csv(os.path.join(out, 'output', 'low.IS_SNVs.tsv'), sep='\t')
    assert snvs[snvs['scaffold'] == 'no_alleles']['allele_count'].tolist() == [0]

    genes = pd.read_csv(os.path.join(out, 'output', 'low.IS_gene_info.tsv'), sep='\t').set_index('gene')
    assert set(genes.index) == {f'{s}_{i}' for s in columns for i in [1, 2]}
    assert (genes['coverage'] == 5).all()
    assert genes['nucl_diversity'].notna().all()
    assert genes.loc['no_alleles_1', 'divergent_site_count'] == 1
    assert genes.loc['no_alleles_2', 'divergent_site_count'] == 0
    assert (genes.loc[['no_alleles_1', 'no_alleles_2'], ['SNV_count', 'SNS_count']] == 0).all(axis=None)
    if 'snv' in columns:
        assert genes.loc['snv_1', 'SNS_count'] == 1

    with open(os.path.join(out, 'log', 'log.log')) as o:
        assert 'FAILURE GeneException' not in o.read()


def test_failed_gene_profiling_is_reported(tmp_path, monkeypatch):
    """
    The user is warned when gene profiling fails for a scaffold
    """
    original = inStrain.GeneProfile.calc_gene_snp_counts

    def fail(*args, **kwargs):
        if kwargs['scaffold'] == 'scaffold_1':
            raise KeyError('test failure')
        return original(*args, **kwargs)
    monkeypatch.setattr(inStrain.GeneProfile, 'calc_gene_snp_counts', fail)

    fasta, bam, gff = _write_low_coverage_bam(str(tmp_path), {'scaffold_1': 'CCCCC', 'scaffold_2': 'CCCCC'})
    out = os.path.join(str(tmp_path), 'low.IS')
    importlib.reload(logging)
    cmd = (f"profile {bam} {fasta} -o {out} -g {gff} -p 1 --skip_plot_generation --min_base_quality 20 "
           f"--skip_mm_profiling --pairing_filter non_discordant -l 0.9")
    inStrain.controller.Controller().main(inStrain.argumentParser.parse_args(cmd.split()))
    with open(os.path.join(out, 'log', 'log.log')) as o:
        assert 'Gene profiling failed for 1 scaffold(s)' in o.read()
