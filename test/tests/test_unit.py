"""
Small unit tests that don't need any test data
"""

import os

import numpy as np
import pandas as pd
from Bio.Seq import Seq

import inStrain.GeneProfile
import inStrain.SNVprofile
import inStrain.compare_controller
import inStrain.genomeUtilities


def test_multiallelic_snvs_get_genes():
    """
    SNVs with > 2 alleles should still be linked to their gene, using the highest mm
    """
    gene2sequence = {'g1': Seq("ATGAAACCCGGGTAA")}
    gdb = pd.DataFrame({'gene': ['g1'], 'scaffold': ['s'], 'start': [100], 'end': [114],
                        'direction': ['1'], 'partial': [False]})
    Ldb = pd.DataFrame({'scaffold': ['s'] * 4, 'position': [103, 103, 106, 200], 'mm': [1, 0, 0, 0],
                        'allele_count': [3, 2, 2, 2], 'con_base': ['A', 'A', 'C', 'A'],
                        'var_base': ['G', 'G', 'A', 'G'], 'ref_base': ['A', 'A', 'C', 'A']})

    sdb = inStrain.GeneProfile.Characterize_SNPs_wrapper(Ldb, gdb, gene2sequence)
    sdb = sdb.set_index('position')
    assert sdb.loc[103, 'allele_count'] == 3
    assert sdb.loc[103, 'gene'] == 'g1'
    assert sdb.loc[103, 'mutation'] == 'N:K3E'
    assert sdb.loc[200, 'mutation_type'] == 'I'

    GGdb, _ = inStrain.GeneProfile.calc_gene_snp_counts(gdb, Ldb, sdb.reset_index(), gene2sequence, scaffold='s')
    row = GGdb[GGdb['mm'] == 1].iloc[0]
    assert row['SNS_count'] + row['SNV_count'] == row['divergent_site_count'] == 2
    assert row['SNV_N_count'] == 2


def test_gene_snp_counts_without_alleles():
    """
    Scaffolds where no site has an allele passing the filters should still get gene-level counts (issue #236)
    """
    gene2sequence = {'g1': Seq("ATGAAACCCGGGTAA"), 'g2': Seq("ATGAAACCCGGGTAA")}
    gdb = pd.DataFrame({'gene': ['g1', 'g2'], 'scaffold': ['s'] * 2, 'start': [100, 200], 'end': [114, 214],
                        'direction': ['1'] * 2, 'partial': [False] * 2})
    Ldb = pd.DataFrame({'scaffold': ['s'] * 2, 'position': [103, 150], 'mm': [0, 0], 'allele_count': [0, 0],
                        'con_base': ['A', 'A'], 'var_base': ['G', 'G'], 'ref_base': ['A', 'A']})

    sdb = inStrain.GeneProfile.Characterize_SNPs_wrapper(Ldb, gdb, gene2sequence)
    assert len(sdb) == 0

    GGdb, _ = inStrain.GeneProfile.calc_gene_snp_counts(gdb, Ldb, sdb, gene2sequence, scaffold='s')
    GGdb = GGdb.set_index('gene')
    assert GGdb['divergent_site_count'].to_dict() == {'g1': 1, 'g2': 0}
    for col in ['SNV_count', 'SNS_count', 'SNV_N_count', 'SNV_S_count', 'SNS_N_count', 'SNS_S_count']:
        assert GGdb[col].tolist() == [0, 0], col


def test_reorder_columns_is_stable():
    db = pd.DataFrame({'b': [1], 'z': [2], 'a': [3], 'y': [4], 'x': [5]})
    assert list(inStrain.SNVprofile.reorder_columns(db, ['a', 'b'])) == ['a', 'b', 'z', 'y', 'x']


def test_numeric_genome_names(tmp_path):
    loc = str(tmp_path / 'test.IS')
    IS = inStrain.SNVprofile.SNVprofile(loc)
    IS.store('genome_level_info', pd.DataFrame({'genome': ['243', 'genome_1'], 'breadth_minCov': [0.9, 0.9]}),
             'pandas', 'test')
    genomes = inStrain.SNVprofile.SNVprofile(loc).get('genome_level_info')['genome'].tolist()
    assert genomes == ['243', 'genome_1']


def test_compare_input_list(tmp_path):
    loc = str(tmp_path / 'inputs.txt')
    with open(loc, 'w') as o:
        o.write("a.IS\n\n# comment\nb.IS\n")
    assert inStrain.compare_controller.parse_input_list([loc, 'c.IS']) == ['a.IS', 'b.IS', 'c.IS']


def test_genome_nucl_diversity_rarefied_weights():
    gdb = pd.DataFrame({
        'scaffold': ['s1', 's2', 's3', 's4', 's5'],
        'genome': ['g1', 'g1', 'g2', 'g3', 'g3'],
        'mm': [0, 0, 0, 0, 0],
        'length': [1000, 1000, 1000, 1000, 1000],
        'breadth': [1.0, 1.0, 1.0, 1.0, 1.0],
        'coverage': [60.0, 10.0, 10.0, 60.0, 55.0],
        'coverage_std': [1.0, 1.0, 1.0, 1.0, 1.0],
        'breadth_minCov': [1.0, 1.0, 1.0, 1.0, 1.0],
        'breadth_rarefied': [0.5, 0.0, 0.0, 0.8, 0.2],
        'nucl_diversity': [0.02, 0.02, 0.02, 0.01, 0.06],
        'nucl_diversity_rarefied': [0.02, np.nan, np.nan, 0.01, 0.06],
        'SNS_count': [0, 0, 0, 0, 0],
        'SNV_count': [0, 0, 0, 0, 0],
        'divergent_site_count': [0, 0, 0, 0, 0],
        'consensus_divergent_sites': [0, 0, 0, 0, 0],
        'population_divergent_sites': [0, 0, 0, 0, 0],
        'SNPs': [0, 0, 0, 0, 0],
    })
    stb = {'s1': 'g1', 's2': 'g1', 's3': 'g2', 's4': 'g3', 's5': 'g3'}
    b2l = {'g1': 2000, 'g2': 1000, 'g3': 2000}

    for func in (
        inStrain.genomeUtilities._genomeLevel_scaffold_info_v3,
        inStrain.genomeUtilities._genome_wide_si_2,
    ):
        out = func(gdb.copy(), stb, b2l).set_index('genome')
        assert np.isclose(out.loc['g1', 'nucl_diversity_rarefied'], 0.02)
        assert pd.isna(out.loc['g2', 'nucl_diversity_rarefied'])
        assert np.isclose(out.loc['g3', 'nucl_diversity_rarefied'], 0.02)
