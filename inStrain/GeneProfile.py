#!/usr/bin/env python

import io
import os
import gzip
import urllib.parse
import csv
import sys
import time
import glob
import logging
import warnings
import argparse
import traceback
import multiprocessing

import Bio
import numpy as np
import pandas as pd
from tqdm import tqdm
from Bio import SeqIO
from Bio.Seq import Seq, MutableSeq
import concurrent.futures
from concurrent import futures
from inStrain import SNVprofile
from collections import defaultdict

try:
    from Bio.Data.CodonTable import standard_dna_table as default_codon_table
except ImportError:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.codonalign.codonalphabet import default_codon_table

import inStrain.SNVprofile
import inStrain.controller
#import inStrain.profileUtilities
import inStrain.logUtils

class Controller():
    '''
    The command line access point to the program
    '''
    def main(self, args):
        '''
        The main method when run on the command line
        '''
        # Parse arguments
        args = self.validate_input(args)

        vargs = vars(args)
        IS = vargs.pop('IS')
        GF = vargs.pop('gene_file')

        # Read the genes file
        logging.debug('Loading genes')
        scaff_2_gene_database, scaff2gene2sequence = parse_genes(GF, fasta=IS.get('fasta_loc'), **vargs)
        GdbP = pd.concat([x for x in scaff_2_gene_database.values()])

        # Calculate all your parallelized gene-level stuff
        name2result = calculate_gene_metrics(IS, GdbP, scaff2gene2sequence, **vargs)

        # Store information
        IS.store('genes_fileloc', GF, 'value', 'Location of genes file that was used to call genes')
        IS.store('genes_table', GdbP, 'pandas', 'Location of genes in the associated genes_file')
        IS.store('genes_coverage', name2result['coverage'], 'pandas', 'Coverage of individual genes')
        IS.store('genes_clonality', name2result['clonality'], 'pandas', 'Clonality of individual genes')
        IS.store('genes_SNP_count', name2result['SNP_density'], 'pandas', 'SNP density and counts of individual genes')
        IS.store('SNP_mutation_types', name2result['SNP_mutation_types'], 'pandas', 'The mutation types of SNPs')

        if vargs.get('store_everything', False):
            IS.store('scaff2gene2sequence', scaff2gene2sequence, 'pickle', 'Dicitonary of scaff -> gene -> nucleotide sequence')

        # Store the output
        IS.generate('gene_info', **vargs)
        IS.generate("SNVs", **vargs)

    def validate_input(self, args):
        '''
        Validate and mess with the arguments a bit
        '''
        # Make sure the IS object is OK and load it
        assert os.path.exists(args.IS)
        args.IS = inStrain.SNVprofile.SNVprofile(args.IS)

        # Set up the logger
        log_loc = args.IS.get_location('log') + 'log.log'
        inStrain.controller.setup_logger(log_loc)

        return args

def gene_profile_worker(gene_cmd_queue, gene_result_queue, single_thread=False):
    '''
    Worker to profile splits
    '''
    while True:
        # Get command
        if not single_thread:
            cmds = gene_cmd_queue.get(True)
        else:
            try:
                cmds = gene_cmd_queue.get(timeout=5)
            except:
                return

        # Process cmd
        GPs = profile_genes_wrapper(cmds)
        gene_result_queue.put(GPs)

def profile_genes_wrapper(cmds):
    '''
    Take a group of commands and run geneprofile
    '''
    results = []
    for cmd in cmds:
        try:
            results.append(profile_genes(cmd.scaffold, **cmd.arguments))
        except Exception as e:
            logging.error("FAILURE GeneException {0}".format(str(cmd.scaffold)))
            logging.error(str(traceback.format_exc()))
            logging.error(str(e))

            results.append(None)
    return results

def calculate_gene_metrics(IS, GdbP, scaff2gene2sequenceP, **kwargs):
    '''
    Calculate the metrics of all genes on a parallelized scaffold-level basis

    IS = Initialized inStrain.SNVprofile
    GdbP = List of gene locations
    gene2sequenceP = Dicitonary of gene -> nucleotide sequence
    '''
    inStrain.logUtils.log_checkpoint("GeneProfile", "calculate_gene_metrics", "start")

    # Get key word arguments for the wrapper
    p = int(kwargs.get('processes', 6))

    # Make a list of scaffolds to profile the genes of
    scaffolds_with_genes = set(GdbP['scaffold'].unique())
    scaffolds_in_IS = set(IS._get_covt_keys())
    scaffolds_to_profile = scaffolds_with_genes.intersection(scaffolds_in_IS)
    logging.info("{0} scaffolds with genes in the input; {1} scaffolds in the IS, {2} to compare".format(
            len(scaffolds_with_genes), len(scaffolds_in_IS), len(scaffolds_to_profile)))

    # Calculate scaffold -> number of genes to profile
    s2g = GdbP['scaffold'].value_counts().to_dict()
    kwargs['s2g'] = s2g

    # Make global objects for the profiling
    inStrain.logUtils.log_checkpoint("GeneProfile", "make_globals", "start")
    global CumulativeSNVtable
    CumulativeSNVtable = IS.get('cumulative_snv_table')
    if len(CumulativeSNVtable) > 0:
        CumulativeSNVtable = CumulativeSNVtable.sort_values('mm')
    else:
        CumulativeSNVtable = pd.DataFrame(columns=['scaffold'])

    global covTs
    covTs = IS.get('covT', scaffolds=scaffolds_to_profile)

    global clonTs
    clonTs = IS.get('clonT', scaffolds=scaffolds_to_profile)

    global scaff2gene2sequence
    scaff2gene2sequence =  scaff2gene2sequenceP

    global Gdb
    Gdb = GdbP
    inStrain.logUtils.log_checkpoint("GeneProfile", "make_globals", "end")

    ctx = multiprocessing.get_context('fork')

    # Generate commands and queue them
    logging.debug('Creating commands')
    cmd_groups = [x for x in iterate_commands(scaffolds_to_profile, Gdb, kwargs)]
    logging.debug('There are {0} cmd groups'.format(len(cmd_groups)))

    inStrain.logUtils.log_checkpoint("GeneProfile", "create_queue", "start")
    gene_cmd_queue = ctx.Queue()
    gene_result_queue = ctx.Queue()
    GeneProfiles = []

    for cmd_group in cmd_groups:
        gene_cmd_queue.put(cmd_group)

    inStrain.logUtils.log_checkpoint("GeneProfile", "create_queue", "end")

    if p > 1:
        logging.debug('Establishing processes')
        processes = []
        for i in range(0, p):
            processes.append(ctx.Process(target=gene_profile_worker, args=(gene_cmd_queue, gene_result_queue)))
        for proc in processes:
            proc.start()

        # Set up progress bar
        pbar = tqdm(desc='Profiling genes: ', total=len(cmd_groups))

        # Get the results
        recieved_profiles = 0
        while recieved_profiles < len(cmd_groups):
            GPs = gene_result_queue.get()
            recieved_profiles += 1
            pbar.update(1)
            for GP in GPs:
                if GP is not None:
                    logging.debug(GP[4])
                    GeneProfiles.append(GP)

        # Close multi-processing
        for proc in processes:
            proc.terminate()

        # Close progress bar
        pbar.close()

    else:
        gene_profile_worker(gene_cmd_queue, gene_result_queue, single_thread=True)
        logging.info("Done profiling genes")

        # Get the genes
        recieved_profiles = 0
        while recieved_profiles < len(cmd_groups):
            logging.debug('going to grab at {0}'.format(recieved_profiles))
            GPs = gene_result_queue.get(timeout=5)
            logging.debug('did a grab at {0}'.format(recieved_profiles))
            recieved_profiles += 1
            for GP in GPs:
                if GP is not None:
                    logging.debug(GP[4])
                    GeneProfiles.append(GP)

    inStrain.logUtils.log_checkpoint("GeneProfile", "return_results", "start")
    name2result = {}
    for i, name in enumerate(['coverage', 'clonality', 'SNP_density', 'SNP_mutation_types']):
        name2result[name] = pd.concat([G[i] for G in GeneProfiles])
    inStrain.logUtils.log_checkpoint("GeneProfile", "return_results", "end")

    inStrain.logUtils.log_checkpoint("GeneProfile", "calculate_gene_metrics", "end")
    return name2result

def profile_genes(scaffold, **kwargs):
    '''
    This is the money that gets multiprocessed

    Relies on having a global "Gdb", "gene2sequence", "CumulativeSNVtable", "covTs", and "clonTs"

    * Calculate the clonality, coverage, linkage, and SNV_density for each gene
    * Determine whether each SNP is synynomous or nonsynonymous
    '''
    # Log
    pid = os.getpid()
    log_message = "\nSpecialPoint_genes {0} PID {1} whole start {2}".format(scaffold, pid, time.time())

    # For testing purposes
    if ((scaffold == 'FailureScaffoldHeaderTesting')):
        assert False

    # Get the list of genes for this scaffold
    gdb = Gdb[Gdb['scaffold'] == scaffold]

    # Calculate gene-level coverage
    log_message += "\nSpecialPoint_genes {0} PID {1} coverage start {2}".format(scaffold, pid, time.time())
    if scaffold not in covTs:
        logging.info("{0} isnt in covT!".format(scaffold))
        cdb = pd.DataFrame()
    else:
        covT = covTs[scaffold]
        cdb = calc_gene_coverage(gdb, covT)
        del covT
    log_message += "\nSpecialPoint_genes {0} PID {1} coverage end {2}".format(scaffold, pid, time.time())

    # Calculate gene-level clonality
    log_message += "\nSpecialPoint_genes {0} PID {1} clonality start {2}".format(scaffold, pid, time.time())
    if scaffold not in clonTs:
        logging.info("{0} isnt in clovT!".format(scaffold))
        cldb = pd.DataFrame()
    else:
        clonT = clonTs[scaffold]
        cldb = calc_gene_clonality(gdb, clonT)
        del clonT
    log_message += "\nSpecialPoint_genes {0} PID {1} clonality end {2}".format(scaffold, pid, time.time())

    # Determine whether SNPs are synonmous or non-synonmous
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_character start {2}".format(scaffold, pid, time.time())
    Ldb = CumulativeSNVtable[CumulativeSNVtable['scaffold'] == scaffold]
    if len(Ldb) == 0:
        sdb = pd.DataFrame()
    else:
        sdb = Characterize_SNPs_wrapper(Ldb, gdb, scaff2gene2sequence[scaffold])
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_character end {2}".format(scaffold, pid, time.time())

    # Calculate gene-level SNP counts
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts start {2}".format(scaffold, pid, time.time())
    if len(Ldb) == 0:
        ldb = pd.DataFrame()
        sublog = ''
    else:
        #ldb = calc_gene_snp_density(gdb, Ldb)
        ldb, sublog = calc_gene_snp_counts(gdb, Ldb, sdb, scaff2gene2sequence[scaffold], scaffold=scaffold)
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts end {2}".format(scaffold, pid, time.time())
    log_message += sublog

    log_message += "\nSpecialPoint_genes {0} PID {1} whole end {2}".format(scaffold, pid, time.time())

    results = (cdb, cldb, ldb, sdb, log_message)

    return results

def profile_genes_from_profile(scaffold, gdb, covT, clonT, Ldb, gene2sequence):
    '''
    Call profile genes from elsewhere

    Arguments:
        scaffold = name of scaffold
        gdb = gene_datatable
        covT = covT for this scaffold
        clonT = clonT for this scaffold
        Ldb = cumulative SNP table for this scaffold

    * Calculate the clonality, coverage, linkage, and SNV_density for each gene
    * Determine whether each SNP is synynomous or nonsynonymous
    '''
    # Log
    log = inStrain.logUtils.get_worker_log('ProfileGenes', scaffold, 'start')

    # For testing purposes
    if ((scaffold == 'FailureScaffoldHeaderTesting')):
        assert False

    # Calculate gene-level coverage
    #log_message += "\nSpecialPoint_genes {0} PID {1} coverage start {2}".format(scaffold, pid, time.time())
    cdb = calc_gene_coverage(gdb, covT)
    #log_message += "\nSpecialPoint_genes {0} PID {1} coverage end {2}".format(scaffold, pid, time.time())

    # Calculate gene-level clonality
    # log_message += "\nSpecialPoint_genes {0} PID {1} clonality start {2}".format(scaffold, pid, time.time())
    cldb = calc_gene_clonality(gdb, clonT)
    # log_message += "\nSpecialPoint_genes {0} PID {1} clonality end {2}".format(scaffold, pid, time.time())

    # Determine whether SNPs are synonmous or non-synonmous
    #log_message += "\nSpecialPoint_genes {0} PID {1} SNP_character start {2}".format(scaffold, pid, time.time())
    sdb = Characterize_SNPs_wrapper(Ldb, gdb, gene2sequence)
    #log_message += "\nSpecialPoint_genes {0} PID {1} SNP_character end {2}".format(scaffold, pid, time.time())

    # Calculate gene-level SNP counts
    #log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts start {2}".format(scaffold, pid, time.time())
    ldb, sublog = calc_gene_snp_counts(gdb, Ldb, sdb, gene2sequence, scaffold=scaffold)
    #log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts end {2}".format(scaffold, pid, time.time())
    #log_message += sublog

    log += inStrain.logUtils.get_worker_log('ProfileGenes', scaffold, 'end')

    results = (cdb, cldb, ldb, sdb, log)

    return results

def calc_gene_coverage(gdb, covT):
    '''
    Gene-level and mm-level coverage
    '''
    table = defaultdict(list)

    for mm, cov in iterate_covT_mms(covT):
        if len(cov) == 0:
            continue

        for i, row in gdb.iterrows():
            gcov = cov.loc[int(row['start']):int(row['end'])]
            gLen = abs(row['end'] - row['start']) + 1

            table['gene'].append(row['gene'])
            table['coverage'].append(gcov.sum() / gLen)
            table['breadth'].append(len(gcov) / gLen)
            table['mm'].append(mm)

    return pd.DataFrame(table)

def iterate_clonT_mms(clonT):
    p2c = {}
    mms = sorted([int(mm) for mm in list(clonT.keys())])
    for mm in mms:
        for pos, val in clonT[mm].items():
            p2c[pos] = val

        inds = []
        vals = []
        for ind in sorted(p2c.keys()):
            inds.append(ind)
            vals.append(p2c[ind])

        yield mm, pd.Series(data = vals, index = np.array(inds).astype('int'), dtype='float64')

def iterate_covT_mms(clonT):
    counts = pd.Series(dtype='float64')
    mms = sorted([int(mm) for mm in list(clonT.keys())])
    for mm in mms:
        count = clonT[mm]
        counts = counts.add(count, fill_value=0)
        yield mm, counts

def calc_gene_clonality(gdb, clonT):
    '''
    Gene-level and mm-level clonality
    '''
    table = defaultdict(list)

    for mm, cov in iterate_clonT_mms(clonT):
        if len(cov) == 0:
            continue

        for i, row in gdb.iterrows():
            gcov = cov.loc[int(row['start']):int(row['end'])]
            gLen = abs(row['end'] - row['start']) + 1

            table['gene'].append(row['gene'])

            try:
                microdiversity = 1 - gcov.mean()
            except :
                microdiversity = np.nan

            #table['clonality'].append(gcov.mean())
            table['nucl_diversity'].append(microdiversity)
            table['breadth_minCov'].append(len(gcov) / gLen)
            table['mm'].append(mm)

    return pd.DataFrame(table)
#
# def calc_gene_snp_density(gdb, ldb):
#     '''
#     Gene-level and mm-level clonality
#     '''
#     table = defaultdict(list)
#
#     for mm in sorted(ldb['mm'].unique()):
#         db = ldb[ldb['mm'] <= mm].drop_duplicates(subset=['scaffold', 'position'], keep='last')
#         cov = db.set_index('position')['ref_base'].sort_index()
#         if len(cov) == 0:
#             continue
#
#         for i, row in gdb.iterrows():
#             gcov = cov.loc[int(row['start']):int(row['end'])]
#             gLen = abs(row['end'] - row['start']) + 1
#
#             table['gene'].append(row['gene'])
#             table['SNPs_per_bp'].append(len(gcov) / gLen)
#             table['mm'].append(mm)
#
#     return pd.DataFrame(table)



def count_sites(seq, k=1, codon_table=None):
    '''
    From a nucleotide sequence and codon table, calculate S and N sites
    '''
    codon_lst = convert_to_codons(seq)

    if codon_table is None:
        codon_table = default_codon_table
    S_site = 0.0  # synonymous sites
    N_site = 0.0  # non-synonymous sites
    purine = ('A', 'G')
    pyrimidine = ('T', 'C')
    base_tuple = ('A', 'T', 'C', 'G')
    for codon in codon_lst:
        neighbor_codon = {'transition': [], 'transversion': []}
        # classify neighbor codons
        codon = codon.replace('U', 'T')
        if codon == '---':
            continue
        if 'N' in codon:
            continue
        for n, i in enumerate(codon):
            for j in base_tuple:
                if i == j:
                    pass
                elif i in purine and j in purine:
                    codon_chars = [c for c in codon]
                    codon_chars[n] = j
                    this_codon = ''.join(codon_chars)
                    neighbor_codon['transition'].append(this_codon)
                elif i in pyrimidine and j in pyrimidine:
                    codon_chars = [c for c in codon]
                    codon_chars[n] = j
                    this_codon = ''.join(codon_chars)
                    neighbor_codon['transition'].append(this_codon)
                else:
                    codon_chars = [c for c in codon]
                    codon_chars[n] = j
                    this_codon = ''.join(codon_chars)
                    neighbor_codon['transversion'].append(this_codon)
        # count synonymous and non-synonymous sites
        #codon = codon.replace('T', 'U')
        if (codon in ['TAG', 'TAA', 'TGA']):
            #print("STOP DETECTED")
            continue
        aa = codon_table.forward_table[codon]
        this_codon_N_site = this_codon_S_site = 0
        for neighbor in neighbor_codon['transition']:
            if neighbor in codon_table.stop_codons:
                this_codon_N_site += 1
            elif codon_table.forward_table[neighbor] == aa:
                this_codon_S_site += 1
            else:
                this_codon_N_site += 1
        for neighbor in neighbor_codon['transversion']:
            if neighbor in codon_table.stop_codons:
                this_codon_N_site += k
            elif codon_table.forward_table[neighbor] == aa:
                this_codon_S_site += k
            else:
                this_codon_N_site += k
        norm_const = (this_codon_N_site + this_codon_S_site)/3
        S_site += float(this_codon_S_site) / float(norm_const)
        N_site += float(this_codon_N_site) / float(norm_const)
    return (S_site, N_site)

def convert_to_codons(seq):
    codons = []
    for c in zip(*(iter(seq),) * 3):
        co = ''.join(c)
        assert len(co) == 3
        codons.append(co)
    return codons

def calc_gene_snp_counts(gdb, ldb, sdb, gene2sequence, scaffold=None):
    '''
    Count the number of SNPs in each gene, as well as N and S sites

    RELIES ON HAVING gene2sequence AS A GLOBAL (needed for multiprocessing speed)

    Argumnets:
        gdb = table of genes
        ldb = Raw cumulative snp table for a single scaffold (mm-level)
        sdb = SNP table with N and S and I annotated
    '''
    if len(ldb) == 0:
        return pd.DataFrame(), ''

    pid = os.getpid()

    # Merge ldb and sdb
    if len(sdb) == 0:
        # No site on this scaffold has any alleles passing the filters (all allele_count == 0), so there are no
        # mutations to characterize. The sites still count as divergent sites
        xdb = ldb.reset_index(drop=True).assign(mutation_type=None, gene=None)
    else:
        xdb = pd.merge(ldb, sdb[['position', 'mutation_type', 'gene']],
                on=['position'], how='left').reset_index(drop=True)

    # Calculate counts of N and S sites
    log_message = "\nSpecialPoint_genes {0} PID {1} SNP_counts_SiteCalc start {2}".format(scaffold, pid, time.time())
    table = defaultdict(list)
    for i, row in gdb.iterrows():
        try:
            S_site, N_site = count_sites(gene2sequence[row['gene']])
        except:
            S_site = np.nan
            N_site = np.nan

        table['gene'].append(row['gene'])
        table['S_sites'].append(S_site)
        table['N_sites'].append(N_site)
    SiteDb = pd.DataFrame(table)
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts_SiteCalc end {2}".format(scaffold, pid, time.time())

    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts_geneCalc start {2}".format(scaffold, pid, time.time())
    table = defaultdict(list)
    for mm in sorted(xdb['mm'].unique()):
        # Filter to this mm level and set up for quick indexing
        fdb = xdb[xdb['mm'] <= mm].sort_values('mm').drop_duplicates(subset=['scaffold', 'position'], keep='last').sort_values('position').set_index('position')

        for i, row in gdb.iterrows():
            # Calculate gene length
            gLen = abs(row['end'] - row['start']) + 1

            # Subset to this gene
            db = fdb.loc[int(row['start']):int(row['end'])]

            # Report summary stuff
            table['mm'].append(mm)
            table['gene'].append(row['gene'])
            table['gene_length'].append(gLen)
            table['divergent_site_count'].append(len(db))

            # Report type counts (SNS = 1 allele; SNV = more than 1 allele, same as at the scaffold level)
            for name, is_type in zip(['SNS', 'SNV'], [db['allele_count'] == 1, db['allele_count'] > 1]):
                table['{0}_count'.format(name)].append(len(db[is_type]))

                for snp_type in ['N', 'S']:
                    table["{0}_{1}_count".format(name, snp_type)].append(
                    len(db[is_type & (db['mutation_type'] == snp_type)]))

    GGdb = pd.DataFrame(table).merge(SiteDb, on='gene', how='left').reset_index(drop=True)
    log_message += "\nSpecialPoint_genes {0} PID {1} SNP_counts_geneCalc end {2}".format(scaffold, pid, time.time())

    # Calculate dn/ds
    GGdb['dNdS_substitutions'] = [((nC/nS) / (sC/sS)) if ((sC > 0) & (sS > 0)) else np.nan for nC, nS, sC, sS in zip(
                                GGdb['SNS_N_count'], GGdb['N_sites'],
                                GGdb['SNS_S_count'], GGdb['S_sites'])]
    GGdb['pNpS_variants'] = [((nC/nS) / (sC/sS)) if ((sC > 0) & (sS > 0)) else np.nan for nC, nS, sC, sS in zip(
                                    GGdb['SNV_N_count'], GGdb['N_sites'],
                                    GGdb['SNV_S_count'], GGdb['S_sites'])]
    # GGdb['SNPs_per_bp'] = [x/y if y > 0 else np.nan for x, y in \
    #                     zip(GGdb['divergent_site_count'], GGdb['gene_length'])]

    return GGdb, log_message

def Characterize_SNPs_wrapper(Ldb, gdb, gene2sequence):
    '''
    A wrapper for characterizing SNPs

    RELIES ON HAVING gene2sequence AS A GLOBAL (needed for multiprocessing speed)

    Arguments:
        Ldb = CumulativeSNVtable for a single scaffold
        gdb = table of genes

    Returns:
        Sdb = The Cumulative SNV table with extra information added
    '''
    if len(Ldb) == 0:
        return pd.DataFrame()

    # Get a non-nonredundant list of SNPs (the highest mm, to match the SNVs.tsv output)
    Sdb = Ldb.sort_values('mm').drop_duplicates(subset=['scaffold', 'position'], keep='last')\
                .sort_index().drop(columns=['mm'])
    Sdb['position'] = Sdb['position'].astype(int)

    # Filter out SNPs that shouldn't be profiled like this
    # Sdb = Sdb[Sdb['cryptic'] == False]
    # Sdb = Sdb.drop(columns="cryptic")

    if 'morphia' in Sdb.columns:
        col = 'morphia'
    else:
        col = 'allele_count'
    Sdb[col] = Sdb[col].astype(int)
    # Sites with more than 2 alleles are characterized using the consensus and variant (2nd most common) base
    Sdb = Sdb[Sdb[col] > 0]

    # Make sure some SNPs to profile remain
    if len(Sdb) == 0:
        return pd.DataFrame()

    # Characterize
    sdb = characterize_SNPs(gdb, Sdb, gene2sequence)
    assert len(Sdb) == len(sdb)
    sdb = pd.merge(Sdb, sdb, on=['position'], how='left').reset_index(drop=True)

    # Return
    return sdb

def characterize_SNPs(gdb, Sdb, gene2sequence):
    '''
    Determine the type of SNP (synonymous, non-synynomous, or intergenic)

    RELIES ON HAVING gene2sequence AS A GLOBAL (needed for multiprocessing speed)
    '''
    table = defaultdict(list)
    for i, row in Sdb.iterrows():
        db = gdb[(gdb['start'] <= row['position']) & (gdb['end'] >= row['position'])]
        if len(db) == 0:
            table['position'].append(row['position'])
            table['mutation_type'].append('I')
            table['mutation'].append('')
            table['gene'].append('')
        elif len(db) > 1:
            table['position'].append(row['position'])
            table['mutation_type'].append('M')
            table['mutation'].append('')
            table['gene'].append(','.join(db['gene'].tolist()))
        else:
            # Get the original sequence
            original_sequence = gene2sequence[db ['gene'].tolist()[0]]
            if db['direction'].tolist()[0] == '-1':
                original_sequence = original_sequence.reverse_complement()

            # Make the new sequence
            snp_start = row['position'] - db['start'].tolist()[0]
            new_sequence = MutableSeq(str(original_sequence))
            try:
                new_sequence[snp_start] = row['con_base']
            except:
                print(f'ERROR!! {row} {db["gene"].tolist()[0]} {len(new_sequence)}\n{new_sequence}\n{db}')

            if new_sequence[snp_start] == original_sequence[snp_start]:
                new_sequence[snp_start] = row['var_base']
            new_sequence = Seq(str(new_sequence))

            # Translate
            if db['direction'].tolist()[0] == '-1':
                old_aa_sequence = original_sequence.reverse_complement().translate()
                new_aa_sequence = new_sequence.reverse_complement().translate()
            else:
                old_aa_sequence = original_sequence.translate()
                new_aa_sequence = new_sequence.translate()

            # old_aa_sequence = original_sequence.translate()
            # new_aa_sequence = new_sequence.translate()

            # Find mutation
            mut_type = 'S'
            mut = 'S:' + str(snp_start)
            for aa in range(0, len(old_aa_sequence)):
                if new_aa_sequence[aa] != old_aa_sequence[aa]:
                    mut_type = 'N'
                    mut = 'N:' + str(old_aa_sequence[aa]) + str(snp_start) + str(new_aa_sequence[aa])
                    break

            # Store
            table['position'].append(row['position'])
            table['mutation_type'].append(mut_type)
            table['mutation'].append(mut)
            table['gene'].append(db['gene'].tolist()[0])

    return pd.DataFrame(table)

def iterate_commands(scaffolds_to_profile, Gdb, kwargs):
    '''
    Break into individual scaffolds
    '''
    processes = kwargs.get('processes', 6)
    s2g = kwargs.get('s2g', None)
    SECONDS = min(60, sum(calc_estimated_runtime(s2g[scaffold]) for scaffold in scaffolds_to_profile)/(processes+1))

    cmds = []
    seconds = 0
    for scaffold, gdb in Gdb.groupby('scaffold'):
        if scaffold not in scaffolds_to_profile:
            continue

        # make this comammand
        cmd = Command()
        cmd.scaffold = scaffold
        cmd.arguments = kwargs

        # Add estimated seconds
        seconds += calc_estimated_runtime(s2g[scaffold])
        cmds.append(cmd)

        # See if you're done
        if seconds >= SECONDS:
            yield cmds
            seconds = 0
            cmds = []

    yield cmds

def calc_estimated_runtime(pairs):
    SLOPE_CONSTANT = 0.01
    return pairs * SLOPE_CONSTANT



class Command():
    def __init__(self):
        pass

def parse_genes(gene_file_loc, scaff2sequence=None, fasta=None, **kwargs):
    '''
    Parse a file of genes based on the file extention.

    Currently supported extentions are:
        .fna / .fa / .fasta / .ffn (prodigal nucleotide genes)
        .gff / .gff3 (GFF3, e.g. from Bakta, Prokka, NCBI or prodigal -f gff)
        .gb / .gbk / .gbff (genbank)

    GFF3 files only list coordinates, so gene sequences are taken from a ##FASTA section in the file if
    there is one, otherwise from scaff2sequence (scaffold -> sequence) or the .fasta file at fasta

    Methods return a table of genes (Gdb) and a dictionary of gene -> sequence
    '''
    lower = gene_file_loc.lower()
    if lower.endswith('.gz'):
        lower = lower[:-3]

    if lower.endswith(('.fna', '.fa', '.fasta', '.ffn')):
        return parse_prodigal_genes(gene_file_loc)

    elif lower.endswith(('.gff', '.gff3')):
        return parse_gff_genes(gene_file_loc, scaff2sequence=scaff2sequence, fasta=fasta)

    elif lower.endswith(('.gb', '.gbk', '.gbff')):
        return parse_genbank_genes(gene_file_loc)

    else:
        message = "I dont know how to process gene file {0}; it should end in .fna (prodigal), " \
                  ".gff / .gff3, or .gb / .gbk (genbank)".format(gene_file_loc)
        logging.error(message)
        raise Exception(message)

def _open_maybe_gzipped(loc):
    if loc.endswith('.gz'):
        return gzip.open(loc, 'rt')
    return open(loc, 'r')

def _parse_gff_attributes(column):
    attributes = {}
    for item in column.strip().split(';'):
        if '=' not in item:
            continue
        key, value = item.split('=', 1)
        attributes[key.strip()] = urllib.parse.unquote(value.strip())
    return attributes

def parse_gff_genes(gff_loc, scaff2sequence=None, fasta=None):
    '''
    Parse the CDS features of a GFF3 file

    Gene names come from the ID attribute (falling back to locus_tag, then Name). GFF3 coordinates are
    1-based and inclusive; they're converted to 0-based here, as for prodigal genes. CDSs split over
    multiple lines (e.g. programmed frameshifts) are skipped, since they can't be profiled as one stretch
    '''
    cds_rows = []
    fasta_lines = []
    in_fasta = False
    with _open_maybe_gzipped(gff_loc) as o:
        for line in o:
            if in_fasta:
                fasta_lines.append(line)
                continue
            if line.startswith('##FASTA'):
                in_fasta = True
                continue
            if line.startswith('#') or (line.strip() == ''):
                continue

            cols = line.rstrip('\n').split('\t')
            if (len(cols) < 9) or (cols[2] != 'CDS'):
                continue
            cds_rows.append(cols)

    # Get the scaffold sequences
    if len(fasta_lines) > 0:
        scaff2sequence = {r.id: r.seq.upper() for r in SeqIO.parse(io.StringIO(''.join(fasta_lines)), 'fasta')}
    elif scaff2sequence is None:
        if fasta is None:
            message = "The GFF file {0} has no ##FASTA section, so the .fasta file is needed to get gene sequences".format(gff_loc)
            logging.error(message)
            raise Exception(message)
        scaff2sequence = {r.id: r.seq.upper() for r in SeqIO.parse(fasta, 'fasta')}

    # Group CDS rows by gene
    gene2rows = defaultdict(list)
    for cols in cds_rows:
        attributes = _parse_gff_attributes(cols[8])
        gene = attributes.get('ID', attributes.get('locus_tag', attributes.get('Name')))
        if gene is None:
            gene = "{0}_{1}_{2}".format(cols[0], cols[3], cols[4])
        gene2rows[gene].append((cols, attributes))

    scaff2geneinfo = {}
    scaff2gene2sequence = {}
    skipped = defaultdict(int)
    for gene, rows in gene2rows.items():
        if len(rows) > 1:
            skipped['split into multiple parts'] += 1
            continue
        cols, attributes = rows[0]

        scaffold = cols[0]
        if scaffold not in scaff2sequence:
            skipped['on a scaffold not in the .fasta file'] += 1
            continue
        if cols[6] not in ['+', '-']:
            skipped['without a strand'] += 1
            continue

        start = int(cols[3]) - 1
        end = int(cols[4]) - 1
        direction = '1' if cols[6] == '+' else '-1'
        partial = (attributes.get('partial', '00').lower() not in ['00', 'false']) | \
                  ('start_range' in attributes) | ('end_range' in attributes)

        seq = Seq(str(scaff2sequence[scaffold][start:end + 1]))
        if direction == '-1':
            seq = seq.reverse_complement()

        if scaffold not in scaff2geneinfo:
            scaff2geneinfo[scaffold] = defaultdict(list)
            scaff2gene2sequence[scaffold] = {}
        table = scaff2geneinfo[scaffold]

        table['gene'].append(gene)
        table['scaffold'].append(scaffold)
        table['direction'].append(direction)
        table['partial'].append(partial)
        table['start'].append(start)
        table['end'].append(end)
        scaff2gene2sequence[scaffold][gene] = seq

    for reason, count in skipped.items():
        logging.warning("Skipped {0} CDSs in {1} {2}".format(count, gff_loc, reason))

    for scaff in list(scaff2geneinfo.keys()):
        scaff2geneinfo[scaff] = pd.DataFrame(scaff2geneinfo[scaff])

    return scaff2geneinfo, scaff2gene2sequence

def parse_prodigal_genes(gene_fasta):
    '''
    Parse the prodigal .fna file

    Return a datatable with gene info and a dictionary of gene -> sequence
    '''
    scaff2gene2sequence = {}
    scaff2geneinfo = {}
    for record in SeqIO.parse(gene_fasta, 'fasta'):
        gene = str(record.id)
        scaff = "_".join(gene.split("_")[:-1])

        if scaff not in scaff2geneinfo:
            scaff2geneinfo[scaff] = defaultdict(list)
        table = scaff2geneinfo[scaff]

        table['gene'].append(gene)
        table['scaffold'].append(scaff)
        table['direction'].append(record.description.split("#")[3].strip())
        table['partial'].append('partial=01' in record.description)

        # NOTE: PRODIGAL USES A 1-BASED INDEX AND WE USE 0, SO CONVERT TO 0 HERE
        start = int(record.description.split("#")[1].strip())-1
        end = int(record.description.split("#")[2].strip())-1
        table['start'].append(start)
        table['end'].append(end)

        if scaff not in scaff2gene2sequence:
            scaff2gene2sequence[scaff] = {}
        scaff2gene2sequence[scaff][gene] = record.seq

        # Ensure the start and ends are parsed correctly
        if (end - start) + 1 != len(record.seq):
            logging.error(f"ERROR PARSING GENE {gene}; start={start} end={end} length={len(record.seq)}")
            logging.error(f"Make sure that you report genes with 1-based indexing and with an INCLUSIVE end")


    scaffs = list(scaff2geneinfo.keys())
    for scaff in scaffs:
        scaff2geneinfo[scaff] = pd.DataFrame(scaff2geneinfo[scaff])

    return scaff2geneinfo, scaff2gene2sequence

def parse_genbank_genes(gene_file, gene_name=None):
    '''
    Parse a genbank file. Gets features marked as CDS

    Gene names come from the locus_tag qualifier (falling back to gene, then protein_id), or from
    gene_name if given
    '''
    name_qualifiers = [gene_name] if gene_name is not None else ['locus_tag', 'gene', 'protein_id']

    scaff2geneinfo = {}
    scaff2gene2sequence = {}
    for record in SeqIO.parse(gene_file, 'gb'):
        scaffold = record.id
        for i, feature in enumerate(record.features):
            if feature.type == 'CDS':
                gene = None
                for q in name_qualifiers:
                    if q in feature.qualifiers:
                        gene = feature.qualifiers[q][0]
                        break
                if gene is None:
                    gene = "{0}_CDS_{1}".format(scaffold, i)

                loc = feature.location
                if loc.strand not in [1, -1]:
                    logging.warning("Skipping CDS {0} in {1}; it has no strand".format(gene, gene_file))
                    continue
                if type(loc) is Bio.SeqFeature.CompoundLocation:
                    partial = 'compound'
                else:
                    partial = False

                if scaffold not in scaff2geneinfo:
                    scaff2geneinfo[scaffold] = defaultdict(list)
                table = scaff2geneinfo[scaffold]

                table['gene'].append(gene)
                table['scaffold'].append(scaffold)
                table['direction'].append(str(int(loc.strand)))
                table['partial'].append(partial)

                table['start'].append(int(loc.start))
                table['end'].append(int(loc.end) - 1)

                if scaffold not in scaff2gene2sequence:
                    scaff2gene2sequence[scaffold] = {}
                scaff2gene2sequence[scaffold][gene] = feature.location.extract(record).seq

    scaffs = list(scaff2geneinfo.keys())
    for scaff in scaffs:
        scaff2geneinfo[scaff] = pd.DataFrame(scaff2geneinfo[scaff])

    return scaff2geneinfo, scaff2gene2sequence

def get_gene_info(IS,  ANI_level=0):
    #IS = inStrain.SNVprofile.SNVprofile(IS_loc)

     # Get the mm level
    mm = _get_mm(IS, ANI_level)

    # Load all genes
    Gdb = IS.get('genes_table')

    # Load coverage, clonality, and SNPs
    for thing in ['genes_coverage', 'genes_clonality', 'genes_SNP_count']:
        db = IS.get(thing)
        if db is None:
            logging.debug('Skipping {0} gene calculation; you have none'.format(thing))
            continue
        if len(db) == 0:
            logging.debug('Skipping {0} gene calculation; you have none'.format(thing))
            continue
        db = db[db['mm'] <= mm].sort_values('mm').drop_duplicates(subset=['gene'], keep='last')
        del db['mm']
        Gdb = pd.merge(Gdb, db, on='gene', how='left')

    Gdb['min_ANI'] = ANI_level

    return Gdb

def _get_mm(IS, ANI):
    '''
    Get the mm corresponding to an ANI level in an IS
    '''
    if ANI > 1:
        ANI = ANI / 100

    rLen = IS.get('mapping_info')['mean_pair_length'].tolist()[0]
    mm = int(round((rLen - (rLen * ANI))))
    return mm
