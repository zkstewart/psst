#!/usr/bin/env python3

# psst.py provides a frontend interface for submitting a variety of
# jobs to the QUT HPC.
# Copyright (C) 2026 Zachary Kenneth Stewart

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import os, argparse, sys

sys.path.append(os.path.dirname(os.path.realpath(__file__))) # realpath allows running via a symlink
from modules.validation import \
    validate_as, \
        validate_as_hifiasm, validate_as_revcomp, validate_as_scaffolding, validate_as_braker3, \
    validate_at, \
        validate_at_generate, \
    validate_b, \
        validate_b_run, \
            validate_b_run_mmseqs2, \
    validate_bc, \
        validate_bc_dorado, \
    validate_bs, \
        validate_bs_download, validate_bs_prepare, validate_bs_archive, \
    validate_bi, \
        validate_bi_cluster, \
    validate_c, \
        validate_c_short, validate_c_giraffe, validate_c_nanopore, validate_c_filter, \
    validate_cl, \
        validate_cl_mmseqs2, validate_cl_cdhit, \
    validate_h, \
        validate_h_contacts, \
    validate_m, \
        validate_m_short, validate_m_giraffe, validate_m_nanopore, \
        validate_m_index, \
            validate_m_index_bwa, validate_m_index_salmon, validate_m_index_star, validate_m_index_giraffe, \
        validate_m_rna, \
            validate_m_rna_salmon, validate_m_rna_star, \
    validate_pg, \
        validate_pg_create, \
    validate_qc, \
        validate_qc_library, \
            validate_qc_library_trim, validate_qc_library_fastqc, validate_qc_library_kraken2, validate_qc_library_smudgeplot, \
    validate_sra, \
        validate_sra_download, \
    validate_pbs_submission, validate_pbs_job, RPID_SHORTCUTS
from modules.annotable import annotable_generate
from modules.assembly import assembly_hifiasm, assembly_revcomp, assembly_scaffolding, assembly_braker3
from modules.basecalling import basecalling_dorado
from modules.basespace import basespace_download, basespace_prepare, basespace_archive
from modules.binge import binge_cluster
from modules.blast import blast_run_mmseqs2
from modules.calling import call_variants, call_filter
from modules.clustering import clustering_mmseqs2, clustering_cdhit
from modules.hic import hic_contacts
from modules.pangenome import pangenome_create
from modules.qc import qc_library_trim, qc_library_fastqc, qc_library_kraken2, qc_library_smudgeplot
from modules.sra import sra_download
from modules.mapping import map_short, map_giraffe, map_index_giraffe, map_index_bwa, map_index_salmon, map_index_star, map_rna_salmon, map_rna_star, map_nanopore
from modules.locations import MMSEQS_DIR, VARSCRIPT_DIR, ANNOTARIUM_DIR, COMPLEASM_DIR, DORADO_DIR, BASESPACE_DIR, BINGE_DIR, SRATOOLS_DIR, CDHIT_DIR, PAF2DOTPLOT_DIR, \
    THREEDDNA_DIR, PAIRTOOLS_CONDA_ENV, CACTUS_CONDA_ENV, READQC_CONDA_ENV, FASTQC_MODULE, KRAKEN2_CONDA_ENV, SMUDGEPLOT_CONDA_ENV, SALMON_DIR, STAR_MODULE, MINIMAP2_DIR, CHOPPER_DIR, VG_DIR, BRAKER3_SIF, \
    REFSEQ_PLANT_FASTA, UNIREF90_FASTA, IDMAPPING_FILE, OBO_FILE, BRAKER_PROTEINS_FASTA, KRAKEN2_DB, \
    REFERENCE_FASTA
from _version import __version__

# Argument conventions:
# - All default values are set in the parser; help text should reference them with
#   %(default)s so the help can never disagree with the actual default.
# - Arguments whose values are checked by validation (e.g., file or program locations)
#   should use action=UserSet. Validation only checks values the user explicitly gave,
#   so default locations on the HPC are never checked.
# - Arguments without a sensible default should default to None, which leaves an
#   '@@field@@' placeholder in the job script for the user to fill in.
# - Argument dests must not reuse names used by psst itself to route arguments (e.g.,
#   'mode' and the other subparser dests, 'func', 'scriptSuffix', 'pbsMode', 'userSet').
# - Each leaf parser must set_defaults(func=<job function>). Single-job modes use
#   add_pbs_arguments() and must also set_defaults(scriptSuffix=<str>); multi-job modes
#   use add_pbs_submission_arguments() with add_pbs_resource_arguments() per job, and
#   validate their own job resources and script locations. Modes which do not write
#   job scripts (e.g., wrappers that run a script immediately) use neither.

class UserSet(argparse.Action):
    '''
    Stores an argument's value and records its dest in namespace.userSet, allowing
    validation to distinguish user-specified values from defaults.
    '''
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, values)
        if not hasattr(namespace, "userSet"):
            namespace.userSet = set()
        namespace.userSet.add(self.dest)

def check_reserved_dests(parser):
    '''
    Raises an error if any argument's dest reuses a name psst relies on to route
    arguments (i.e., subparser dests and names set via set_defaults()), since argparse
    would otherwise silently overwrite the routing value.
    
    Parameters:
        parser -- the top-level argparse.ArgumentParser.
    '''
    reserved = {"func", "scriptSuffix", "pbsMode", "userSet"}
    def _walk(parser):
        for action in parser._actions:
            if isinstance(action, argparse._SubParsersAction):
                reserved.add(action.dest)
                for subparser in action.choices.values():
                    yield from _walk(subparser)
            else:
                yield parser.prog, action.dest
    argDests = list(_walk(parser)) # also populates reserved
    for prog, dest in argDests:
        if dest in reserved:
            raise ValueError(f"'{prog}' has an argument with dest '{dest}', which is reserved by psst")

def add_pbs_resource_arguments(parser, walltime, mem, cpus, step=None, title=None):
    '''
    Adds PBS resource arguments for one job with job-specific default values.
    
    Parameters:
        parser -- an argparse.ArgumentParser (or argument group) to add arguments to.
        walltime -- a string of the default walltime in 'HH:MM:SS' format.
        mem -- a string of the default memory request (e.g., '70G').
        cpus -- an int of the default number of CPUs to request.
        step -- OPTIONAL; a string naming the job within a multi-job mode (e.g., 'p1'),
                giving arguments like '--p1-cpus' with dest 'p1Cpus'; default == None,
                giving arguments like '--cpus' with dest 'cpus'.
        title -- OPTIONAL; a string describing the job for an argument group heading;
                 if given, arguments are added to a new group within parser.
    '''
    if title != None:
        parser = parser.add_argument_group(title)
    flag = (lambda name: f"--{step}-{name}") if step != None else (lambda name: f"--{name}")
    dest = (lambda name: f"{step}{name.capitalize()}") if step != None else (lambda name: name)
    
    parser.add_argument(flag("cpus"), dest=dest("cpus"),
                        required=False,
                        type=int,
                        help="""Optionally, specify the number of CPUs to request;
                        default == %(default)s""",
                        default=cpus)
    parser.add_argument(flag("mem"), dest=dest("mem"),
                        required=False,
                        help="""Optionally, specify the memory to request;
                        default == '%(default)s'""",
                        default=mem)
    parser.add_argument(flag("walltime"), dest=dest("walltime"),
                        required=False,
                        help="""Optionally, specify the walltime to request in 'H', 'H:MM',
                        or 'H:MM:SS' format (max 48 hours); default == '%(default)s'""",
                        default=walltime)

def add_rpid_argument(parser):
    '''
    Adds the required RPID argument; used by add_pbs_submission_arguments() and by
    any mode which passes an RPID to a script that writes its own job scripts.
    
    Parameters:
        parser -- an argparse.ArgumentParser (or argument group) to add arguments to.
    '''
    shortcuts = ", ".join(f"{k}={v}" for k, v in RPID_SHORTCUTS.items())
    parser.add_argument("--rpid", dest="rpid",
                        required=True,
                        help=f"""Research Project ID (RPID) to attach to the job via '#PBS -P';
                        accepts a full RPID or a shortcut ({shortcuts})""")

def add_pbs_submission_arguments(parser):
    '''
    Adds PBS submission arguments common to all modes to a leaf subparser.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
    '''
    parser.set_defaults(pbsMode="multi") # add_pbs_arguments() overrides this
    g = parser.add_argument_group("PBS submission arguments")
    add_rpid_argument(g)
    g.add_argument("--qsub", dest="qsub",
                   required=False,
                   action="store_true",
                   help="""Optionally, submit the job script with qsub after
                   writing it""",
                   default=False)
    
    d = g.add_mutually_exclusive_group()
    d.add_argument("--afterok", dest="afterok",
                   required=False,
                   nargs="+",
                   help="""Optionally, specify one or more job IDs which must complete
                   successfully before this job starts""",
                   default=None)
    d.add_argument("--afternotok", dest="afternotok",
                   required=False,
                   nargs="+",
                   help="""Optionally, specify one or more job IDs which must fail
                   before this job starts""",
                   default=None)

def add_pbs_arguments(parser, jobName, walltime, mem, cpus):
    '''
    Adds PBS job and submission arguments to the leaf subparser of a single-job mode,
    with job-specific default values.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        jobName -- a string of the default PBS job name.
        walltime -- a string of the default walltime in 'HH:MM:SS' format.
        mem -- a string of the default memory request (e.g., '70G').
        cpus -- an int of the default number of CPUs to request.
    '''
    g = parser.add_argument_group("PBS job arguments")
    add_pbs_resource_arguments(g, walltime, mem, cpus)
    g.add_argument("--name", dest="jobName",
                   required=False,
                   help="""Optionally, specify the PBS job name;
                   default == '%(default)s'""",
                   default=jobName)
    g.add_argument("--script", dest="scriptFile",
                   required=False,
                   help="""Optionally, specify where to write the job script;
                   default == '<outprefix>.<job>.sh' if -o is given, otherwise
                   '<job>.sh' in the current directory""",
                   default=None)
    add_pbs_submission_arguments(parser)
    parser.set_defaults(pbsMode="single")

def add_mmseqs2_arguments(parser, database):
    '''
    Adds arguments shared by any job that runs Various_scripts/run_mmseqs2.py.

    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        database -- a string of the default database FASTA file location.
    '''
    parser.add_argument("-q", "--query", dest="query",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the query FASTA file;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("-d", "--database", dest="database",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the database FASTA file;
                        default == '%(default)s'""",
                        default=database)
    parser.add_argument("-o", "--outprefix", dest="outputPrefix",
                        required=False,
                        help="""Optionally, specify the prefix for output files;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("-n", "--iterations", dest="iterations",
                        required=False,
                        type=int,
                        help="""Optionally, specify the number of MMseqs2 search iterations;
                        default == %(default)s""",
                        default=1)
    parser.add_argument("--tmp", dest="tmpDir",
                        required=False,
                        help="""Optionally, specify the MMseqs2 tmp directory;
                        default == '<outprefix>_tmp' if -o is given, otherwise
                        left as a placeholder""",
                        default=None)
    add_mmseqs_dir_argument(parser)
    add_varscripts_argument(parser)

def add_mmseqs_dir_argument(parser):
    '''
    Adds the MMseqs2 location argument to a leaf subparser for any job that runs MMseqs2.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
    '''
    parser.add_argument("--mmseqs", dest="mmseqsDir",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the directory containing the mmseqs
                        executable; default == '%(default)s'""",
                        default=MMSEQS_DIR)

def add_clustering_arguments(parser, identity):
    '''
    Adds arguments shared by clustering jobs which run Various_scripts/run_clustering.py.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        identity -- a float of the default identity threshold for clustering.
    '''
    parser.add_argument("-i", "--fasta", dest="fastaFile",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the FASTA file to cluster;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("-m", "--molecule", dest="molecule",
                        required=False,
                        choices=["protein", "nucleotide"],
                        help="""Optionally, specify the molecule type of the FASTA file;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("-o", "--output", dest="outputFile",
                        required=False,
                        help="""Optionally, specify the output file name for clustering results;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("--identity", dest="identity",
                        required=False,
                        type=float,
                        help="""Optionally, specify the identity threshold for clustering;
                        default == %(default)s""",
                        default=identity)
    add_varscripts_argument(parser)

def add_varscripts_argument(parser):
    '''
    Adds the Various_scripts location argument to a leaf subparser for any job that
    runs scripts from the Various_scripts repository.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
    '''
    parser.add_argument("--varscripts", dest="varScriptDir",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the Various_scripts
                        repository; default == '%(default)s'""",
                        default=VARSCRIPT_DIR)

def add_annotarium_argument(parser):
    '''
    Adds the annotarium location argument to a leaf subparser for any job that runs
    annotarium.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
    '''
    parser.add_argument("--annotarium", dest="annotariumDir",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the annotarium repository;
                        default == '%(default)s'""",
                        default=ANNOTARIUM_DIR)

def add_bwa_arguments(parser, allowSingleEnd):
    '''
    Adds reference genome and reads arguments to a leaf subparser for modes which
    run bwa mem.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        allowSingleEnd -- a boolean indicating whether the mode accepts single-end reads.
    '''
    parser.add_argument("-r", "--reference", dest="genome",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the reference genome FASTA file,
                        which must be indexed with 'bwa index'; default == left as a placeholder""",
                        default=None)
    add_reads_arguments(parser, allowSingleEnd)

def add_reads_arguments(parser, allowSingleEnd):
    '''
    Adds reads arguments to a leaf subparser for "map" modes.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        allowSingleEnd -- a boolean indicating whether the mode accepts single-end reads.
    '''
    parser.add_argument("-d", "--readsdir", dest="readsDir",
                        required=False,
                        help="""Optionally, specify the directory containing the read files; if given,
                        read files are located and pairs checked; default == left as a placeholder""",
                        default=None)
    parser.add_argument("-rs", "--suffix", dest="readsSuffix",
                        required=False,
                        help="""Optionally, specify the suffix which identifies read files, where the
                        character before it is 1 or 2 for paired reads; default == '%(default)s'""",
                        default=".fq.gz")
    if allowSingleEnd:
        parser.add_argument("--singleEnd", dest="singleEnd",
                            required=False,
                            action="store_true",
                            help="""Optionally, indicate that reads are single-end rather than paired""",
                            default=False)

def add_phase_arguments(parser):
    '''
    Adds the arguments of assembly modes which partition contigs into haplotypes against
    a reference with annotarium's 'assembly phase' (or reuse an earlier phasing), then
    process each partition with another annotarium 'assembly' mode.
    
    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
    '''
    parser.add_argument("-i", "--input", dest="contigFiles",
                        required=False,
                        nargs="+",
                        metavar="FASTA",
                        help="""Optionally, specify the contig FASTA file(s) to phase (e.g.,
                        hifiasm's hap1 and hap2 contigs); default == left as a placeholder""",
                        default=None)
    parser.add_argument("-r", "--reference", dest="refGenome",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the location of the reference genome FASTA file;
                        default == '%(default)s'""",
                        default=REFERENCE_FASTA)
    parser.add_argument("--phase", dest="phaseDir",
                        required=False,
                        help="""Optionally, specify an existing annotarium 'assembly phase' output
                        directory, made from the same -i and -r files, to skip phasing;
                        default == phase contigs into '<outdir>/phase'""",
                        default=None)
    parser.add_argument("--ploidy", dest="ploidy",
                        required=False,
                        type=int,
                        action=UserSet,
                        help="""Optionally, specify the number of haplotype partitions to phase
                        contigs into; default == %(default)s""",
                        default=2)
    parser.add_argument("--preset", dest="preset",
                        required=False,
                        choices=["asm5", "asm10", "asm20"],
                        action=UserSet,
                        help="""Optionally, specify the minimap2 alignment preset;
                        default == '%(default)s'""",
                        default="asm20")
    parser.add_argument("--outdir", dest="outputDir",
                        required=False,
                        help="""Optionally, specify the output directory, relative to the
                        directory the job is submitted from; default == '%(default)s'""",
                        default="output")
    add_annotarium_argument(parser)
    parser.add_argument("--minimap2", dest="minimap2Dir",
                        required=False,
                        action=UserSet,
                        help="""Optionally, specify the directory containing the minimap2
                        executable; default == '%(default)s'""",
                        default=MINIMAP2_DIR)

def add_call_arguments(parser, bamSuffix, jobName, readType):
    '''
    Adds the arguments of "call" modes, which call variants jointly across BAM files
    with bcftools as a chunked array job followed by a concatenation job.

    Parameters:
        parser -- an argparse.ArgumentParser to add arguments to.
        bamSuffix -- a string of the default BAM file suffix, matching "map" outputs.
        jobName -- a string of the default PBS job name.
        readType -- a string of 'short', 'giraffe' or 'nanopore'; short read modes get
                    base quality and --indels-cns arguments (which nanopore leaves to
                    the bcftools ont-sup profile), and 'short' also gets --hic; giraffe
                    takes its reference genome and variant sites from a giraffe index.
    '''
    if readType == "giraffe":
        parser.add_argument("-i", "--index", dest="indexDir",
                            required=False,
                            help="""Optionally, specify the index directory created by 'map index
                            giraffe', whose reference paths and pangenome variant sites samples
                            are genotyped against; default == left as a placeholder""",
                            default=None)
    else:
        parser.add_argument("-r", "--reference", dest="genome",
                            required=False,
                            action=UserSet,
                            help="""Optionally, specify the location of the reference genome FASTA file,
                            which must be indexed with 'samtools faidx'; default == left as a placeholder""",
                            default=None)
    parser.add_argument("-b", "--bamdir", dest="bamDir",
                        required=False,
                        help="""Optionally, specify the directory containing indexed BAM files to call
                        variants from jointly; if given, BAM files are located and checked;
                        default == left as a placeholder""",
                        default=None)
    parser.add_argument("-bs", "--suffix", dest="bamSuffix",
                        required=False,
                        help="""Optionally, specify the suffix which identifies BAM files;
                        default == '%(default)s'""",
                        default=bamSuffix)
    parser.add_argument("-p", "--prefix", dest="prefix",
                        required=False,
                        help="""Optionally, specify the prefix for output files; default == the
                        reference genome (or giraffe index) name if -r (or -i) is given,
                        otherwise left as a placeholder""",
                        default=None)
    parser.add_argument("--outdir", dest="outputDir",
                        required=False,
                        help="""Optionally, specify the output directory, relative to the
                        directory the job is submitted from; default == '%(default)s'""",
                        default="variants")
    parser.add_argument("--chunks", dest="chunks",
                        required=False,
                        type=int,
                        help="""Optionally, specify the number of chunks of whole contigs to divide
                        the genome into, each called by one array subjob (reduced to the number of
                        contigs if -r is given); default == %(default)s""",
                        default=50)
    parser.add_argument("-q", "--min-mapq", dest="minMapQ",
                        required=False,
                        type=int,
                        help="""Optionally, specify the minimum MAPQ of alignments to use;
                        default == %(default)s""",
                        default=20)
    if readType in ["short", "giraffe"]:
        parser.add_argument("-Q", "--min-baseq", dest="minBaseQ",
                            required=False,
                            type=int,
                            help="""Optionally, specify the minimum base quality of bases to use;
                            default == %(default)s""",
                            default=20)
    if readType == "short":
        parser.add_argument("--hic", dest="hic",
                            required=False,
                            action="store_true",
                            help="""Optionally, indicate that reads are Hi-C, which includes read pairs
                            not flagged as properly paired (as bwa mem -5SP doesn't flag them)""",
                            default=False)
    if readType in ["short", "giraffe"]:
        parser.add_argument("--indels-cns", dest="indelsCns",
                            required=False,
                            action="store_true",
                            help="""Optionally, use bcftools' newer (but experimental) --indels-cns
                            indel calling model""",
                            default=False)
    parser.add_argument("--max-depth", dest="maxDepth",
                        required=False,
                        type=int,
                        help="""Optionally, specify the maximum read depth per BAM file at each
                        position; default == %(default)s""",
                        default=250)
    parser.add_argument("--ploidy", dest="ploidy",
                        required=False,
                        type=int,
                        choices=[1, 2],
                        help="""Optionally, specify the ploidy of samples, which bcftools
                        supports as 1 or 2; default == %(default)s""",
                        default=2)
    parser.add_argument("--name", dest="jobName",
                        required=False,
                        help="""Optionally, specify the PBS job name, which also names the job
                        scripts '<name>.sh' and '<name>_concat.sh'; default == '%(default)s'""",
                        default=jobName)
    add_pbs_resource_arguments(parser, step="call", title="PBS resources: variant calling (array job)",
                               walltime="24:00:00", mem="8G", cpus=1)
    add_pbs_resource_arguments(parser, step="concat", title="PBS resources: chunk concatenation",
                               walltime="04:00:00", mem="4G", cpus=2)
    add_pbs_submission_arguments(parser)

def main():
    usage = """%(prog)s launches PBS jobs with flexible configuration of values.
    """
    # Establish main parser
    p = argparse.ArgumentParser()

    # Set arguments shared by subparsers
    p.add_argument("-v", "--version",
                   action="version",
                   version="psst.py {version}".format(version=__version__))

    # Establish subparsers
    subParentParser = argparse.ArgumentParser(description=usage)
    subParentParser.add_argument("-v", "--version",
                                 action="version",
                                 version="psst.py {version}".format(version=__version__))

    subParentParser.set_defaults(pbsMode=None) # overridden by leaf parsers with PBS arguments
    
    subparsers = subParentParser.add_subparsers(dest="mode",
                                                required=True)

    # Annotable subparser
    atparser = subparsers.add_parser("annotable",
                                     parents=[p],
                                     add_help=False,
                                     help="Annotation table (annotable) jobs")

    subAnnotableParsers = atparser.add_subparsers(dest="annotableMode",
                                                  required=True)

    # Annotable > generate mode
    atgenerateparser = subAnnotableParsers.add_parser("generate",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Generate an annotable from BLAST + idmapping + go.obo files")
    atgenerateparser.set_defaults(func=annotable_generate, scriptSuffix="annotable")
    add_mmseqs2_arguments(atgenerateparser, database=REFSEQ_PLANT_FASTA)
    atgenerateparser.add_argument("--db", dest="databaseTag",
                                  required=False,
                                  choices=["UniRef100", "UniRef90", "UniRef50", "RefSeq", "."],
                                  help="""Optionally, specify the database type to match -d;
                                  default == '%(default)s'""",
                                  default="RefSeq")
    atgenerateparser.add_argument("--idmapping", dest="idmappingFile",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the location of the idmapping_selected.tab file;
                                  default == '%(default)s'""",
                                  default=IDMAPPING_FILE)
    atgenerateparser.add_argument("--obo", dest="oboFile",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the location of the go.obo file;
                                  default == '%(default)s'""",
                                  default=OBO_FILE)
    atgenerateparser.add_argument("--numhits", dest="numHits",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the number of hits for each sequence
                                  to report; default == %(default)s""",
                                  default=15)
    add_pbs_arguments(atgenerateparser, jobName="annotable",
                      walltime="06:00:00", mem="70G", cpus=12)

    # Assembly subparser
    asparser = subparsers.add_parser("assembly",
                                     parents=[p],
                                     add_help=False,
                                     help="Genome assembly jobs")
    
    subAssemblyParsers = asparser.add_subparsers(dest="assemblyMode",
                                                 required=True)
    
    # Assembly > hifiasm mode
    ashifiasmparser = subAssemblyParsers.add_parser("hifiasm",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Assemble a genome with hifiasm (optionally with Hi-C)")
    ashifiasmparser.set_defaults(func=assembly_hifiasm, scriptSuffix="hifiasm")
    ashifiasmparser.add_argument("--hic", dest="hicFiles",
                                 required=False,
                                 nargs="*",
                                 metavar="FASTQ",
                                 help="""Optionally, run a Hi-C assembly; give the two Hi-C read
                                 files (R1 R2), or no files to leave them as placeholders;
                                 default == no Hi-C""",
                                 default=None)
    ashifiasmparser.add_argument("--ploidy", dest="ploidy",
                                 required=False,
                                 type=int,
                                 action=UserSet,
                                 help="""Optionally, specify the ploidy for a Hi-C assembly (requires
                                 --hic); default == %(default)s""",
                                 default=2)
    ashifiasmparser.add_argument("--lineage", dest="lineage",
                                 required=False,
                                 help="""Optionally, specify the compleasm lineage to search;
                                 default == '%(default)s'""",
                                 default="eudicotyledons")
    ashifiasmparser.add_argument("--compleasm", dest="compleasmDir",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the directory containing compleasm.py;
                                 default == '%(default)s'""",
                                 default=COMPLEASM_DIR)
    add_annotarium_argument(ashifiasmparser)
    add_pbs_arguments(ashifiasmparser, jobName="asm",
                      walltime="24:00:00", mem="90G", cpus=14)
    
    # Assembly > revcomp mode
    asrevcompparser = subAssemblyParsers.add_parser("revcomp",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Phase contigs, then rename and orient them to match a reference genome")
    asrevcompparser.set_defaults(func=assembly_revcomp, scriptSuffix="revcomp")
    add_phase_arguments(asrevcompparser)
    add_pbs_arguments(asrevcompparser, jobName="revcomp",
                      walltime="12:00:00", mem="60G", cpus=8)
    
    # Assembly > scaffolding mode
    asscaffoldparser = subAssemblyParsers.add_parser("scaffolding",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Phase contigs, then scaffold each haplotype against a reference genome")
    asscaffoldparser.set_defaults(func=assembly_scaffolding, scriptSuffix="scaffolding")
    add_phase_arguments(asscaffoldparser)
    asscaffoldparser.add_argument("--paf2dotplot", dest="paf2dotplotDir",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the directory containing paf2dotplot.r, used to
                                  make dotplots of the scaffolded haplotypes; default == '%(default)s'""",
                                  default=PAF2DOTPLOT_DIR)
    add_pbs_arguments(asscaffoldparser, jobName="scaffolding",
                      walltime="12:00:00", mem="70G", cpus=8)
    
    # Assembly > braker3 mode
    asbrakerparser = subAssemblyParsers.add_parser("braker3",
                                                   parents=[p],
                                                   add_help=False,
                                                   help="Predict genes in a softmasked genome with BRAKER3, using RNAseq and protein evidence")
    asbrakerparser.set_defaults(func=assembly_braker3, scriptSuffix="braker3")
    asbrakerparser.add_argument("-g", "--genome", dest="genome",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the location of the softmasked genome FASTA file;
                                default == left as a placeholder""",
                                default=None)
    asbrakerparser.add_argument("--proteins", dest="proteins",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the location of the protein evidence FASTA file;
                                default == '%(default)s'""",
                                default=BRAKER_PROTEINS_FASTA)
    asbrakerparser.add_argument("--sra", dest="sraFiles",
                                required=False,
                                nargs="+",
                                metavar="FILE",
                                help="""Optionally, specify one or more text files listing SRA accessions
                                (one per line) of RNAseq datasets for BRAKER3 to download; their
                                accessions are combined; default == none if -d is given, otherwise
                                left as a placeholder""",
                                default=None)
    asbrakerparser.add_argument("-d", "--readsdir", dest="readsDir",
                                required=False,
                                help="""Optionally, specify the directory containing paired RNAseq read
                                files; default == none if --sra is given, otherwise left as a placeholder""",
                                default=None)
    asbrakerparser.add_argument("-rs", "--suffix", dest="readsSuffix",
                                required=False,
                                help="""Optionally, specify the suffix which identifies read files, where the
                                character before it is 1 or 2 (e.g., 'sample_1.fq.gz' and 'sample_2.fq.gz');
                                default == '%(default)s'""",
                                default=".fq.gz")
    asbrakerparser.add_argument("-p", "--prefix", dest="prefix",
                                required=False,
                                help="""Optionally, specify the species name to train AUGUSTUS as, which
                                also prefixes output files; default == the -g file name without its
                                FASTA (and .masked) extension""",
                                default=None)
    asbrakerparser.add_argument("--lineage", dest="lineage",
                                required=False,
                                help="""Optionally, specify the BUSCO lineage BRAKER3 uses to assess
                                and improve its predictions; default == '%(default)s'""",
                                default="eudicots")
    asbrakerparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from; default == '%(default)s'""",
                                default="braker3")
    asbrakerparser.add_argument("--sif", dest="brakerSif",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the location of the BRAKER3 Singularity
                                image; default == '%(default)s'""",
                                default=BRAKER3_SIF)
    add_pbs_arguments(asbrakerparser, jobName="braker3",
                      walltime="40:00:00", mem="80G", cpus=24)
    
    # Basecalling subparser
    bcparser = subparsers.add_parser("basecalling",
                                     parents=[p],
                                     add_help=False,
                                     help="Nanopore basecalling jobs")
    
    subBasecallingParsers = bcparser.add_subparsers(dest="basecallingMode",
                                                    required=True)
    
    # Basecalling > dorado mode
    bcdoradoparser = subBasecallingParsers.add_parser("dorado",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="""Basecall and correct nanopore reads with dorado
                                                      as a chain of jobs""")
    bcdoradoparser.set_defaults(func=basecalling_dorado)
    bcdoradoparser.add_argument("-p", "--prefix", dest="prefix",
                                required=False,
                                help="""Optionally, specify the prefix for output files (e.g., a sample ID);
                                default == left as a placeholder""",
                                default=None)
    bcdoradoparser.add_argument("--workdir", dest="workDir",
                                required=False,
                                help="""Optionally, specify the run directory containing the pod5
                                directory, where job scripts will be laid out; default == '%(default)s'""",
                                default=".")
    bcdoradoparser.add_argument("--model", dest="model",
                                required=False,
                                help="""Optionally, specify the dorado basecalling model;
                                default == '%(default)s'""",
                                default="sup")
    bcdoradoparser.add_argument("--minreadlen", dest="minReadLen",
                                required=False,
                                type=int,
                                help="""Optionally, specify the minimum read length to keep before
                                correction; default == %(default)s""",
                                default=5000)
    bcdoradoparser.add_argument("--concat-minimum", dest="concatMinimum",
                                required=False,
                                type=int,
                                help="""Optionally, specify the minimum length of corrected reads
                                to keep when concatenating; default == %(default)s""",
                                default=5000)
    bcdoradoparser.add_argument("--concat-multiline", dest="concatMultiline",
                                required=False,
                                type=int,
                                help="""Optionally, specify the line length of the concatenated
                                corrected reads FASTA; default == %(default)s""",
                                default=60)
    bcdoradoparser.add_argument("--gpuid", dest="gpuID",
                                required=False,
                                help="""Optionally, specify the GPU type to request for basecalling;
                                default == '%(default)s'""",
                                default="H100")
    bcdoradoparser.add_argument("--name", dest="jobName",
                                required=False,
                                help="""Optionally, specify a prefix for job names (e.g., '<name>_p1');
                                default == the value of -p, or 'dorado' if -p is not given""",
                                default=None)
    bcdoradoparser.add_argument("--dorado", dest="doradoDir",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the dorado directory containing bin/ and lib/;
                                default == '%(default)s'""",
                                default=DORADO_DIR)
    add_varscripts_argument(bcdoradoparser)
    add_annotarium_argument(bcdoradoparser)
    add_pbs_resource_arguments(bcdoradoparser, step="p1", title="PBS resources: basecaller part 1 (GPU basecalling)",
                               walltime="32:00:00", mem="35G", cpus=1)
    add_pbs_resource_arguments(bcdoradoparser, step="p2", title="PBS resources: basecaller part 2 (BAM to FASTQ)",
                               walltime="16:00:00", mem="60G", cpus=1)
    add_pbs_resource_arguments(bcdoradoparser, step="corr", title="PBS resources: correction job submission",
                               walltime="00:10:00", mem="10G", cpus=1)
    add_pbs_resource_arguments(bcdoradoparser, step="s1", title="PBS resources: correction step 1 (CPU array)",
                               walltime="32:00:00", mem="380G", cpus=22)
    add_pbs_resource_arguments(bcdoradoparser, step="s2", title="PBS resources: correction step 2 (GPU array)",
                               walltime="24:00:00", mem="30G", cpus=4)
    add_pbs_resource_arguments(bcdoradoparser, step="concat", title="PBS resources: corrected read concatenation",
                               walltime="03:00:00", mem="30G", cpus=1)
    add_pbs_submission_arguments(bcdoradoparser)
    
    # Basespace subparser
    bsparser = subparsers.add_parser("basespace",
                                     parents=[p],
                                     add_help=False,
                                     help="Illumina BaseSpace read handling")
    
    subBasespaceParsers = bsparser.add_subparsers(dest="basespaceMode",
                                                  required=True)
    
    # Basespace > download mode
    bsdownloadparser = subBasespaceParsers.add_parser("download",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Download a BaseSpace project")
    bsdownloadparser.set_defaults(func=basespace_download, scriptSuffix="bs_download")
    bsdownloadparser.add_argument("-i", "--project", dest="projectID",
                                  required=False,
                                  help="""Optionally, specify the BaseSpace project ID to download (find
                                  this with 'bs projects list'); default == left as a placeholder""",
                                  default=None)
    bsdownloadparser.add_argument("--outdir", dest="outputDir",
                                  required=False,
                                  help="""Optionally, specify the directory to download into, relative to
                                  the directory the job is submitted from; default == '%(default)s'""",
                                  default="downloaded")
    bsdownloadparser.add_argument("--bs", dest="bsDir",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the directory containing the bs executable;
                                  default == '%(default)s'""",
                                  default=BASESPACE_DIR)
    add_pbs_arguments(bsdownloadparser, jobName="bs_download",
                      walltime="48:00:00", mem="35G", cpus=1)
    
    # Basespace > prepare mode
    bsprepareparser = subBasespaceParsers.add_parser("prepare",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="""Run concatenate_trimmed_lanes.py to write a script that
                                                     merges reads split across lanes (runs immediately; not a PBS job)""")
    bsprepareparser.set_defaults(func=basespace_prepare)
    bsprepareparser.add_argument("-d", "--readsdir", dest="readsDir",
                                 required=False,
                                 help="""Optionally, specify the directory containing the downloaded reads;
                                 default == '%(default)s'""",
                                 default="reads")
    bsprepareparser.add_argument("-rs", "--suffix", dest="readsSuffix",
                                 required=False,
                                 help="""Optionally, specify the suffix which identifies read files, where the
                                 character before it is 1 or 2 for paired reads; default == '%(default)s'""",
                                 default="_001.fastq.gz")
    bsprepareparser.add_argument("-o", "--output", dest="outputFileName",
                                 required=False,
                                 help="""Optionally, specify where to write the read preparation script;
                                 its directory is created if needed; default == '%(default)s'""",
                                 default=os.path.join("prepared_reads", "run_read_prep.sh"))
    bsprepareparser.add_argument("--symlink", dest="symlink",
                                 required=False,
                                 action="store_true",
                                 help="""Optionally, symlink reads from samples sequenced on a single lane
                                 rather than copying them""",
                                 default=False)
    bsprepareparser.add_argument("--singleEnd", dest="singleEnd",
                                 required=False,
                                 action="store_true",
                                 help="""Optionally, indicate that reads are single-end rather than paired""",
                                 default=False)
    bsprepareparser.add_argument("--laneIdentifier", dest="laneIdentifier",
                                 required=False,
                                 help="""Optionally, specify the text preceding the lane number in file
                                 names; default == '%(default)s'""",
                                 default="_L00")
    add_varscripts_argument(bsprepareparser)
    add_rpid_argument(bsprepareparser)
    
    # Basespace > archive mode
    bsarchiveparser = subBasespaceParsers.add_parser("archive",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Archive downloaded reads into a .tar file with an md5 checksum")
    bsarchiveparser.set_defaults(func=basespace_archive, scriptSuffix="archive")
    bsarchiveparser.add_argument("-p", "--prefix", dest="prefix",
                                 required=False,
                                 help="""Optionally, specify the prefix of the .tar archive file;
                                 default == left as a placeholder""",
                                 default=None)
    bsarchiveparser.add_argument("--readsdir", dest="readsDir",
                                 required=False,
                                 help="""Optionally, specify the directory to archive, relative to the
                                 directory the job is submitted from; default == '%(default)s'""",
                                 default="downloaded")
    add_pbs_arguments(bsarchiveparser, jobName="tar",
                      walltime="12:00:00", mem="30G", cpus=1)
    
    # BINge subparser
    biparser = subparsers.add_parser("binge",
                                     parents=[p],
                                     add_help=False,
                                     help="BINge gene clustering jobs")
    
    subBingeParsers = biparser.add_subparsers(dest="bingeMode",
                                              required=True)
    
    # BINge > cluster mode
    biclusterparser = subBingeParsers.add_parser("cluster",
                                                 parents=[p],
                                                 add_help=False,
                                                 help="""Cluster gene sequences across species by their alignment
                                                 to reference genomes with BINge""",
                                                 description="""Runs BINge 'initialise' then 'cluster'. -i, --ig and
                                                 --ix each take any mix of files and directories; directories are
                                                 searched (but not their subdirectories) for files by suffix, which
                                                 are paired by prefix (e.g., 'Busk.gff3' and 'Busk.fasta'). Files
                                                 given individually are left out of the search. Suffixes also match
                                                 gzipped files.""")
    biclusterparser.set_defaults(func=binge_cluster, scriptSuffix="binge_cluster")
    biclusterparser.add_argument("-i", "--input", dest="genomes",
                                 required=False,
                                 nargs="+",
                                 metavar="GENOME",
                                 help="""Optionally, specify the genomes to cluster against as
                                 'annotation.gff3,genome.fasta' or 'genome.fasta' files, directories, or
                                 'annotation directory,FASTA directory'; an annotation's sequences are also
                                 clustered; default == left as a placeholder""",
                                 default=None)
    biclusterparser.add_argument("--ig", dest="annotated",
                                 required=False,
                                 nargs="+",
                                 metavar="GENOME",
                                 help="""Optionally, specify annotated genomes with sequences to cluster, but
                                 which are not used as a reference, as 'annotation.gff3,genome.fasta' files,
                                 directories, or 'annotation directory,FASTA directory'""",
                                 default=[])
    biclusterparser.add_argument("--ix", dest="transcripts",
                                 required=False,
                                 nargs="+",
                                 metavar="FASTA",
                                 help="""Optionally, specify transcripts to cluster as mRNA or CDS FASTA files,
                                 'mrna.fasta,cds.fasta,protein.fasta' files, or directories of either""",
                                 default=[])
    biclusterparser.add_argument("--fastaSuffix", dest="fastaSuffixes",
                                 required=False,
                                 nargs="+",
                                 metavar="SUFFIX",
                                 help="""Optionally, specify the suffixes of FASTA files in directories;
                                 default == %(default)s""",
                                 default=[".fa", ".fasta", ".fas"])
    biclusterparser.add_argument("--annotSuffix", dest="annotSuffixes",
                                 required=False,
                                 nargs="+",
                                 metavar="SUFFIX",
                                 help="""Optionally, specify the suffixes of GFF3 annotation files in directories;
                                 default == %(default)s""",
                                 default=[".gff", ".gff3"])
    biclusterparser.add_argument("--trioSuffix", dest="trioSuffixes",
                                 required=False,
                                 nargs=3,
                                 metavar=("MRNA", "CDS", "PROTEIN"),
                                 help="""Optionally, specify the suffixes of mRNA, CDS and protein files in --ix
                                 directories, which a --fastaSuffix can follow (e.g., '.cds.fasta');
                                 default == %(default)s""",
                                 default=[".mrna", ".cds", ".aa"])
    biclusterparser.add_argument("--exclude", dest="exclude",
                                 required=False,
                                 nargs="+",
                                 metavar="PATTERN",
                                 help="""Optionally, specify quoted patterns of file names to ignore in
                                 directories (e.g., '*.softmasked.fasta')""",
                                 default=[])
    biclusterparser.add_argument("--outdir", dest="outputDir",
                                 required=False,
                                 help="""Optionally, specify the BINge working directory, relative to the
                                 directory the job is submitted from; the job resumes an existing one with the
                                 same inputs; default == '%(default)s'""",
                                 default="binge_results")
    biclusterparser.add_argument("--identity", dest="identity",
                                 required=False,
                                 type=float,
                                 help="""Optionally, specify the identity threshold for clustering sequences
                                 which do not align to a genome; BINge suggests 0.98 within a species, 0.95 within
                                 a genus, or 0.92 between genera; default == %(default)s""",
                                 default=0.98)
    biclusterparser.add_argument("--vote", dest="voteThreshold",
                                 required=False,
                                 type=float,
                                 help="""Optionally, specify the clustering vote threshold, where lower values
                                 (e.g., 0.5) give fewer, larger clusters; default == %(default)s""",
                                 default=0.66)
    biclusterparser.add_argument("--clusterer", dest="clusterer",
                                 required=False,
                                 choices=["mmseqs-cascade", "mmseqs-linclust"],
                                 help="""Optionally, specify the algorithm for clustering sequences which do not
                                 align to a genome; default == '%(default)s'""",
                                 default="mmseqs-cascade")
    biclusterparser.add_argument("--microbial", dest="microbial",
                                 required=False,
                                 action="store_true",
                                 help="""Optionally, indicate that annotations are microbial, with CDS directly
                                 under gene features""",
                                 default=False)
    biclusterparser.add_argument("--translation", dest="translationTable",
                                 required=False,
                                 type=int,
                                 help="""Optionally, specify the NCBI translation table number;
                                 default == %(default)s""",
                                 default=1)
    biclusterparser.add_argument("--conda", dest="condaEnv",
                                 required=False,
                                 help="""Optionally, specify a conda environment with BINge's dependencies;
                                 default == none is activated, using python from your login environment""",
                                 default="")
    biclusterparser.add_argument("--binge", dest="bingeDir",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the location of the BINge repository;
                                 default == '%(default)s'""",
                                 default=BINGE_DIR)
    biclusterparser.add_argument("--gmap", dest="gmapDir",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the directory containing the gmap and gmap_build
                                 executables; default == found on the job's PATH""",
                                 default="")
    add_mmseqs_dir_argument(biclusterparser)
    add_pbs_arguments(biclusterparser, jobName="binge_cluster",
                      walltime="12:00:00", mem="50G", cpus=12)

    # Blast subparser
    bparser = subparsers.add_parser("blast",
                                    parents=[p],
                                    add_help=False,
                                    help="BLAST (/MMseqs2) job handling")

    subBlastParsers = bparser.add_subparsers(dest="blastMode",
                                             required=True)

    # Blast > run subparser
    brunparser = subBlastParsers.add_parser("run",
                                            parents=[p],
                                            add_help=False,
                                            help="Run a BLAST (/MMseqs2) search job")

    subBlastRunParsers = brunparser.add_subparsers(dest="blastRunMode",
                                                   required=True)

    # Blast > run > mmseqs2 mode
    brunmparser = subBlastRunParsers.add_parser("mmseqs2",
                                                parents=[p],
                                                add_help=False,
                                                help="Run a MMseqs2 job")
    brunmparser.set_defaults(func=blast_run_mmseqs2, scriptSuffix="mms2")
    add_mmseqs2_arguments(brunmparser, database=UNIREF90_FASTA)
    brunmparser.add_argument("-s", "--sensitivity", dest="sensitivity",
                             required=False,
                             type=float,
                             choices=[1, 2, 3, 4, 5, 5.7, 6, 7, 7.5],
                             help="""Optionally, specify the MMseqs2 search sensitivity;
                             default == %(default)s""",
                             default=5.7)
    brunmparser.add_argument("-t", "--searchtype", dest="searchType",
                             required=False,
                             choices=["auto", "blastn", "tblastx"],
                             help="""Optionally, specify the MMseqs2 search type;
                             default == '%(default)s'""",
                             default="auto")
    add_pbs_arguments(brunmparser, jobName="mms2",
                      walltime="46:00:00", mem="750G", cpus=32)

    # Call subparser
    cparser = subparsers.add_parser("call",
                                    parents=[p],
                                    add_help=False,
                                    help="Variant calling jobs")

    subCallParsers = cparser.add_subparsers(dest="callMode",
                                            required=True)

    # Call > short mode
    cshortparser = subCallParsers.add_parser("short",
                                             parents=[p],
                                             add_help=False,
                                             help="""Call variants jointly from short read BAMs (e.g., from
                                             'map short') with bcftools""")
    cshortparser.set_defaults(func=call_variants)
    add_call_arguments(cshortparser, bamSuffix=".sorted.md.bam", jobName="call_short", readType="short")
    
    # Call > giraffe mode
    cgiraffeparser = subCallParsers.add_parser("giraffe",
                                               parents=[p],
                                               add_help=False,
                                               help="""Genotype short read BAMs from 'map giraffe' at every
                                               pangenome variant site with bcftools, merged with the pangenome's
                                               own genotypes""")
    cgiraffeparser.set_defaults(func=call_variants)
    add_call_arguments(cgiraffeparser, bamSuffix=".sorted.md.bam", jobName="call_giraffe", readType="giraffe")
    
    # Call > nanopore mode
    cnanoporeparser = subCallParsers.add_parser("nanopore",
                                                parents=[p],
                                                add_help=False,
                                                help="""Call variants jointly from nanopore BAMs (e.g., from
                                                'map nanopore') with bcftools' ont-sup profile""")
    cnanoporeparser.set_defaults(func=call_variants)
    add_call_arguments(cnanoporeparser, bamSuffix=".sorted.bam", jobName="call_nanopore", readType="nanopore")
    
    # Call > filter mode
    cfilterparser = subCallParsers.add_parser("filter",
                                              parents=[p],
                                              add_help=False,
                                              help="""Filter the sites of a VCF (e.g., from another 'call' mode) with
                                              bcftools""")
    cfilterparser.set_defaults(func=call_filter, scriptSuffix="call_filter")
    cfilterparser.add_argument("-i", "--input", dest="vcf",
                               required=False,
                               action=UserSet,
                               help="""Optionally, specify the location of the VCF file to filter;
                               default == left as a placeholder""",
                               default=None)
    cfilterparser.add_argument("-o", "--output", dest="outputFile",
                               required=False,
                               help="""Optionally, specify the filtered VCF file to create, ending with
                               '.vcf.gz'; default == '<input>.filtered.vcf.gz' if -i is given, otherwise
                               left as a placeholder""",
                               default=None)
    cfilterparser.add_argument("--max-missing", dest="maxMissing",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum fraction of samples with a missing
                               genotype at a site (e.g., 0.5 keeps sites genotyped in at least half of the
                               samples); 1 disables this filter; default == %(default)s""",
                               default=0.5)
    cfilterparser.add_argument("--minq", dest="minQ",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum site quality (QUAL); 0 disables this
                               filter; default == %(default)s""",
                               default=30)
    cfilterparser.add_argument("--mac", dest="mac",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum minor allele count, which removes
                               sites where every sample has the same allele; for a multiallelic record,
                               bcftools 1.24 and later count its rarest allele (earlier versions, its
                               second most common); 0 disables this filter; default == %(default)s""",
                               default=1)
    cfilterparser.add_argument("--maf", dest="maf",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum minor allele frequency (e.g., 0.05); for a
                               multiallelic record, bcftools 1.24 and later use its rarest allele, removing
                               the record if any allele is rarer (earlier versions use its second most
                               common allele, so rarer alleles may remain; see --biallelic);
                               default == no filter""",
                               default=None)
    cfilterparser.add_argument("--biallelic", dest="biallelic",
                               required=False,
                               action="store_true",
                               help="""Optionally, remove multiallelic sites, including those whose
                               alleles are split across records at the same position""",
                               default=False)
    cfilterparser.add_argument("--no-indels", dest="noIndels",
                               required=False,
                               action="store_true",
                               help="""Optionally, remove indels and complex variants""",
                               default=False)
    cfilterparser.add_argument("--keep-filtered", dest="keepFiltered",
                               required=False,
                               action="store_true",
                               help="""Optionally, keep sites whose FILTER is not PASS (or '.'), which
                               are otherwise removed""",
                               default=False)
    add_pbs_arguments(cfilterparser, jobName="call_filter",
                      walltime="12:00:00", mem="8G", cpus=2)

    # Clustering subparser
    clparser = subparsers.add_parser("clustering",
                                     parents=[p],
                                     add_help=False,
                                     help="Sequence clustering jobs")
    
    subClusteringParsers = clparser.add_subparsers(dest="clusteringMode",
                                                   required=True)
    
    # Clustering > mmseqs2 mode
    clmmseqsparser = subClusteringParsers.add_parser("mmseqs2",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Cluster sequences with MMseqs2")
    clmmseqsparser.set_defaults(func=clustering_mmseqs2, scriptSuffix="mms2_clust")
    add_clustering_arguments(clmmseqsparser, identity=0.85)
    clmmseqsparser.add_argument("-p", "--program", dest="program",
                                required=False,
                                choices=["mmseqs-cascade", "mmseqs-linclust"],
                                help="""Optionally, specify the MMseqs2 clustering algorithm;
                                default == '%(default)s'""",
                                default="mmseqs-cascade")
    clmmseqsparser.add_argument("--coverage", dest="coverage",
                                required=False,
                                type=float,
                                help="""Optionally, specify the coverage ratio for clustering;
                                default == %(default)s""",
                                default=0.6)
    clmmseqsparser.add_argument("--evalue", dest="evalue",
                                required=False,
                                type=float,
                                help="""Optionally, specify the E-value threshold for clustering;
                                default == %(default)s""",
                                default=1e-3)
    clmmseqsparser.add_argument("--mode", dest="clusterMode",
                                required=False,
                                choices=["set-cover", "connected-component", "greedy"],
                                help="""Optionally, specify the clustering mode;
                                default == '%(default)s'""",
                                default="connected-component")
    clmmseqsparser.add_argument("--sensitivity", dest="sensitivity",
                                required=False,
                                choices=["1", "2", "3", "4", "5", "5.7", "6", "7", "7.5"],
                                help="""Optionally, specify the sensitivity (cascade only);
                                default == %(default)s""",
                                default="4")
    clmmseqsparser.add_argument("--steps", dest="steps",
                                required=False,
                                type=int,
                                help="""Optionally, specify the number of cascaded clustering steps
                                (cascade only); default == %(default)s""",
                                default=3)
    clmmseqsparser.add_argument("--tmp", dest="tmpDir",
                                required=False,
                                help="""Optionally, specify the MMseqs2 tmp directory;
                                default == '<output without extension>_tmp' if -o is given,
                                otherwise left as a placeholder""",
                                default=None)
    add_mmseqs_dir_argument(clmmseqsparser)
    add_pbs_arguments(clmmseqsparser, jobName="mms2Clust",
                      walltime="48:00:00", mem="80G", cpus=12)
    
    # Clustering > cdhit mode
    clcdhitparser = subClusteringParsers.add_parser("cdhit",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Cluster sequences with CD-HIT")
    clcdhitparser.set_defaults(func=clustering_cdhit, scriptSuffix="cdhit_clust")
    add_clustering_arguments(clcdhitparser, identity=0.97)
    clcdhitparser.add_argument("--cdhit-mem", dest="cdhitMem",
                               required=False,
                               type=int,
                               help="""Optionally, specify the memory (in MB) for CD-HIT to use, which
                               should be less than --mem; default == %(default)s""",
                               default=25000)
    clcdhitparser.add_argument("--align", dest="align",
                               required=False,
                               choices=["local", "global"],
                               help="""Optionally, specify whether CD-HIT should use local or global
                               alignment; default == '%(default)s'""",
                               default="global")
    clcdhitparser.add_argument("--shorter-coverage", dest="shorterCov",
                               required=False,
                               type=float,
                               help="""Optionally, specify the alignment coverage ratio for the
                               shorter sequence; default == %(default)s""",
                               default=0.9)
    clcdhitparser.add_argument("--longer-coverage", dest="longerCov",
                               required=False,
                               type=float,
                               help="""Optionally, specify the alignment coverage ratio for the
                               longer sequence; default == %(default)s""",
                               default=0.0)
    clcdhitparser.add_argument("--cdhit", dest="cdhitDir",
                               required=False,
                               action=UserSet,
                               help="""Optionally, specify the directory containing the CD-HIT
                               executables; default == '%(default)s'""",
                               default=CDHIT_DIR)
    add_pbs_arguments(clcdhitparser, jobName="cdhit",
                      walltime="48:00:00", mem="30G", cpus=8)
    
    # Hi-C subparser
    hparser = subparsers.add_parser("hic",
                                    parents=[p],
                                    add_help=False,
                                    help="Hi-C jobs")
    
    subHicParsers = hparser.add_subparsers(dest="hicMode",
                                           required=True)
    
    # Hi-C > contacts mode
    hcparser = subHicParsers.add_parser("contacts",
                                        parents=[p],
                                        add_help=False,
                                        help="""Map Hi-C reads with bwa mem, then deduplicate contacts with
                                        pairtools and build a .hic contact map with 3D-DNA""")
    hcparser.set_defaults(func=hic_contacts, scriptSuffix="hic_contacts")
    add_bwa_arguments(hcparser, allowSingleEnd=False)
    hcparser.add_argument("-p", "--prefix", dest="prefix",
                          required=False,
                          help="""Optionally, specify the prefix for output files; default == the
                          reference genome file name without its extension if -r is given,
                          otherwise left as a placeholder""",
                          default=None)
    hcparser.add_argument("--outdir", dest="outputDir",
                          required=False,
                          help="""Optionally, specify the output directory, relative to the
                          directory the job is submitted from; default == '%(default)s'""",
                          default="hic")
    hcparser.add_argument("--mapq", dest="mapq",
                          required=False,
                          type=int,
                          help="""Optionally, specify the minimum MAPQ of both reads for a contact
                          to be included in the .hic file; default == %(default)s""",
                          default=1)
    hcparser.add_argument("--sort-mem", dest="sortMem",
                          required=False,
                          help="""Optionally, specify the memory for pairtools sort, which should
                          be well below --mem; default == '%(default)s'""",
                          default="20G")
    hcparser.add_argument("--conda", dest="condaEnv",
                          required=False,
                          help="""Optionally, specify the conda environment containing pairtools;
                          default == '%(default)s'""",
                          default=PAIRTOOLS_CONDA_ENV)
    hcparser.add_argument("--3ddna", dest="threeddnaDir",
                          required=False,
                          action=UserSet,
                          help="""Optionally, specify the 3D-DNA directory; default == '%(default)s'""",
                          default=THREEDDNA_DIR)
    add_pbs_arguments(hcparser, jobName="hic_contacts",
                      walltime="48:00:00", mem="80G", cpus=16)
    
    # Pangenome subparser
    pgparser = subparsers.add_parser("pangenome",
                                     parents=[p],
                                     add_help=False,
                                     help="Pangenome graph jobs")
    
    subPangenomeParsers = pgparser.add_subparsers(dest="pangenomeMode",
                                                  required=True)
    
    # Pangenome > create mode
    pgcreateparser = subPangenomeParsers.add_parser("create",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="""Build a pangenome graph of genomes with cactus-pangenome,
                                                    with a VCF against the reference and giraffe indexes""")
    pgcreateparser.set_defaults(func=pangenome_create, scriptSuffix="pangenome")
    pgcreateparser.add_argument("-i", "--input", dest="genomeFiles",
                                required=False,
                                nargs="+",
                                metavar="FASTA",
                                help="""Optionally, specify the genome FASTA files to build the pangenome
                                from, the first being the reference, which should be chromosome scale;
                                consecutive files named alike except for one number are haplotypes of
                                one sample (e.g., 'Busk.hap1.fasta' 'Busk.hap2.fasta'), and other files
                                are haploid samples; default == left as a placeholder""",
                                default=None)
    pgcreateparser.add_argument("--refname", dest="refName",
                                required=False,
                                help="""Optionally, specify the name to give the reference (the first -i
                                file), or the name of the reference in a --seqfile; default == '%(default)s'""",
                                default="reference")
    pgcreateparser.add_argument("--haploid", dest="haploid",
                                required=False,
                                action="store_true",
                                help="""Optionally, treat every -i file as a haploid sample rather than
                                grouping haplotypes by file name""",
                                default=False)
    pgcreateparser.add_argument("--seqfile", dest="seqFile",
                                required=False,
                                help="""Optionally, specify an existing cactus seqfile of '<name> <FASTA>'
                                lines (names being 'SAMPLE', or 'SAMPLE.N' for haplotype N, where 0 is
                                haploid) instead of -i""",
                                default=None)
    pgcreateparser.add_argument("-p", "--prefix", dest="prefix",
                                required=False,
                                help="""Optionally, specify the prefix for output files;
                                default == '%(default)s'""",
                                default="pangenome")
    pgcreateparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from; it will hold the seqfile, cactus's
                                job store and, in 'graph', its outputs; default == '%(default)s'""",
                                default="cactus_output")
    pgcreateparser.add_argument("--giraffe", dest="giraffe",
                                required=False,
                                choices=["filter", "clip", "full"],
                                help="""Optionally, specify which graph to make giraffe indexes of: 'filter'
                                keeps nodes in at least 2 haplotypes (making '.d2' files), 'clip' keeps
                                all but long unaligned sequence, and 'full' keeps everything;
                                default == '%(default)s'""",
                                default="filter")
    pgcreateparser.add_argument("--no-vcfwave", dest="noVcfwave",
                                required=False,
                                action="store_true",
                                help="""Optionally, skip realigning the VCF's alleles with vcfwave into
                                SNPs and indels ('.wave.vcf.gz')""",
                                default=False)
    pgcreateparser.add_argument("--binaries", dest="binariesMode",
                                required=False,
                                choices=["singularity", "docker", "local"],
                                help="""Optionally, specify how cactus runs its tools;
                                default == '%(default)s'""",
                                default="singularity")
    pgcreateparser.add_argument("--conda", dest="condaEnv",
                                required=False,
                                help="""Optionally, specify the conda environment containing
                                cactus-pangenome; default == '%(default)s'""",
                                default=CACTUS_CONDA_ENV)
    add_pbs_arguments(pgcreateparser, jobName="cactus",
                      walltime="32:00:00", mem="120G", cpus=16)
    
    # Map subparser
    mparser = subparsers.add_parser("map",
                                    parents=[p],
                                    add_help=False,
                                    help="Read mapping jobs")
    
    subMapParsers = mparser.add_subparsers(dest="mapMode",
                                           required=True)
    
    # Map > short mode
    mshortparser = subMapParsers.add_parser("short",
                                            parents=[p],
                                            add_help=False,
                                            help="""Map short DNA reads (e.g., Illumina WGS or Hi-C) with bwa mem,
                                            then sort and mark duplicates (an array job with one subjob per sample)""")
    mshortparser.set_defaults(func=map_short, scriptSuffix="map_short")
    add_bwa_arguments(mshortparser, allowSingleEnd=True)
    mshortparser.add_argument("--hic", dest="hic",
                              required=False,
                              action="store_true",
                              help="""Optionally, indicate that reads are Hi-C, which maps them with
                              bwa mem -5SP to handle ligation junctions and distant mates""",
                              default=False)
    mshortparser.add_argument("--outdir", dest="outputDir",
                              required=False,
                              help="""Optionally, specify the output directory, relative to the
                              directory the job is submitted from; default == '%(default)s'""",
                              default="mapped")
    mshortparser.add_argument("--library", dest="library",
                              required=False,
                              help="""Optionally, specify the library name (LB) for read groups;
                              default == '%(default)s'""",
                              default="lib1")
    mshortparser.add_argument("--sort-mem", dest="sortMem",
                              required=False,
                              help="""Optionally, specify the memory per samtools sort thread, which
                              multiplied by --cpus should be well below --mem; default == '%(default)s'""",
                              default="3G")
    add_pbs_arguments(mshortparser, jobName="map_short",
                      walltime="24:00:00", mem="55G", cpus=8)
    
    # Map > giraffe mode
    mgiraffeparser = subMapParsers.add_parser("giraffe",
                                              parents=[p],
                                              add_help=False,
                                              help="""Map short reads to a pangenome graph with vg giraffe, then sort and
                                              mark duplicates (an array job with one subjob per sample)""")
    mgiraffeparser.set_defaults(func=map_giraffe, scriptSuffix="map_giraffe")
    mgiraffeparser.add_argument("-i", "--index", dest="indexDir",
                                required=False,
                                help="""Optionally, specify the index directory created by 'map index
                                giraffe'; default == left as a placeholder""",
                                default=None)
    add_reads_arguments(mgiraffeparser, allowSingleEnd=True)
    mgiraffeparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from; default == '%(default)s'""",
                                default="mapped")
    mgiraffeparser.add_argument("--sort-mem", dest="sortMem",
                                required=False,
                                help="""Optionally, specify the memory per samtools sort thread, which
                                multiplied by --cpus should be well below --mem; default == '%(default)s'""",
                                default="2G")
    mgiraffeparser.add_argument("--conda", dest="condaEnv",
                                required=False,
                                help="""Optionally, specify the conda environment containing samtools;
                                default == '%(default)s'""",
                                default=CACTUS_CONDA_ENV)
    mgiraffeparser.add_argument("--vg", dest="vgDir",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the directory containing the vg executable;
                                default == '%(default)s'""",
                                default=VG_DIR)
    add_pbs_arguments(mgiraffeparser, jobName="map_giraffe",
                      walltime="24:00:00", mem="40G", cpus=8)
    
    # Map > nanopore mode
    mnanoporeparser = subMapParsers.add_parser("nanopore",
                                               parents=[p],
                                               add_help=False,
                                               help="""Map nanopore reads with minimap2 (optionally filtered with
                                               chopper) to a sorted BAM (an array job with one subjob per sample)""")
    mnanoporeparser.set_defaults(func=map_nanopore, scriptSuffix="map_nanopore")
    mnanoporeparser.add_argument("-r", "--reference", dest="genome",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the location of the reference genome FASTA file;
                                 default == left as a placeholder""",
                                 default=None)
    add_reads_arguments(mnanoporeparser, allowSingleEnd=False)
    mnanoporeparser.add_argument("-x", "--preset", dest="preset",
                                 required=False,
                                 choices=["map-ont", "lr:hq", "splice", "splice:hq"],
                                 help="""Optionally, specify the minimap2 preset; use 'lr:hq' for
                                 high-accuracy (e.g., Q20+) genomic reads, or 'splice'/'splice:hq' for
                                 cDNA or direct RNA reads; default == '%(default)s'""",
                                 default="map-ont")
    mnanoporeparser.add_argument("--outdir", dest="outputDir",
                                 required=False,
                                 help="""Optionally, specify the output directory, relative to the
                                 directory the job is submitted from; default == '%(default)s'""",
                                 default="mapped")
    mnanoporeparser.add_argument("--library", dest="library",
                                 required=False,
                                 help="""Optionally, specify the library name (LB) for read groups;
                                 default == '%(default)s'""",
                                 default="lib1")
    mnanoporeparser.add_argument("--minlength", dest="minLength",
                                 required=False,
                                 type=int,
                                 help="""Optionally, filter out reads shorter than this with chopper;
                                 default == %(default)s (no filter)""",
                                 default=0)
    mnanoporeparser.add_argument("--maxlength", dest="maxLength",
                                 required=False,
                                 type=int,
                                 help="""Optionally, filter out reads longer than this with chopper;
                                 default == %(default)s (no filter)""",
                                 default=0)
    mnanoporeparser.add_argument("--minqual", dest="minQual",
                                 required=False,
                                 type=int,
                                 help="""Optionally, filter out reads with a mean Phred quality below this
                                 with chopper; default == %(default)s (no filter)""",
                                 default=0)
    mnanoporeparser.add_argument("--sort-mem", dest="sortMem",
                                 required=False,
                                 help="""Optionally, specify the memory per samtools sort thread, which
                                 multiplied by --cpus should be well below --mem; default == '%(default)s'""",
                                 default="2G")
    mnanoporeparser.add_argument("--minimap2", dest="minimap2Dir",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the directory containing the minimap2
                                 executable; default == '%(default)s'""",
                                 default=MINIMAP2_DIR)
    mnanoporeparser.add_argument("--chopper", dest="chopperDir",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the directory containing the chopper
                                 executable; default == '%(default)s'""",
                                 default=CHOPPER_DIR)
    add_pbs_arguments(mnanoporeparser, jobName="map_nanopore",
                      walltime="24:00:00", mem="40G", cpus=8)
    
    # Map > index subparser
    mindexparser = subMapParsers.add_parser("index",
                                            parents=[p],
                                            add_help=False,
                                            help="Index a reference for read mapping")
    
    subMapIndexParsers = mindexparser.add_subparsers(dest="mapIndexMode",
                                                     required=True)
    
    # Map > index > bwa mode
    mindexbwaparser = subMapIndexParsers.add_parser("bwa",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Index a reference genome FASTA file with bwa index")
    mindexbwaparser.set_defaults(func=map_index_bwa, scriptSuffix="bwa_index")
    mindexbwaparser.add_argument("-r", "--reference", dest="genome",
                                 required=False,
                                 action=UserSet,
                                 help="""Optionally, specify the location of the reference genome FASTA file
                                 to index; index files are written alongside it; default == left as a
                                 placeholder""",
                                 default=None)
    add_pbs_arguments(mindexbwaparser, jobName="bwa_index",
                      walltime="03:00:00", mem="30G", cpus=1)
    
    # Map > index > salmon mode
    mindexsalmonparser = subMapIndexParsers.add_parser("salmon",
                                                       parents=[p],
                                                       add_help=False,
                                                       help="Index a transcripts FASTA file with salmon index")
    mindexsalmonparser.set_defaults(func=map_index_salmon, scriptSuffix="salmon_index")
    mindexsalmonparser.add_argument("-t", "--transcripts", dest="transcripts",
                                    required=False,
                                    action=UserSet,
                                    help="""Optionally, specify the location of the transcripts FASTA file
                                    to index; default == left as a placeholder""",
                                    default=None)
    mindexsalmonparser.add_argument("--genome", dest="genome",
                                    required=False,
                                    action=UserSet,
                                    help="""Optionally, specify the genome FASTA file to build a decoy-aware
                                    index, which reduces false mappings from unannotated genomic sequence
                                    (recommended); default == no decoys""",
                                    default=None)
    mindexsalmonparser.add_argument("-o", "--index", dest="indexDir",
                                    required=False,
                                    help="""Optionally, specify the index directory to create; default ==
                                    '<transcripts>_salmon_index' if -t is given, otherwise left as a
                                    placeholder""",
                                    default=None)
    mindexsalmonparser.add_argument("-k", "--kmer", dest="kmer",
                                    required=False,
                                    type=int,
                                    help="""Optionally, specify the k-mer length, which must be odd; consider
                                    lowering it for reads shorter than 75 bp; default == %(default)s""",
                                    default=31)
    mindexsalmonparser.add_argument("--ram-limit", dest="ramLimit",
                                    required=False,
                                    type=int,
                                    help="""Optionally, specify the RAM limit (in GiB) for salmon's index
                                    building, which must be less than --mem; default == 75%% of --mem""",
                                    default=None)
    mindexsalmonparser.add_argument("--salmon", dest="salmonDir",
                                    required=False,
                                    action=UserSet,
                                    help="""Optionally, specify the directory containing the salmon executable;
                                    default == '%(default)s'""",
                                    default=SALMON_DIR)
    add_pbs_arguments(mindexsalmonparser, jobName="salmon_index",
                      walltime="24:00:00", mem="65G", cpus=8)
    
    # Map > index > star mode
    mindexstarparser = subMapIndexParsers.add_parser("star",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Index a reference genome FASTA and GTF annotation with STAR")
    mindexstarparser.set_defaults(func=map_index_star, scriptSuffix="star_index")
    mindexstarparser.add_argument("-r", "--reference", dest="genome",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the location of the (uncompressed) reference
                                  genome FASTA file to index; default == left as a placeholder""",
                                  default=None)
    mindexstarparser.add_argument("--gtf", dest="gtf",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the location of the (uncompressed) gene
                                  annotation GTF file; convert GFF3 files to GTF first; default == left
                                  as a placeholder""",
                                  default=None)
    mindexstarparser.add_argument("-o", "--index", dest="indexDir",
                                  required=False,
                                  help="""Optionally, specify the index directory to create; default ==
                                  '<reference>_STAR_index' if -r is given, otherwise left as a
                                  placeholder""",
                                  default=None)
    mindexstarparser.add_argument("--overhang", dest="overhang",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the splice junction overhang, which should
                                  ideally be the read length minus 1; default == %(default)s""",
                                  default=100)
    mindexstarparser.add_argument("--module", dest="starModule",
                                  required=False,
                                  help="""Optionally, specify the STAR module to load;
                                  default == '%(default)s'""",
                                  default=STAR_MODULE)
    add_pbs_arguments(mindexstarparser, jobName="star_index",
                      walltime="04:00:00", mem="50G", cpus=8)
    
    # Map > index > giraffe mode
    mindexgiraffeparser = subMapIndexParsers.add_parser("giraffe",
                                                        parents=[p],
                                                        add_help=False,
                                                        help="""Prepare a pangenome graph and its variants for 'map giraffe'
                                                        and 'call giraffe'""")
    mindexgiraffeparser.set_defaults(func=map_index_giraffe, scriptSuffix="giraffe_index")
    mindexgiraffeparser.add_argument("-g", "--gbz", dest="gbz",
                                     required=False,
                                     action=UserSet,
                                     help="""Optionally, specify the location of the pangenome graph GBZ file
                                     (e.g., cactus-pangenome's .d2.gbz); default == left as a placeholder""",
                                     default=None)
    mindexgiraffeparser.add_argument("--vcf", dest="vcf",
                                     required=False,
                                     action=UserSet,
                                     help="""Optionally, specify the location of the pangenome's variants VCF
                                     (e.g., cactus-pangenome's .wave.vcf.gz); default == left as a placeholder""",
                                     default=None)
    mindexgiraffeparser.add_argument("--refsample", dest="refSample",
                                     required=False,
                                     help="""Optionally, specify the sample whose paths form the linear
                                     reference; default == the graph's only reference sample""",
                                     default="")
    mindexgiraffeparser.add_argument("-o", "--index", dest="indexDir",
                                     required=False,
                                     help="""Optionally, specify the index directory to create; default ==
                                     '<gbz without .gbz>_giraffe_index' if -g is given, otherwise left as
                                     a placeholder""",
                                     default=None)
    mindexgiraffeparser.add_argument("--sort-mem", dest="sortMem",
                                     required=False,
                                     help="""Optionally, specify the memory for bcftools sort, which should
                                     be well below --mem; default == '%(default)s'""",
                                     default="4G")
    mindexgiraffeparser.add_argument("--conda", dest="condaEnv",
                                     required=False,
                                     help="""Optionally, specify the conda environment containing samtools,
                                     bcftools, bgzip and tabix; default == '%(default)s'""",
                                     default=CACTUS_CONDA_ENV)
    mindexgiraffeparser.add_argument("--vg", dest="vgDir",
                                     required=False,
                                     action=UserSet,
                                     help="""Optionally, specify the directory containing the vg executable;
                                     default == '%(default)s'""",
                                     default=VG_DIR)
    add_pbs_arguments(mindexgiraffeparser, jobName="giraffe_index",
                      walltime="12:00:00", mem="60G", cpus=8)
    
    # Map > rna subparser
    mrnaparser = subMapParsers.add_parser("rna",
                                          parents=[p],
                                          add_help=False,
                                          help="RNAseq read mapping and quantification")
    
    subMapRnaParsers = mrnaparser.add_subparsers(dest="mapRnaMode",
                                                 required=True)
    
    # Map > rna > salmon mode
    mrnasalmonparser = subMapRnaParsers.add_parser("salmon",
                                                   parents=[p],
                                                   add_help=False,
                                                   help="""Quantify RNAseq reads against a transcriptome with salmon
                                                   (an array job with one subjob per sample)""")
    mrnasalmonparser.set_defaults(func=map_rna_salmon, scriptSuffix="salmon_quant")
    mrnasalmonparser.add_argument("-i", "--index", dest="indexDir",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the salmon index directory (see 'map index
                                  salmon'); default == left as a placeholder""",
                                  default=None)
    add_reads_arguments(mrnasalmonparser, allowSingleEnd=True)
    mrnasalmonparser.add_argument("--outdir", dest="outputDir",
                                  required=False,
                                  help="""Optionally, specify the output directory, relative to the directory
                                  the job is submitted from, which will contain a subdirectory for each
                                  sample; default == '%(default)s'""",
                                  default="quant")
    mrnasalmonparser.add_argument("--libtype", dest="libType",
                                  required=False,
                                  help="""Optionally, specify the salmon library type (e.g., ISR for paired
                                  stranded reads), or A to detect it automatically; default == '%(default)s'""",
                                  default="A")
    mrnasalmonparser.add_argument("-g", "--genemap", dest="geneMap",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify a GTF/GFF annotation or transcript-to-gene TSV
                                  to also produce gene-level estimates (quant.genes.sf); default == none""",
                                  default=None)
    mrnasalmonparser.add_argument("--bias", dest="bias",
                                  required=False,
                                  choices=["none", "gc", "seq", "both"],
                                  help="""Optionally, specify which bias corrections to apply (fragment GC
                                  and/or sequence-specific); default == 'gc' for paired reads, otherwise
                                  'none'""",
                                  default=None)
    mrnasalmonparser.add_argument("--bootstraps", dest="bootstraps",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the number of bootstrap replicates, which
                                  tools like sleuth or fishpond use to model quantification
                                  uncertainty; default == %(default)s""",
                                  default=0)
    mrnasalmonparser.add_argument("--salmon", dest="salmonDir",
                                  required=False,
                                  action=UserSet,
                                  help="""Optionally, specify the directory containing the salmon executable;
                                  default == '%(default)s'""",
                                  default=SALMON_DIR)
    add_pbs_arguments(mrnasalmonparser, jobName="salmon_quant",
                      walltime="04:00:00", mem="15G", cpus=5)
    
    # Map > rna > star mode
    mrnastarparser = subMapRnaParsers.add_parser("star",
                                                 parents=[p],
                                                 add_help=False,
                                                 help="""Map RNAseq reads to a genome with STAR, producing sorted
                                                 BAMs and gene counts (an array job with one subjob per sample)""")
    mrnastarparser.set_defaults(func=map_rna_star, scriptSuffix="star_align")
    mrnastarparser.add_argument("-i", "--index", dest="indexDir",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the STAR index directory (see 'map index
                                star'); default == left as a placeholder""",
                                default=None)
    add_reads_arguments(mrnastarparser, allowSingleEnd=True)
    mrnastarparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the directory
                                the job is submitted from, which will contain a subdirectory for each
                                sample; default == '%(default)s'""",
                                default="star")
    mrnastarparser.add_argument("--twopass", dest="twopass",
                                required=False,
                                action="store_true",
                                help="""Optionally, use STAR's two-pass mode, which re-maps each sample
                                using the novel splice junctions found in its first pass""",
                                default=False)
    mrnastarparser.add_argument("--module", dest="starModule",
                                required=False,
                                help="""Optionally, specify the STAR module to load;
                                default == '%(default)s'""",
                                default=STAR_MODULE)
    add_pbs_arguments(mrnastarparser, jobName="star_align",
                      walltime="04:00:00", mem="20G", cpus=4)
    
    # QC subparser
    qcparser = subparsers.add_parser("qc",
                                     parents=[p],
                                     add_help=False,
                                     help="Quality control jobs")
    
    subQcParsers = qcparser.add_subparsers(dest="qcMode",
                                           required=True)
    
    # QC > library subparser
    qclibraryparser = subQcParsers.add_parser("library",
                                              parents=[p],
                                              add_help=False,
                                              help="Sequencing library quality control")
    
    subQcLibraryParsers = qclibraryparser.add_subparsers(dest="qcLibraryMode",
                                                         required=True)
    
    # QC > library > trim mode
    qctrimparser = subQcLibraryParsers.add_parser("trim",
                                                  parents=[p],
                                                  add_help=False,
                                                  help="""Trim adapters and low-quality ends from short reads with
                                                  bbduk (an array job with one subjob per sample)""")
    qctrimparser.set_defaults(func=qc_library_trim, scriptSuffix="trim_reads")
    add_reads_arguments(qctrimparser, allowSingleEnd=True)
    qctrimparser.add_argument("--outdir", dest="outputDir",
                              required=False,
                              help="""Optionally, specify the output directory, relative to the
                              directory the job is submitted from, where trimmed reads are written
                              as <sample>_1.fq.gz and <sample>_2.fq.gz (or <sample>.fq.gz if
                              single-end); default == '%(default)s'""",
                              default="trimmed")
    qctrimparser.add_argument("--adapters", dest="adapters",
                              required=False,
                              action=UserSet,
                              help="""Optionally, specify a FASTA file of adapter sequences to trim;
                              default == '%(default)s', the adapters bundled with BBTools""",
                              default="adapters")
    qctrimparser.add_argument("--trimq", dest="trimq",
                              required=False,
                              type=int,
                              help="""Optionally, specify the quality to trim both read ends to;
                              default == %(default)s""",
                              default=5)
    qctrimparser.add_argument("--minlen", dest="minLength",
                              required=False,
                              type=int,
                              help="""Optionally, specify the minimum length of trimmed reads to keep,
                              with shorter reads discarded along with their mates; default == %(default)s""",
                              default=25)
    qctrimparser.add_argument("--conda", dest="condaEnv",
                              required=False,
                              help="""Optionally, specify the conda environment containing BBTools;
                              default == '%(default)s'""",
                              default=READQC_CONDA_ENV)
    add_pbs_arguments(qctrimparser, jobName="trim_reads",
                      walltime="06:00:00", mem="35G", cpus=4)
    
    # QC > library > fastqc mode
    qcfastqcparser = subQcLibraryParsers.add_parser("fastqc",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="""Check reads with FastQC (an array job with one subjob per
                                                    sample), then summarise every sample's reports in an Excel table
                                                    with annotarium""")
    qcfastqcparser.set_defaults(func=qc_library_fastqc)
    add_reads_arguments(qcfastqcparser, allowSingleEnd=True)
    qcfastqcparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from, where each sample's FastQC reports
                                are written to <outdir>/<sample>/; default == '%(default)s'""",
                                default="fastqc")
    qcfastqcparser.add_argument("-o", "--output", dest="outputFile",
                                required=False,
                                help="""Optionally, specify the Excel (.xlsx) file to write the summary
                                table to; default == '<outdir>/fastqc_summary.xlsx'""",
                                default=None)
    qcfastqcparser.add_argument("--module", dest="fastqcModule",
                                required=False,
                                help="""Optionally, specify the FastQC module to load;
                                default == '%(default)s'""",
                                default=FASTQC_MODULE)
    add_annotarium_argument(qcfastqcparser)
    qcfastqcparser.add_argument("--name", dest="jobName",
                                required=False,
                                help="""Optionally, specify the PBS job name, which also names the job
                                scripts '<name>.sh' and '<name>_tabulate.sh'; default == '%(default)s'""",
                                default="fastqc")
    add_pbs_resource_arguments(qcfastqcparser, step="fastqc", title="PBS resources: FastQC (array job)",
                               walltime="02:00:00", mem="25G", cpus=4)
    add_pbs_resource_arguments(qcfastqcparser, step="tabulate", title="PBS resources: report tabulation",
                               walltime="00:30:00", mem="4G", cpus=1)
    add_pbs_submission_arguments(qcfastqcparser)
    
    # QC > library > kraken2 mode
    qckrakenparser = subQcLibraryParsers.add_parser("kraken2",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="""Classify reads taxonomically with kraken2 (one sample after another,
                                                    loading the database once), then combine every sample's report into tables""")
    qckrakenparser.set_defaults(func=qc_library_kraken2)
    add_reads_arguments(qckrakenparser, allowSingleEnd=True)
    qckrakenparser.add_argument("--db", dest="db",
                                required=False,
                                action=UserSet,
                                help="""Optionally, specify the kraken2 database directory;
                                default == '%(default)s'""",
                                default=KRAKEN2_DB)
    qckrakenparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from, where each sample's results are
                                written to <outdir>/<sample>/; default == '%(default)s'""",
                                default="kraken2")
    qckrakenparser.add_argument("-p", "--prefix", dest="prefix",
                                required=False,
                                help="""Optionally, specify the prefix of the combined tables written to
                                --outdir as <prefix>.tsv and <prefix>.reformat.tsv; default == '%(default)s'""",
                                default="kraken_summary")
    qckrakenparser.add_argument("--conda", dest="condaEnv",
                                required=False,
                                help="""Optionally, specify the conda environment containing kraken2,
                                KrakenTools, Krona and pandas; default == '%(default)s'""",
                                default=KRAKEN2_CONDA_ENV)
    add_varscripts_argument(qckrakenparser)
    qckrakenparser.add_argument("--name", dest="jobName",
                                required=False,
                                help="""Optionally, specify the PBS job name, which also names the job
                                scripts '<name>.sh' and '<name>_tabulate.sh'; default == '%(default)s'""",
                                default="kraken2")
    add_pbs_resource_arguments(qckrakenparser, step="classify", title="PBS resources: kraken2 (all samples)",
                               walltime="08:00:00", mem="160G", cpus=4)
    add_pbs_resource_arguments(qckrakenparser, step="tabulate", title="PBS resources: report tabulation",
                               walltime="00:10:00", mem="10G", cpus=1)
    add_pbs_submission_arguments(qckrakenparser)
    
    # QC > library > smudgeplot mode
    qcsmudgeparser = subQcLibraryParsers.add_parser("smudgeplot",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="""Infer each sample's ploidy from k-mer pairs with FastK and smudgeplot
                                                    (an array job with one subjob per sample), then tabulate every sample's
                                                    most likely ploidy""")
    qcsmudgeparser.set_defaults(func=qc_library_smudgeplot)
    add_reads_arguments(qcsmudgeparser, allowSingleEnd=True)
    qcsmudgeparser.add_argument("--outdir", dest="outputDir",
                                required=False,
                                help="""Optionally, specify the output directory, relative to the
                                directory the job is submitted from, where each sample's results are
                                written to <outdir>/<sample>/; default == '%(default)s'""",
                                default="smudgeplot")
    qcsmudgeparser.add_argument("-o", "--output", dest="outputFile",
                                required=False,
                                help="""Optionally, specify the file to write the table of every sample's
                                most likely ploidy to; default == '<outdir>/ploidy_numbers.tsv'""",
                                default=None)
    qcsmudgeparser.add_argument("-g", "--genome-size", dest="genomeSize",
                                required=False,
                                help="""Optionally, specify the approximate haploid genome size in bp,
                                optionally with a k, M or G suffix (e.g., 350M or 1.2G), from which each
                                sample's sequencing depth, and so its --L, is estimated; ignored if --L
                                is given; default == left as a placeholder""",
                                default=None)
    qcsmudgeparser.add_argument("--ploidy", dest="ploidy",
                                required=False,
                                type=int,
                                help="""Optionally, specify the highest ploidy expected, which divides the
                                sequencing depth between genome copies when estimating --L; over-estimating
                                it only lowers --L; default == %(default)s""",
                                default=2)
    qcsmudgeparser.add_argument("--L", dest="errorThreshold",
                                required=False,
                                type=int,
                                help="""Optionally, specify the count below which k-mers are considered
                                erroneous (smudgeplot hetmers -L) for every sample; default == estimated
                                for each sample as half its k-mer coverage per genome copy, from its
                                bases sequenced (estimated from the read files' sizes and their first
                                reads), --genome-size and --ploidy""",
                                default=None)
    qcsmudgeparser.add_argument("--keep-tables", dest="keepTables",
                                required=False,
                                action="store_true",
                                help="""Optionally, keep each sample's FastK k-mer table, which is needed
                                to rerun smudgeplot hetmers with another --L but can be large; each sample's
                                k-mer histogram is always kept""",
                                default=False)
    qcsmudgeparser.add_argument("--conda", dest="condaEnv",
                                required=False,
                                help="""Optionally, specify the conda environment containing smudgeplot
                                and FastK; default == '%(default)s'""",
                                default=SMUDGEPLOT_CONDA_ENV)
    qcsmudgeparser.add_argument("--name", dest="jobName",
                                required=False,
                                help="""Optionally, specify the PBS job name, which also names the job
                                scripts '<name>.sh' and '<name>_tabulate.sh'; default == '%(default)s'""",
                                default="smudgeplot")
    add_pbs_resource_arguments(qcsmudgeparser, step="smudgeplot", title="PBS resources: FastK and smudgeplot (array job)",
                               walltime="00:30:00", mem="30G", cpus=8)
    add_pbs_resource_arguments(qcsmudgeparser, step="tabulate", title="PBS resources: ploidy tabulation",
                               walltime="00:10:00", mem="1G", cpus=1)
    add_pbs_submission_arguments(qcsmudgeparser)
    
    # SRA subparser
    sraparser = subparsers.add_parser("sra",
                                      parents=[p],
                                      add_help=False,
                                      help="NCBI Sequence Read Archive (SRA) handling")
    
    subSraParsers = sraparser.add_subparsers(dest="sraMode",
                                             required=True)
    
    # SRA > download mode
    sradownloadparser = subSraParsers.add_parser("download",
                                                 parents=[p],
                                                 add_help=False,
                                                 help="""Download SRA runs with prefetch and fasterq-dump as gzipped FASTQ
                                                 (an array job with one subjob per accession)""")
    sradownloadparser.set_defaults(func=sra_download, scriptSuffix="sra_download")
    sradownloadparser.add_argument("-i", "--accessions", dest="accessions",
                                   required=False,
                                   nargs="+",
                                   help="""Optionally, specify one or more SRA run accessions to download
                                   (e.g., SRR1234567), or experiment, sample or study accessions (e.g.,
                                   SRX1234567, SRS1234567 or SRP123456) whose runs are found with NCBI's
                                   E-utilities and downloaded; default == none if -f is given, otherwise
                                   left as a placeholder""",
                                   default=None)
    sradownloadparser.add_argument("-f", "--file", dest="accessionFiles",
                                   required=False,
                                   nargs="+",
                                   help="""Optionally, specify one or more text files listing accessions
                                   to download (as for -i), one per line, in addition to any given
                                   with -i""",
                                   default=None)
    sradownloadparser.add_argument("--outdir", dest="outputDir",
                                   required=False,
                                   help="""Optionally, specify the output directory, relative to the
                                   directory the job is submitted from, where paired runs are written as
                                   <accession>_1.fq.gz and <accession>_2.fq.gz, and single-end runs as
                                   <accession>.fq.gz; default == '%(default)s'""",
                                   default="sra_reads")
    sradownloadparser.add_argument("--sratools", dest="sratoolsDir",
                                   required=False,
                                   action=UserSet,
                                   help="""Optionally, specify the SRA Toolkit directory (containing
                                   bin/prefetch); default == '%(default)s'""",
                                   default=SRATOOLS_DIR)
    add_pbs_arguments(sradownloadparser, jobName="sra_download",
                      walltime="06:00:00", mem="8G", cpus=4)
    
    check_reserved_dests(subParentParser)
    args = subParentParser.parse_args()
    if not hasattr(args, "userSet"): # only set by UserSet actions when they are used
        args.userSet = set()

    # Split into mode-specific validation functions
    if args.mode == "annotable":
        print("## psst.py - Annotation table handling ##")
        validate_at(args)
        atmain(args)
    if args.mode == "assembly":
        print("## psst.py - Genome assembly handling ##")
        validate_as(args)
        asmain(args)
    if args.mode == "basecalling":
        print("## psst.py - Basecalling handling ##")
        validate_bc(args)
        bcmain(args)
    if args.mode == "basespace":
        print("## psst.py - BaseSpace handling ##")
        validate_bs(args)
        bsmain(args)
    if args.mode == "binge":
        print("## psst.py - BINge handling ##")
        validate_bi(args)
        bimain(args)
    if args.mode == "blast":
        print("## psst.py - BLAST handling ##")
        validate_b(args)
        bmain(args)

    if args.mode == "call":
        print("## psst.py - Variant calling handling ##")
        validate_c(args)
        cmain(args)
    if args.mode == "clustering":
        print("## psst.py - Clustering handling ##")
        validate_cl(args)
        clmain(args)
    if args.mode == "hic":
        print("## psst.py - Hi-C handling ##")
        validate_h(args)
        hmain(args)
    if args.mode == "pangenome":
        print("## psst.py - Pangenome handling ##")
        validate_pg(args)
        pgmain(args)
    if args.mode == "map":
        print("## psst.py - Read mapping handling ##")
        validate_m(args)
        mmain(args)
    if args.mode == "qc":
        print("## psst.py - Quality control handling ##")
        validate_qc(args)
        qcmain(args)
    if args.mode == "sra":
        print("## psst.py - SRA handling ##")
        validate_sra(args)
        sramain(args)
    
    # Validate PBS arguments and write (+/- submit) the job script(s)
    if args.pbsMode != None:
        validate_pbs_submission(args)
    if args.pbsMode == "single":
        validate_pbs_job(args)
    args.func(args)

    # Print completion flag if we reach this point
    print("Program completed successfully!")

def atmain(args):
    # Split into sub-mode-specific validation functions
    if args.annotableMode == "generate":
        print("## Annotable generation ##")
        validate_at_generate(args)

def asmain(args):
    # Split into sub-mode-specific validation functions
    if args.assemblyMode == "hifiasm":
        print("## hifiasm genome assembly ##")
        validate_as_hifiasm(args)
    if args.assemblyMode == "revcomp":
        print("## Phase contigs and orient them to match a reference ##")
        validate_as_revcomp(args)
    if args.assemblyMode == "scaffolding":
        print("## Phase contigs and scaffold each haplotype ##")
        validate_as_scaffolding(args)
    if args.assemblyMode == "braker3":
        print("## BRAKER3 gene annotation ##")
        validate_as_braker3(args)

def bcmain(args):
    # Split into sub-mode-specific validation functions
    if args.basecallingMode == "dorado":
        print("## dorado basecalling and read correction ##")
        validate_bc_dorado(args)

def bsmain(args):
    # Split into sub-mode-specific validation functions
    if args.basespaceMode == "download":
        print("## BaseSpace project download ##")
        validate_bs_download(args)
    if args.basespaceMode == "prepare":
        print("## Prepare reads split across lanes ##")
        validate_bs_prepare(args)
    if args.basespaceMode == "archive":
        print("## Archive downloaded reads ##")
        validate_bs_archive(args)

def bimain(args):
    # Split into sub-mode-specific validation functions
    if args.bingeMode == "cluster":
        print("## BINge sequence clustering ##")
        validate_bi_cluster(args)

def bmain(args):
    # Split into sub-mode-specific validation functions
    if args.blastMode == "run":
        validate_b_run(args)
        if args.blastRunMode == "mmseqs2":
            print("## MMseqs2 query ##")
            validate_b_run_mmseqs2(args)

def cmain(args):
    # Split into sub-mode-specific validation functions
    if args.callMode == "short":
        print("## bcftools short read variant calling ##")
        validate_c_short(args)
    if args.callMode == "giraffe":
        print("## bcftools pangenome variant genotyping ##")
        validate_c_giraffe(args)
    if args.callMode == "filter":
        print("## bcftools variant filtering ##")
        validate_c_filter(args)
    if args.callMode == "nanopore":
        print("## bcftools nanopore variant calling ##")
        validate_c_nanopore(args)

def clmain(args):
    # Split into sub-mode-specific validation functions
    if args.clusteringMode == "mmseqs2":
        print("## MMseqs2 clustering ##")
        validate_cl_mmseqs2(args)
    if args.clusteringMode == "cdhit":
        print("## CD-HIT clustering ##")
        validate_cl_cdhit(args)

def hmain(args):
    # Split into sub-mode-specific validation functions
    if args.hicMode == "contacts":
        print("## bwa mem Hi-C read mapping and .hic generation ##")
        validate_h_contacts(args)

def mmain(args):
    # Split into sub-mode-specific validation functions
    if args.mapMode == "short":
        print("## bwa mem short read mapping ##")
        validate_m_short(args)
    if args.mapMode == "giraffe":
        print("## vg giraffe pangenome read mapping ##")
        validate_m_giraffe(args)
    if args.mapMode == "nanopore":
        print("## minimap2 nanopore read mapping ##")
        validate_m_nanopore(args)
    if args.mapMode == "index":
        validate_m_index(args)
        if args.mapIndexMode == "bwa":
            print("## bwa reference indexing ##")
            validate_m_index_bwa(args)
        if args.mapIndexMode == "salmon":
            print("## salmon transcriptome indexing ##")
            validate_m_index_salmon(args)
        if args.mapIndexMode == "star":
            print("## STAR genome indexing ##")
            validate_m_index_star(args)
        if args.mapIndexMode == "giraffe":
            print("## vg giraffe pangenome indexing ##")
            validate_m_index_giraffe(args)
    if args.mapMode == "rna":
        validate_m_rna(args)
        if args.mapRnaMode == "salmon":
            print("## salmon RNAseq quantification ##")
            validate_m_rna_salmon(args)
        if args.mapRnaMode == "star":
            print("## STAR RNAseq mapping ##")
            validate_m_rna_star(args)

def pgmain(args):
    # Split into sub-mode-specific validation functions
    if args.pangenomeMode == "create":
        print("## cactus-pangenome graph creation ##")
        validate_pg_create(args)

def qcmain(args):
    # Split into sub-mode-specific validation functions
    if args.qcMode == "library":
        validate_qc_library(args)
        if args.qcLibraryMode == "trim":
            print("## bbduk read trimming ##")
            validate_qc_library_trim(args)
        if args.qcLibraryMode == "fastqc":
            print("## FastQC read checking ##")
            validate_qc_library_fastqc(args)
        if args.qcLibraryMode == "kraken2":
            print("## kraken2 read classification ##")
            validate_qc_library_kraken2(args)
        if args.qcLibraryMode == "smudgeplot":
            print("## FastK and smudgeplot ploidy inference ##")
            validate_qc_library_smudgeplot(args)

def sramain(args):
    # Split into sub-mode-specific validation functions
    if args.sraMode == "download":
        print("## SRA run download ##")
        validate_sra_download(args)

if __name__ == "__main__":
    main()
