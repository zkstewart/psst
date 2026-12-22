# Tests of psst's command line: every mode generates valid job scripts with only --rpid,
# validation errors are raised before anything is written, and --qsub submits (or
# refuses to submit) as expected.

import glob, gzip, os, re, subprocess, sys

import pytest

from conftest import PSST, RPID, run_psst

def discover_modes(path=()):
    '''
    Finds every leaf mode (e.g., ('map', 'index', 'bwa')) by walking psst's -h output,
    so that new modes are tested without updating this file.
    '''
    result = subprocess.run([sys.executable, PSST, *path, "-h"], capture_output=True, text=True)
    match = re.search(r"positional arguments:\n\s+\{([a-z0-9_,]+)\}", result.stdout)
    if match == None:
        return [ path ]
    return [ mode for choice in match.group(1).split(",") for mode in discover_modes(path + (choice,)) ]

# Modes which run immediately rather than writing a job script
NON_JOB_MODES = [ ("basespace", "prepare") ]
MODES = [ m for m in discover_modes() if m not in NON_JOB_MODES ]

def written_scripts(directory):
    return sorted(glob.glob(os.path.join(directory, "**", "*.sh"), recursive=True))

def reported_placeholders(stdout):
    match = re.search(r"placeholders to fill in before submission: (.+)", stdout)
    return set(match.group(1).split(", ")) if match else set()

def test_modes_are_discovered():
    assert ("blast", "run", "mmseqs2") in MODES
    assert ("call", "short") in MODES
    assert ("map", "index", "giraffe") in MODES
    assert ("hic", "contacts") in MODES
    assert ("qc", "library", "trim") in MODES

@pytest.mark.parametrize("mode", MODES, ids=" ".join)
def test_mode_generates_with_only_rpid(mode, tmp_path):
    result = run_psst(list(mode), tmp_path)
    scripts = written_scripts(str(tmp_path))
    assert scripts != [], "no job script was written"
    placeholders = set()
    for script in scripts:
        text = open(script).read()
        assert text.startswith("#!/bin/bash -l\n")
        assert f"#PBS -P {RPID}" in text
        subprocess.run(["bash", "-n", script], check=True) # valid bash syntax
        placeholders.update(re.findall(r"@@([A-Za-z_][A-Za-z0-9_]*)@@", text))
    assert placeholders == reported_placeholders(result.stdout)

@pytest.mark.parametrize("mode", MODES, ids=" ".join)
def test_mode_refuses_existing_scripts(mode, tmp_path):
    run_psst(list(mode), tmp_path)
    result = run_psst(list(mode), tmp_path, check=False)
    assert result.returncode != 0
    assert "already exists" in result.stderr

@pytest.mark.parametrize("mode", MODES, ids=" ".join)
def test_qsub_refused_with_placeholders(mode, tmp_path, fake_qsub):
    env, logFile = fake_qsub
    previewDir, workDir = tmp_path / "preview", tmp_path / "work"
    previewDir.mkdir()
    workDir.mkdir()
    if mode == ("basecalling", "dorado"):
        (workDir / "pod5").mkdir() # dorado refuses --qsub without its input directory
    if reported_placeholders(run_psst(list(mode), previewDir).stdout) == set():
        pytest.skip("mode has no placeholders by default")
    result = run_psst(list(mode) + ["--qsub"], workDir, env=env, check=False)
    assert result.returncode != 0
    assert "--qsub cannot be used while job scripts have unfilled placeholders" in result.stderr
    assert written_scripts(str(workDir)) == [] # nothing is written
    assert not os.path.exists(logFile)

def test_invalid_rpid_rejected(tmp_path):
    result = subprocess.run([sys.executable, PSST, "call", "short", "--rpid", "BAD"],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0
    assert "must be 6 letters followed by 4 numbers" in result.stderr

@pytest.fixture
def inputs(tmp_path):
    '''
    Creates small input files for validation tests, returning a dict of their locations.
    '''
    files = {}
    files["genome"] = tmp_path / "genome.fa"
    files["genome"].write_text(">chr1\nACGT\n>chr2\nACGT\n")
    (tmp_path / "genome.fa.fai").write_text("chr1\t4\t6\t4\t5\nchr2\t4\t17\t4\t5\n")
    files["nofai"] = tmp_path / "nofai.fa"
    files["nofai"].write_text(">chr1\nACGT\n")
    files["bams"] = tmp_path / "bams"
    files["bams"].mkdir()
    for sample in ["s1", "s2"]:
        (files["bams"] / f"{sample}.sorted.md.bam").write_text("not a real BAM")
        (files["bams"] / f"{sample}.sorted.md.bam.bai").write_text("")
    files["unindexed"] = tmp_path / "unindexed"
    files["unindexed"].mkdir()
    (files["unindexed"] / "s1.sorted.md.bam").write_text("")
    files["reads"] = tmp_path / "reads"
    files["reads"].mkdir()
    for sample in ["s1", "s2"]:
        for r in [1, 2]:
            (files["reads"] / f"{sample}_{r}.fq.gz").write_text("")
    files["unpaired"] = tmp_path / "unpaired"
    files["unpaired"].mkdir()
    (files["unpaired"] / "s1_1.fq.gz").write_text("")
    files["gbz"] = tmp_path / "graph.gbz"
    files["gbz"].write_text("")
    files["giraffe"] = tmp_path / "pg_giraffe_index"
    files["giraffe"].mkdir()
    for name in ["pangenome.gbz", "pangenome.dist", "pangenome.min", "pangenome.zipcodes",
                 "reference.fa", "targets.tsv.gz"]:
        (files["giraffe"] / name).write_text("")
    (files["giraffe"] / "reference.fa.fai").write_text("reference#0#chr1\t4\t6\t4\t5\n")
    with gzip.open(files["giraffe"] / "sites.vcf.gz", "wt") as fileOut:
        fileOut.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\ts1\n")
    files["cactus"] = tmp_path / "cactus_graph" # a "pangenome create" graph directory, not an index
    files["cactus"].mkdir()
    for name in ["fd.gbz", "fd.d2.gbz", "fd.vcf.gz", "fd.d2.vcf.gz", "fd.wave.vcf.gz"]:
        (files["cactus"] / name).write_text("")
    files["braker"] = tmp_path / "braker_run" # an "assembly braker3" output directory, after a run
    (files["braker"] / "augustus_config").mkdir(parents=True)
    files["phased"] = tmp_path / "phased" # an assembly mode's output directory, after a run
    (files["phased"] / "phase").mkdir(parents=True)
    (files["phased"] / "phase" / "phasing.tsv").write_text("")
    (files["phased"] / "partition1.fasta").write_text("")
    files["genomes"] = tmp_path / "genomes"
    files["genomes"].mkdir()
    for name in ["ref.fa", "A.hap1.fa", "A.hap2.fa", "B.fa", "v1.2.fa", "A.fa"]:
        (files["genomes"] / name).write_text(">c\nACGT\n")
    files["seqfile"] = tmp_path / "seqfile.txt"
    files["seqfile"].write_text(f"A.1\t{files['genomes']}/A.hap1.fa\nref\t{files['genomes']}/ref.fa\n" +
                                f"B.0\t{files['genomes']}/B.fa\n")
    files["bingein"] = tmp_path / "bingein"
    files["bingein"].mkdir()
    gff3 = "chr1\t.\tgene\t1\t9\t.\t+\t.\tID=g\n"
    for name, text in [("A.fa", ">c\nACGT\n"), ("A.gff3", gff3), ("B.fa", ">c\nACGT\n"), ("B.x.gff3", gff3),
                       ("pep.aa", ">p\nMELP\n"), ("a,b.fa", ">c\nACGT\n")]:
        (files["bingein"] / name).write_text(text)
    files["sra"] = tmp_path / "sra.txt"
    files["sra"].write_text("SRR1\nSRR22\n")
    files["badsra"] = tmp_path / "badsra.txt"
    files["badsra"].write_text("SRR1\nsample\n")
    files["vgdir"] = tmp_path / "vgdir"
    files["vgdir"].mkdir()
    (files["vgdir"] / "vg").write_text("")
    files["k2db"] = tmp_path / "k2db"
    files["k2db"].mkdir()
    (files["k2db"] / "hash.k2d").write_bytes(b"\0" * 2 * 1024**2) # larger than --classify-mem 1M
    return { k: str(v) for k, v in files.items() }

VALIDATION_ERRORS = [
    # assembly modes
    (["assembly", "revcomp", "-i", "{genome}.missing"], "Contig FASTA file (-i"),
    (["assembly", "revcomp", "-i", "{genome}", "{genome}"], "given more than once to -i"),
    (["assembly", "revcomp", "-r", "{genome}.missing"], "Reference genome FASTA file (-r"),
    (["assembly", "revcomp", "--ploidy", "0"], "--ploidy must be >= 1"),
    (["assembly", "revcomp", "--phase", "{unpaired}"], "phasing.tsv not found in --phase"),
    (["assembly", "revcomp", "--phase", "{phased}/phase", "--ploidy", "2"], "--ploidy is only used for phasing"),
    (["assembly", "revcomp", "--phase", "{phased}/phase", "--preset", "asm5"], "--preset is only used for phasing"),
    (["assembly", "revcomp", "--outdir", "{phased}"], "already contains a phasing; give it with --phase"),
    (["assembly", "scaffolding", "--outdir", "{phased}", "--phase", "{phased}/phase"], "partition1.fasta' already exists"),
    (["assembly", "scaffolding", "--annotarium", "{unpaired}"], "annotarium.py not found in --annotarium"),
    (["assembly", "scaffolding", "--paf2dotplot", "{unpaired}"], "paf2dotplot.r not found in --paf2dotplot"),
    (["assembly", "hifiasm", "--annotarium", "{unpaired}"], "annotarium.py not found in --annotarium"),
    (["assembly", "hifiasm", "--genscripts", "{unpaired}"], "unrecognized arguments: --genscripts"),
    (["basecalling", "dorado", "--annotarium", "{unpaired}"], "annotarium.py not found in --annotarium"),
    (["assembly", "braker3", "-g", "{genome}.missing"], "Genome FASTA file (-g"),
    (["assembly", "braker3", "--proteins", "{genome}.missing"], "Protein evidence FASTA file (--proteins"),
    (["assembly", "braker3", "--sif", "{genome}.missing"], "BRAKER3 Singularity image (--sif"),
    (["assembly", "braker3", "--sra", "{sra}.missing"], "SRA accessions file (--sra"),
    (["assembly", "braker3", "--sra", "{sra}", "{sra}"], "given more than once to --sra"),
    (["assembly", "braker3", "--sra", "{badsra}"], "Line 2 of --sra file"),
    (["assembly", "braker3", "--sra", "{genome}"], "is not an SRA run accession"),
    (["assembly", "braker3", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["assembly", "braker3", "-d", "{reads}", "-rs", ".bam"], "must end with .fq, .fastq, .fq.gz or .fastq.gz"),
    (["assembly", "braker3", "-p", "a/b"], "-p 'a/b' may only contain"),
    (["assembly", "braker3", "--lineage", ""], "--lineage must be given a non-empty value"),
    (["assembly", "braker3", "--outdir", "{braker}"], "already exists from a previous BRAKER3 run"),
    # binge modes
    (["binge", "cluster", "-i", "{bingein}/missing.fa"], "-i file '"),
    (["binge", "cluster", "-i", "{bingein}/A.gff3,{bingein}/A.fa,{bingein}/B.fa"], "must be a directory or 'annotation.gff3,genome.fasta'"),
    (["binge", "cluster", "-i", "{bingein}/A.fa,{bingein}/B.fa"], "is a FASTA file"),
    (["binge", "cluster", "-i", "{bingein}/A.gff3,{bingein}/B.x.gff3"], "is not a FASTA file"),
    (["binge", "cluster", "-i", "{bingein}/B.fa"], "There are no sequences to cluster"),
    (["binge", "cluster", "-i", "{bingein}", "--exclude", "a,b*", "--ix", "{bingein}/a,b.fa"], "'mrna.fasta,cds.fasta,protein.fasta'"),
    (["binge", "cluster", "-i", "{bingein}"], "must not contain a comma"),
    (["binge", "cluster", "-i", "{bingein}/A.gff3", "{bingein}/A.fa"], "given more than once to -i"),
    (["binge", "cluster", "--ig", "{bingein}/B.x.gff3"], "has no FASTA of the same prefix"),
    (["binge", "cluster", "--ix", "{bingein}/pep.aa"], "has protein sequences"),
    (["binge", "cluster", "--ix", "{reads}"], "No transcript FASTA files were found"),
    (["binge", "cluster", "--fastaSuffix", ""], "--fastaSuffix must be given non-empty values"),
    (["binge", "cluster", "--identity", "1.5"], "--identity must be greater than 0 and at most 1"),
    (["binge", "cluster", "--vote", "0"], "--vote must be greater than 0 and at most 1"),
    (["binge", "cluster", "--translation", "7"], "is not an NCBI translation table"),
    (["binge", "cluster", "--outdir", "{reads}"], "already exists and is not a BINge directory"),
    (["binge", "cluster", "--outdir", "a b"], "not contain whitespace"),
    (["binge", "cluster", "--binge", "{unpaired}"], "BINge.py not found in --binge"),
    (["binge", "cluster", "--gmap", "{unpaired}"], "gmap_build not found in --gmap"),
    # call modes
    (["call", "short", "-r", "{nofai}"], "is not indexed; run 'samtools faidx'"),
    (["call", "short", "-r", "{genome}", "-b", "{reads}"], "No BAM files ending with '.sorted.md.bam'"),
    (["call", "short", "-b", "{unindexed}"], "BAM file(s) are not indexed"),
    (["call", "short", "--chunks", "0"], "--chunks must be >= 1"),
    (["call", "short", "-q", "-1"], "-q must be >= 0"),
    (["call", "short", "-Q", "-1"], "-Q must be >= 0"),
    (["call", "short", "--max-depth", "0"], "--max-depth must be >= 1"),
    (["call", "short", "-p", "a/b"], "must not contain whitespace or '/'"),
    (["call", "short", "-bs", ""], "-bs must be given a non-empty value"),
    (["call", "short", "--call-mem", "8X"], "is not a valid PBS memory value"),
    (["call", "short", "--concat-walltime", "49"], "exceeds the HPC limit of 48 hours"),
    (["call", "short", "--ploidy", "4"], "invalid choice"),
    (["call", "nanopore", "--hic"], "unrecognized arguments: --hic"),
    (["call", "giraffe", "--hic"], "unrecognized arguments: --hic"),
    (["call", "giraffe", "-i", "{unpaired}"], "is missing reference.fa"),
    (["call", "giraffe", "-i", "{cactus}"], "-g ../cactus_graph/fd.d2.gbz --vcf ../cactus_graph/fd.wave.vcf.gz'"),
    (["call", "filter", "-i", "{genome}.missing"], "VCF file (-i"),
    (["call", "filter", "-i", "{genome}", "-o", "out.vcf"], "must end with '.vcf.gz'"),
    (["call", "filter", "--max-missing", "1.5"], "--max-missing must be a ratio"),
    (["call", "filter", "--minq", "-1"], "--minq must be >= 0"),
    (["call", "filter", "--mac", "-1"], "--mac must be >= 0"),
    (["call", "filter", "--maf", "0.6"], "--maf must be greater than 0 and at most 0.5"),
    (["call", "filter", "--maf", "0"], "--maf must be greater than 0 and at most 0.5"),
    # pangenome modes
    (["pangenome", "create", "-i", "{genomes}/B.fa", "--seqfile", "{seqfile}"], "-i cannot be given with --seqfile"),
    (["pangenome", "create", "--haploid", "--seqfile", "{seqfile}"], "--haploid cannot be given with --seqfile"),
    (["pangenome", "create", "--haploid"], "--haploid is only used with -i"),
    (["pangenome", "create", "--seqfile", "{seqfile}.missing"], "Seqfile (--seqfile"),
    (["pangenome", "create", "--seqfile", "{seqfile}"], "Reference 'reference' is not a sample"),
    (["pangenome", "create", "--seqfile", "{seqfile}", "--refname", "A"], "Reference 'A' must be a single haploid genome"),
    (["pangenome", "create", "-i", "{genomes}/missing.fa"], "Genome FASTA file (-i"),
    (["pangenome", "create", "-i", "{genomes}/ref.fa", "{genomes}/ref.fa"], "given more than once"),
    (["pangenome", "create", "-i", "{genomes}/ref.fa"], "At least 2 genomes"),
    (["pangenome", "create", "-i", "{genomes}/ref.fa", "{genomes}/A.hap1.fa", "{genomes}/A.hap2.fa",
      "{genomes}/A.fa"], "given as both haploid and haplotype-resolved"),
    (["pangenome", "create", "-i", "{genomes}/ref.fa", "{genomes}/B.fa", "--refname", "B.0"], "end in '.<number>'"),
    (["pangenome", "create", "-i", "{genomes}/ref.fa", "{genomes}/B.fa", "--refname", "a#b"], "must not contain whitespace or '#'"),
    (["pangenome", "create", "--outdir", "{genomes}"], "already exists"),
    (["pangenome", "create", "-p", "a/b"], "must not contain whitespace or '/'"),
    (["pangenome", "create", "--giraffe", "d2"], "invalid choice"),
    # map modes
    (["map", "short", "--hic", "--singleEnd"], "--hic and --singleEnd are mutually exclusive"),
    (["map", "short", "-r", "{nofai}"], "run 'bwa index' on it first"),
    (["map", "short", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["map", "giraffe", "-i", "{unpaired}"], "is missing pangenome.gbz"),
    (["map", "giraffe", "-i", "{cactus}"], "is a pangenome graph, not a giraffe index"),
    (["map", "giraffe", "-i", "{cactus}/fd.gbz"], "-g ../cactus_graph/fd.gbz --vcf ../cactus_graph/fd.wave.vcf.gz'"),
    (["map", "giraffe", "-i", "{gbz}"], "-g ../graph.gbz --vcf <VCF>'"),
    (["map", "giraffe", "--vg", "{unpaired}"], "vg not found in --vg"),
    (["map", "giraffe", "--conda", ""], "--conda '' must be non-empty"),
    (["map", "index", "giraffe", "-g", "{genome}.missing"], "Pangenome GBZ file"),
    (["map", "index", "giraffe", "--refsample", "a b"], "must not contain whitespace or '#'"),
    (["map", "index", "giraffe", "--conda", "a b"], "--conda 'a b' must be non-empty"),
    (["map", "index", "giraffe", "-g", "{gbz}", "-o", "{giraffe}"], "already exists"),
    # qc modes
    (["qc", "library", "trim", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["qc", "library", "trim", "-d", "{genome}.missing"], "Reads directory (-d"),
    (["qc", "library", "trim", "-rs", ""], "-rs must be given a non-empty value"),
    (["qc", "library", "trim", "-d", "{reads}", "--outdir", "{reads}/../reads"], "--outdir must differ from the reads directory"),
    (["qc", "library", "trim", "--outdir", ""], "--outdir must be given a non-empty value"),
    (["qc", "library", "trim", "--adapters", "{genome}.missing"], "Adapters FASTA file (--adapters"),
    (["qc", "library", "trim", "--trimq", "-1"], "--trimq must be >= 0"),
    (["qc", "library", "trim", "--minlen", "0"], "--minlen must be >= 1"),
    (["qc", "library", "trim", "--conda", "a b"], "--conda 'a b' must be non-empty"),
    (["qc", "library", "trim", "--mem", "8X"], "is not a valid PBS memory value"),
    (["qc", "library", "fastqc", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["qc", "library", "fastqc", "-o", "summary.csv"], "must end with '.xlsx'"),
    (["qc", "library", "fastqc", "--outdir", ""], "--outdir must be given a non-empty value"),
    (["qc", "library", "fastqc", "--annotarium", "{unpaired}"], "annotarium.py not found in --annotarium"),
    (["qc", "library", "fastqc", "--module", "a b"], "--module 'a b' must be non-empty"),
    (["qc", "library", "fastqc", "--fastqc-mem", "8X"], "is not a valid PBS memory value"),
    (["qc", "library", "fastqc", "--tabulate-walltime", "49"], "exceeds the HPC limit of 48 hours"),
    (["qc", "library", "fastqc", "--name", "a b"], "must start with a letter"),
    (["qc", "library", "kraken2", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["qc", "library", "kraken2", "--db", "{unpaired}"], "hash.k2d not found in --db"),
    (["qc", "library", "kraken2", "--varscripts", "{unpaired}"], "kreport_reformat.py not found in --varscripts"),
    (["qc", "library", "kraken2", "--conda", ""], "--conda '' must be non-empty"),
    (["qc", "library", "kraken2", "-p", "a/b"], "-p 'a/b' must be non-empty"),
    (["qc", "library", "kraken2", "--outdir", ""], "--outdir must be given a non-empty value"),
    (["qc", "library", "kraken2", "--classify-cpus", "0"], "--classify-cpus must be >= 1"),
    (["qc", "library", "kraken2", "--tabulate-mem", "8X"], "is not a valid PBS memory value"),
    (["qc", "library", "smudgeplot", "-d", "{unpaired}"], "has no matching reverse read file"),
    (["qc", "library", "smudgeplot", "-g", "1.2X"], "--genome-size '1.2X' must be a number of bp"),
    (["qc", "library", "smudgeplot", "-g", "0"], "--genome-size '0' must be at least 1 bp"),
    (["qc", "library", "smudgeplot", "--L", "0"], "--L must be >= 1"),
    (["qc", "library", "smudgeplot", "--ploidy", "0"], "--ploidy must be >= 1"),
    (["qc", "library", "smudgeplot", "--conda", "a b"], "--conda 'a b' must be non-empty"),
    (["qc", "library", "smudgeplot", "--outdir", ""], "--outdir must be given a non-empty value"),
    (["qc", "library", "smudgeplot", "--smudgeplot-mem", "8X"], "is not a valid PBS memory value"),
    (["qc", "library", "smudgeplot", "--tabulate-cpus", "0"], "--tabulate-cpus must be >= 1"),
    # sra modes
    (["sra", "download", "-i", "SRR1", "sample"], "-i 'sample' is not an SRA run, experiment, sample or study accession"),
    (["sra", "download", "-f", "{badsra}"], "Line 2 of -f file"),
    (["sra", "download", "-f", "{sra}.missing"], "Accessions file (-f"),
    (["sra", "download", "-i", "SRR22", "-f", "{sra}"], "Accession(s) SRR22 are given more than once"),
    (["sra", "download", "--outdir", ""], "--outdir must be given a non-empty value"),
    (["sra", "download", "--sratools", "{unpaired}"], "bin/prefetch not found in --sratools"),
    (["sra", "download", "--mem", "8X"], "is not a valid PBS memory value"),
]

@pytest.mark.parametrize("args,message", VALIDATION_ERRORS, ids=lambda x: " ".join(x) if isinstance(x, list) else None)
def test_validation_error(args, message, inputs, tmp_path):
    workDir = tmp_path / "work"
    workDir.mkdir()
    result = run_psst([ a.format(**inputs) for a in args ], workDir, check=False)
    assert result.returncode != 0
    assert message in result.stderr
    assert written_scripts(str(workDir)) == [] # nothing is written on error

VALIDATION_WARNINGS = [
    (["binge", "cluster", "-i", "{bingein}", "--exclude", "a,b*"], "without a FASTA of the same prefix, which will not be used: B.x.gff3"),
    (["binge", "cluster", "-i", "{bingein}/A.gff3", "--ig", "{bingein}/A.gff3"], "will have their sequences clustered twice"),
    (["binge", "cluster", "--microbial"], "bacteria and archaea use 11"),
    (["assembly", "revcomp", "--phase", "{tmp}/nowhere", "--afterok", "1.pbs"], "the --afterok job(s) must create it"),
    (["call", "short", "-b", "{unindexed}", "--afterok", "1.pbs"], "are not indexed yet"),
    (["call", "short", "-b", "{tmp}/nowhere", "--afterok", "1.pbs"], "the --afterok job(s) must create them"),
    (["call", "giraffe", "-i", "{tmp}/nowhere", "--afterok", "1.pbs"], "giraffe index"),
    (["map", "giraffe", "-i", "{tmp}/nowhere", "--afterok", "1.pbs"], "giraffe index"),
    (["call", "giraffe", "-i", "{giraffe}", "-b", "{bams}"], "sample(s) s1 are also samples in"),
    (["qc", "library", "kraken2", "--db", "{k2db}", "--classify-mem", "1M"], "is less than the size of the kraken2 database"),
    (["qc", "library", "kraken2", "-d", "{reads}", "--classify-walltime", "0:15"], "may be too short to classify 2 sample(s)"),
    (["qc", "library", "smudgeplot", "-g", "1G", "--L", "8"], "--genome-size is ignored since --L was given"),
]

@pytest.mark.parametrize("args,message", VALIDATION_WARNINGS, ids=lambda x: " ".join(x) if isinstance(x, list) else None)
def test_validation_warning(args, message, inputs, tmp_path, monkeypatch):
    # Sample names are read from BAM headers, so give s1's BAM a real header for the clash test
    with gzip.open(os.path.join(inputs["bams"], "s1.sorted.md.bam"), "wb") as fileOut:
        text = b"@RG\tID:s1\tSM:s1\n"
        fileOut.write(b"BAM\x01" + len(text).to_bytes(4, "little") + text)
    workDir = tmp_path / "work"
    workDir.mkdir()
    result = run_psst([ a.format(tmp=tmp_path, **inputs) for a in args ], workDir)
    assert message in result.stdout

def test_call_chunks_capped_to_contigs(inputs, tmp_path):
    result = run_psst(["call", "short", "-r", inputs["genome"], "--chunks", "10"], tmp_path)
    assert "Reducing --chunks from 10 to the genome's 2 contig(s)" in result.stdout
    assert "#PBS -J 1-2" in open(tmp_path / "call_short.sh").read()

def test_call_derives_prefixes(inputs, tmp_path):
    run_psst(["call", "short", "-r", inputs["genome"]], tmp_path)
    assert "PREFIX=genome\n" in open(tmp_path / "call_short.sh").read()
    run_psst(["call", "giraffe", "-i", inputs["giraffe"]], tmp_path)
    text = open(tmp_path / "call_giraffe.sh").read()
    assert "PREFIX=pg\n" in text
    assert f"TARGETS={inputs['giraffe']}/targets.tsv.gz\n" in text
    assert f"SITES={inputs['giraffe']}/sites.vcf.gz\n" in open(tmp_path / "call_giraffe_concat.sh").read()

def test_call_filter_derives_output(inputs, tmp_path):
    vcf = os.path.join(os.path.dirname(inputs["genome"]), "calls.vcf.gz")
    open(vcf, "w").close()
    run_psst(["call", "filter", "-i", vcf], tmp_path)
    assert f"OUTVCF={vcf[:-7]}.filtered.vcf.gz\n" in open(tmp_path / "call_filter.sh").read()
    open(vcf[:-7] + ".filtered.vcf.gz", "w").close()
    result = run_psst(["call", "filter", "-i", vcf, "--name", "again", "--script", "again.sh"], tmp_path, check=False)
    assert "already exists" in result.stderr

def test_assembly_phases_by_default(tmp_path):
    run_psst(["assembly", "scaffolding", "--ploidy", "3"], tmp_path)
    text = open(tmp_path / "scaffolding.sh").read()
    assert "CONTIGS=( @@contigFiles@@ )" in text
    assert "PHASEDIR=''\n" in text # empty phases the contigs
    assert "PLOIDY=3\n" in text

def test_pangenome_names_genomes(inputs, tmp_path):
    g = inputs["genomes"]
    result = run_psst(["pangenome", "create", "-i", f"{g}/A.hap1.fa", f"{g}/A.hap2.fa", f"{g}/v1.2.fa", f"{g}/B.fa",
                       "--mem", "100gb"], tmp_path)
    assert f"#   reference  {g}/A.hap1.fa" in result.stdout # the naming is shown
    text = open(tmp_path / "pangenome.sh").read()
    assert "NAMES=( reference A.0 v1.2.0 B.0 )\n" in text
    assert f"GENOMES=( {g}/A.hap1.fa {g}/A.hap2.fa {g}/v1.2.fa {g}/B.fa )\n" in text
    assert "REFERENCE=reference\n" in text and "MAXMEMORY=100G\n" in text
    run_psst(["pangenome", "create", "--seqfile", inputs["seqfile"], "--refname", "ref", "--script", "s.sh"], tmp_path)
    text = open(tmp_path / "s.sh").read()
    assert "NAMES=( A.1 ref B.0 )\n" in text and "REFERENCE=ref\n" in text

def test_braker3_rnaseq_inputs(inputs, tmp_path):
    run_psst(["assembly", "braker3", "-g", inputs["genome"], "--sra", inputs["sra"]], tmp_path)
    text = open(tmp_path / "braker3.sh").read()
    assert f"SRAFILES=( {inputs['sra']} )\n" in text and "READSDIR=''\n" in text # empty disables local reads
    assert f"PREFIX={os.path.basename(inputs['genome']).split('.')[0]}\n" in text
    run_psst(["assembly", "braker3", "-d", inputs["reads"], "-p", "sp", "--script", "s.sh"], tmp_path)
    text = open(tmp_path / "s.sh").read()
    assert "SRAFILES=(  )\n" in text and f"READSDIR={inputs['reads']}\n" in text and "PREFIX=sp\n" in text

def test_call_short_hic_sets_orphans(tmp_path):
    run_psst(["call", "short", "--hic"], tmp_path)
    assert "ORPHANS=true" in open(tmp_path / "call_short.sh").read()

def test_map_short_hic_sets_flag(tmp_path):
    run_psst(["map", "short", "--hic"], tmp_path)
    assert "HIC=true" in open(tmp_path / "map_short.sh").read()

def test_qc_library_trim_sizes_job(inputs, tmp_path):
    result = run_psst(["qc", "library", "trim", "-d", inputs["reads"], "--mem", "2gb"], tmp_path)
    assert "Found 2 paired sample(s) to trim" in result.stdout
    text = open(tmp_path / "trim_reads.sh").read()
    assert "#PBS -J 1-2\n" in text
    assert f"READSDIR={inputs['reads']}\n" in text and "XMX=1536m" in text and "CONDAENV=readqc\n" in text
    run_psst(["qc", "library", "trim", "-d", inputs["unpaired"], "--singleEnd", "--conda", "bbtools",
              "--script", "s.sh"], tmp_path) # one sample needs no array
    text = open(tmp_path / "s.sh").read()
    assert "#PBS -J" not in text and "PAIRED=false #" in text and "CONDAENV=bbtools\n" in text

def test_qc_library_fastqc_sizes_job(inputs, tmp_path):
    result = run_psst(["qc", "library", "fastqc", "-d", inputs["reads"]], tmp_path)
    assert "Found 2 paired sample(s) to check" in result.stdout
    assert "#PBS -J 1-2\n" in open(tmp_path / "fastqc.sh").read()
    text = open(tmp_path / "fastqc_tabulate.sh").read()
    assert "#PBS -J" not in text and "TABLE=fastqc/fastqc_summary.xlsx\n" in text
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "fastqc_summary.xlsx").write_text("")
    result = run_psst(["qc", "library", "fastqc", "--outdir", "out", "--name", "again"], tmp_path, check=False)
    assert "already exists" in result.stderr # the derived table is checked too

def test_qc_library_kraken2_sizes_job(inputs, tmp_path):
    result = run_psst(["qc", "library", "kraken2", "-d", inputs["reads"]], tmp_path)
    assert "Found 2 paired sample(s) to classify" in result.stdout
    assert "#PBS -J" not in open(tmp_path / "kraken2.sh").read() # samples run serially
    assert "PREFIX=kraken_summary\n" in open(tmp_path / "kraken2_tabulate.sh").read()
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "x.reformat.tsv").write_text("")
    result = run_psst(["qc", "library", "kraken2", "--outdir", "out", "-p", "x", "--name", "again"], tmp_path, check=False)
    assert "already exists" in result.stderr

def test_qc_library_smudgeplot_sizes_job(inputs, tmp_path):
    result = run_psst(["qc", "library", "smudgeplot", "-d", inputs["reads"], "-g", "1.5M", "--smudgeplot-mem", "10G"], tmp_path)
    assert "Found 2 paired sample(s) to analyse" in result.stdout
    text = open(tmp_path / "smudgeplot.sh").read()
    assert "#PBS -J 1-2\n" in text and "#PBS -l mem=10G\n" in text
    assert "ERRORTHRESHOLD=''\n" in text and "GENOMESIZE=1500000\n" in text and "FASTKMEM=7 #" in text
    assert "TABLE=smudgeplot/ploidy_numbers.tsv\n" in open(tmp_path / "smudgeplot_tabulate.sh").read()
    run_psst(["qc", "library", "smudgeplot", "--L", "12", "--keep-tables", "--name", "fixed"], tmp_path)
    text = open(tmp_path / "fixed.sh").read()
    assert "ERRORTHRESHOLD=12\n" in text and "GENOMESIZE=''\n" in text and "KEEPTABLE=true #" in text
    run_psst(["qc", "library", "smudgeplot", "--name", "unsized"], tmp_path)
    assert "GENOMESIZE=@@genomeSize@@\n" in open(tmp_path / "unsized.sh").read()
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "ploidy_numbers.tsv").write_text("")
    result = run_psst(["qc", "library", "smudgeplot", "--outdir", "out", "--name", "again"], tmp_path, check=False)
    assert "already exists" in result.stderr

def test_sra_download_sizes_job(inputs, tmp_path):
    result = run_psst(["sra", "download", "-i", "ERR3", "DRR4", "-f", inputs["sra"]], tmp_path)
    assert "Found 4 run(s) to download" in result.stdout
    text = open(tmp_path / "sra_download.sh").read()
    assert "#PBS -J 1-4\n" in text and "ACCESSIONS=( ERR3 DRR4 SRR1 SRR22 )\n" in text
    run_psst(["sra", "download", "-i", "SRR5", "--script", "one.sh"], tmp_path) # one accession needs no array
    text = open(tmp_path / "one.sh").read()
    assert "#PBS -J" not in text and "ACCESSIONS=( SRR5 )\n" in text
    run_psst(["sra", "download", "--script", "none.sh"], tmp_path)
    text = open(tmp_path / "none.sh").read()
    assert "#PBS -J 1-@@numSamples@@\n" in text and "ACCESSIONS=( @@accessions@@ )\n" in text

def test_qsub_chains_qc_kraken2_jobs(inputs, tmp_path, fake_qsub):
    env, logFile = fake_qsub
    run_psst(["qc", "library", "kraken2", "-d", inputs["reads"], "--qsub", "--afterok", "99[].pbs"], tmp_path, env=env)
    calls = open(logFile).read().splitlines()
    assert calls == [f"{tmp_path}/kraken2.sh", f"-W depend=afterok:101[].pbs {tmp_path}/kraken2_tabulate.sh"] # the fake qsub's IDs
    assert "#PBS -W depend=afterok:99[].pbs" in open(tmp_path / "kraken2.sh").read()
    assert "depend" not in open(tmp_path / "kraken2_tabulate.sh").read()

def test_qsub_chains_qc_fastqc_jobs(inputs, tmp_path, fake_qsub):
    env, logFile = fake_qsub
    run_psst(["qc", "library", "fastqc", "-d", inputs["reads"], "--qsub"], tmp_path, env=env)
    calls = open(logFile).read().splitlines()
    assert calls == [f"{tmp_path}/fastqc.sh", f"-W depend=afterok:101[].pbs {tmp_path}/fastqc_tabulate.sh"]

def test_map_index_giraffe_derives_index(inputs, tmp_path):
    run_psst(["map", "index", "giraffe", "-g", inputs["gbz"]], tmp_path)
    assert f"INDEX={inputs['gbz'][:-4]}_giraffe_index\n" in open(tmp_path / "giraffe_index.sh").read()

def test_qsub_chains_call_jobs(inputs, tmp_path, fake_qsub):
    env, logFile = fake_qsub
    result = run_psst(["call", "short", "-r", inputs["genome"], "-b", inputs["bams"], "--qsub",
                       "--afterok", "99[].pbs"], tmp_path, env=env)
    calls = open(logFile).read().splitlines()
    assert len(calls) == 2
    assert calls[0].endswith("call_short.sh")
    assert calls[1] == f"-W depend=afterok:101[].pbs {tmp_path}/call_short_concat.sh"
    assert "#PBS -W depend=afterok:99[].pbs" in open(tmp_path / "call_short.sh").read()
    assert "depend" not in open(tmp_path / "call_short_concat.sh").read()

def test_qsub_single_job(inputs, tmp_path, fake_qsub):
    env, logFile = fake_qsub
    run_psst(["map", "short", "-r", inputs["genome"], "-d", inputs["reads"], "--qsub"], tmp_path, env=env,
             check=False) # the genome has no bwa index
    assert not os.path.exists(logFile)
    run_psst(["map", "giraffe", "-i", inputs["giraffe"], "-d", inputs["reads"], "--qsub"], tmp_path, env=env)
    assert open(logFile).read() == f"{tmp_path}/map_giraffe.sh\n"
    assert "#PBS -J 1-2" in open(tmp_path / "map_giraffe.sh").read()
