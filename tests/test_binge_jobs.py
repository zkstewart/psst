# Tests of how "binge cluster" finds and pairs its input files, and of its job script's own
# logic (i.e., BINge's arguments, and resuming a directory only with the same inputs), run
# against a stub BINge (see stubs/binge).

import gzip, os, sys

import pytest

from conftest import STUBS_DIR, run_psst, run_job

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.binge import find_genomes, find_transcripts, strip_suffix

FASTA = [".fa", ".fasta", ".fas"]
ANNOT = [".gff", ".gff3"]
TRIO = [".mrna", ".cds", ".aa"]
GFF3_TEXT = "chr1\t.\tgene\t1\t9\t.\t+\t.\tID=g\n"

def write(directory, *names, text=None):
    '''
    Writes small files whose contents suit their names, returning the directory's location.
    '''
    directory.mkdir(exist_ok=True)
    for name in names:
        content = text or (GFF3_TEXT if ".gff" in name else ">s\nMELP\n" if ".aa" in name else ">s\nACGT\n")
        opener = gzip.open if name.endswith(".gz") else open
        with opener(directory / name, "wt") as fileOut:
            fileOut.write(content)
    return str(directory)

def short(groups):
    return [ tuple([ os.path.basename(f) if f != None else None for f in group ]) for group in groups ]

def genomes(values, flag="-i", exclude=[]):
    found, warnings = find_genomes(values, flag, flag == "--ig", FASTA, ANNOT, exclude)
    return short(found), warnings

def transcripts(values, exclude=[]):
    found, warnings = find_transcripts(values, "--ix", FASTA, ANNOT, TRIO, exclude)
    return short(found), warnings

@pytest.mark.parametrize("name,expected", [
    ("a/Busk.hap1.gff3", "Busk.hap1"), ("Busk.gff", "Busk"), ("Busk.gff3.gz", "Busk"), ("Busk.fa", None), (".gff3", None)])
def test_strip_suffix(name, expected):
    assert strip_suffix(name, ANNOT) == expected

def test_directory_pairs_by_prefix(tmp_path):
    d = write(tmp_path / "g", "A.fasta", "A.gff3", "B.fa", "B.gff.gz", "C.fas", "A.fasta.fai", "notes.txt", ".hidden.fa")
    assert genomes([d]) == ([("A.gff3", "A.fasta"), ("B.gff.gz", "B.fa"), (None, "C.fas")], [])
    found, warnings = genomes([d], "--ig") # needs annotations
    assert found == [("A.gff3", "A.fasta"), ("B.gff.gz", "B.fa")]
    assert len(warnings) == 1 and "without an annotation" in warnings[0] and "C.fas" in warnings[0]

def test_unpaired_annotation_warns(tmp_path):
    d = write(tmp_path / "g", "A.fasta", "A.braker.gff3")
    found, warnings = genomes([d])
    assert found == [(None, "A.fasta")]
    assert len(warnings) == 1 and "without a FASTA of the same prefix" in warnings[0]
    assert "A.braker.gff3 (FASTA(s) without an annotation: A.fasta)" in warnings[0]

def test_mixed_inputs(tmp_path):
    d = write(tmp_path / "g", "A.fasta", "A.braker.gff3", "B.fa", "B.gff3")
    other = write(tmp_path / "other", "X.fa", "Y.gff3")
    # Files given individually are not found again in their directory, nor warned about
    assert genomes([f"{d}/A.braker.gff3,{d}/A.fasta", f"{other}/X.fa", d]) == (
        [("A.braker.gff3", "A.fasta"), (None, "X.fa"), ("B.gff3", "B.fa")], [])
    # An annotation finds the FASTA beside it, and a FASTA finds its annotation only for --ig
    assert genomes([f"{d}/B.gff3"]) == ([("B.gff3", "B.fa")], [])
    assert genomes([f"{d}/B.fa"], "--ig") == ([("B.gff3", "B.fa")], [])
    found, warnings = genomes([f"{d}/B.fa"])
    assert found == [(None, "B.fa")] and "without its annotation (B.gff3)" in warnings[0]

def test_separate_directories(tmp_path):
    f = write(tmp_path / "f", "A.fa", "B.fa")
    a = write(tmp_path / "a", "A.gff3", "B.gff3")
    assert genomes([f"{a},{f}"], "--ig") == ([("A.gff3", "A.fa"), ("B.gff3", "B.fa")], [])

def test_exclude_and_ambiguous_files(tmp_path):
    d = write(tmp_path / "g", "A.fasta", "A.fasta.gz", "A.masked.fasta", "B.fa")
    assert genomes([d], exclude=["*.masked.fasta"])[0] == [(None, "A.fasta"), (None, "B.fa")] # uncompressed is preferred
    write(tmp_path / "g", "B.fasta")
    with pytest.raises(ValueError, match="multiple files for 'B' \\(B.fa, B.fasta\\)"):
        genomes([d])
    assert (None, "B.fa") in genomes([d], exclude=["B.fasta"])[0]

def test_genome_errors(tmp_path):
    d = write(tmp_path / "g", "A.fasta", "B.gff3")
    with pytest.raises(FileNotFoundError, match="has no FASTA of the same prefix"):
        genomes([f"{d}/B.gff3"])
    with pytest.raises(FileNotFoundError, match="has no annotation of the same prefix"):
        genomes([f"{d}/A.fasta"], "--ig")
    with pytest.raises(FileNotFoundError, match="No FASTA and annotation files of the same prefix"):
        genomes([d], "--ig")
    with pytest.raises(FileNotFoundError, match="No FASTA files were found"):
        genomes([write(tmp_path / "empty")])

def test_transcript_directory(tmp_path):
    d = write(tmp_path / "x", "S.mrna", "S.cds", "S.aa", "T.mrna.fasta", "T.cds.fasta", "T.aa.fasta", "tx.fa")
    assert transcripts([d]) == ([("S.mrna", "S.cds", "S.aa"), ("T.mrna.fasta", "T.cds.fasta", "T.aa.fasta"), ("tx.fa",)], [])
    assert transcripts([f"{d}/tx.fa", f"{d}/S.mrna,{d}/S.cds,{d}/S.aa"]) == ([("tx.fa",), ("S.mrna", "S.cds", "S.aa")], [])

def test_transcript_directory_warnings(tmp_path):
    d = write(tmp_path / "x", "S.mrna", "S.cds", "P.aa", "S.fasta", "G.fa", "G.gff3", "tx.fa")
    write(tmp_path / "x", "pep.fa", text=">s\nMELP\n")
    found, warnings = transcripts([d])
    assert found == [("S.cds",), ("tx.fa",)] # the CDS is preferred over the mRNA without a protein
    text = "\n".join(warnings)
    assert "has only P.aa for 'P'" in text and "it will not be used" in text
    assert "only S.cds will be used" in text
    assert "S.fasta alongside S.cds" in text or "S.fasta alongside S.mrna" in text
    assert "G.fa alongside G.gff3" in text and "give annotated genomes to --ig" in text
    assert "pep.fa, which has protein sequences" in text
    assert len(warnings) == 5

@pytest.fixture
def setup(tmp_path):
    '''
    Returns:
        (workDir, inputs, env, logFile) -- the directory to run jobs in, the directory of
            input files, a dict of environment variables for run_job(), and the file the
            stub records its calls in.
    '''
    inputs = write(tmp_path / "in puts", "A.fa", "A.gff3", "B.fa", "C.fa", "C.gff3", "tx.fas") # a path to quote
    workDir = tmp_path / "work"
    workDir.mkdir()
    env = dict(os.environ)
    env["PATH"] = f"{os.path.join(STUBS_DIR, 'binge')}{os.pathsep}{env['PATH']}"
    env["STUB_DIR"] = str(tmp_path)
    return str(workDir), inputs, env, str(tmp_path / "binge.log")

def generate(setup, args=[], script="binge_cluster.sh"):
    workDir, d = setup[:2]
    run_psst(["binge", "cluster", "-i", f"{d}/A.gff3", f"{d}/B.fa", "--binge", os.path.join(STUBS_DIR, "binge"),
              "--script", script, *args], workDir)
    return os.path.join(workDir, script)

def calls(setup):
    return [ line.split("|") for line in open(setup[3]).read().splitlines() ]

def test_job_runs_binge(setup):
    workDir, d, env, _ = setup
    run_job(generate(setup, ["--ig", f"{d}/C.gff3", "--ix", f"{d}/tx.fas", "--mmseqs", make_mmseqs(workDir)]), workDir, env=env)
    init, cluster = calls(setup)
    assert init == ["initialise", "-d", "binge_results", "-i", f"{d}/A.gff3,{d}/A.fa", f"{d}/B.fa",
                    "--ig", f"{d}/C.gff3,{d}/C.fa", "--ix", f"{d}/tx.fas", "--translation", "1", "--threads", "12"]
    assert cluster == ["cluster", "-d", "binge_results", "--threads", "12", "--mmseqsDir", f"{workDir}/mm",
                       "--clusterer", "mmseqs-cascade", "--identity", "0.98", "--clusterVoteThreshold", "0.66", "--debug"]

def make_mmseqs(workDir):
    os.makedirs(os.path.join(workDir, "mm"))
    open(os.path.join(workDir, "mm", "mmseqs"), "w").close()
    return os.path.join(workDir, "mm")

def test_job_options(setup, tmp_path):
    workDir, d, env, _ = setup
    gmap = write(tmp_path / "gmap", "gmap_build")
    run_job(generate(setup, ["--gmap", gmap, "--microbial", "--translation", "11", "--identity", "0.9", "--vote", "0.5",
                             "--clusterer", "mmseqs-linclust", "--outdir", "out", "--cpus", "4", "--conda", "binge"]), workDir, env=env)
    init, cluster = calls(setup)
    assert "--ig" not in init and "--ix" not in init
    assert "--microbial" in init and init[init.index("--translation")+1] == "11"
    for call in (init, cluster):
        assert call[call.index("--gmapDir")+1] == gmap and call[call.index("--threads")+1] == "4" and call[2] == "out"
    for flag, value in [("--identity", "0.9"), ("--clusterVoteThreshold", "0.5"), ("--clusterer", "mmseqs-linclust")]:
        assert cluster[cluster.index(flag)+1] == value

def test_job_resumes_only_with_same_inputs(setup):
    workDir, d, env, _ = setup
    script = generate(setup)
    result = run_job(script, workDir, env=dict(env, STUB_FAIL="initialise"), check=False)
    assert result.returncode != 0 and len(calls(setup)) == 1 # clustering is not attempted
    run_job(script, workDir, env=env)
    run_job(generate(setup, ["--identity", "0.95"], "again.sh"), workDir, env=env) # clusters again
    assert len(calls(setup)) == 5
    result = run_job(generate(setup, ["--ix", f"{d}/tx.fas"], "changed.sh"), workDir, env=env, check=False)
    assert result.returncode != 0 and "differs from the inputs of this job" in result.stdout
    assert len(calls(setup)) == 5
