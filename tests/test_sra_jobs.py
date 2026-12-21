# Tests of the "sra download" job script's own logic (i.e., choosing each subjob's
# accession, naming paired and single-end reads, skipping finished downloads and never
# leaving partial output under a final name), run against stubs of the SRA Toolkit's
# prefetch and fasterq-dump, and of pigz (see stubs/sratools).

import gzip, os

import pytest

from conftest import STUBS_DIR, run_psst, run_job, run_array_job

SRATOOLS = os.path.join(STUBS_DIR, "sratools")

@pytest.fixture
def setup(tmp_path):
    '''
    Returns:
        (workDir, env, stubDir) -- a work directory, a dict of environment variables for
            run_job() with pigz hidden from PATH, and the directory the stubs record their
            calls in.
    '''
    workDir = tmp_path / "work"
    workDir.mkdir()
    stubDir = tmp_path / "stub_records"
    stubDir.mkdir()
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join(d for d in env["PATH"].split(os.pathsep) if not os.path.exists(os.path.join(d, "pigz")))
    env["STUB_DIR"] = str(stubDir)
    return str(workDir), env, str(stubDir)

def generate(setup, args):
    run_psst(["sra", "download", "--sratools", SRATOOLS, *args], setup[0])
    return os.path.join(setup[0], "sra_download.sh")

def stub_calls(stubDir, tool):
    logFile = os.path.join(stubDir, f"{tool}.log")
    return [ line.split("|") for line in open(logFile).read().splitlines() ] if os.path.exists(logFile) else []

def read_gz(fileName):
    with gzip.open(fileName, "rt") as fileIn:
        return fileIn.read()

def test_download_paired(setup):
    workDir, env, stubDir = setup
    script = generate(setup, ["-i", "SRR1", "ERR22", "--cpus", "3"])
    run_array_job(script, workDir, env=env)
    outDir = os.path.join(workDir, "sra_reads")
    assert sorted(os.listdir(outDir)) == ["ERR22_1.fq.gz", "ERR22_2.fq.gz", "SRR1_1.fq.gz", "SRR1_2.fq.gz"]
    assert read_gz(os.path.join(outDir, "ERR22_2.fq.gz")) == "@ERR22_2\nACGT\n+\nIIII\n"
    assert stub_calls(stubDir, "prefetch") == [
        ["--max-size", "u", "--output-directory", "sra_reads/SRR1.incomplete", "SRR1"],
        ["--max-size", "u", "--output-directory", "sra_reads/ERR22.incomplete", "ERR22"]]
    assert stub_calls(stubDir, "fasterq-dump")[0] == [
        "--split-files", "--threads", "3", "--temp", "sra_reads/SRR1.incomplete/tmp",
        "--outdir", "sra_reads/SRR1.incomplete", "sra_reads/SRR1.incomplete/SRR1"]

def test_download_single_end_with_pigz(setup, tmp_path):
    workDir, env, stubDir = setup
    (tmp_path / "accessions.txt").write_text("DRR3\n")
    script = generate(setup, ["-f", str(tmp_path / "accessions.txt"), "--outdir", "reads"])
    env = dict(env, STUB_SINGLE="1", PATH=f"{os.path.join(SRATOOLS, 'pigz')}{os.pathsep}{env['PATH']}")
    run_job(script, workDir, env=env)
    assert os.listdir(os.path.join(workDir, "reads")) == ["DRR3.fq.gz"] # the run and temporary files are gone
    assert read_gz(os.path.join(workDir, "reads", "DRR3.fq.gz")) == "@DRR3\nACGT\n+\nIIII\n"
    assert stub_calls(stubDir, "pigz") == [["-p", "4", "reads/DRR3.incomplete/DRR3.fastq"]]

def test_download_skips_downloaded_accessions(setup):
    workDir, env, stubDir = setup
    script = generate(setup, ["-i", "SRR1", "SRR2"])
    os.makedirs(os.path.join(workDir, "sra_reads"))
    open(os.path.join(workDir, "sra_reads", "SRR1_1.fq.gz"), "w").close()
    result = run_job(script, workDir, index=1, env=env)
    assert "SRR1 has already been downloaded" in result.stdout
    assert stub_calls(stubDir, "prefetch") == []

def test_download_failure_leaves_no_final_output(setup):
    workDir, env, stubDir = setup
    script = generate(setup, ["-i", "SRR1"])
    result = run_job(script, workDir, env=dict(env, STUB_FAIL="1"), check=False)
    assert result.returncode != 0
    assert os.listdir(os.path.join(workDir, "sra_reads")) == ["SRR1.incomplete"]
    run_job(script, workDir, env=env) # a rerun replaces the incomplete output
    assert sorted(os.listdir(os.path.join(workDir, "sra_reads"))) == ["SRR1_1.fq.gz", "SRR1_2.fq.gz"]

def test_download_index_beyond_accessions(setup):
    workDir, env, _ = setup
    script = generate(setup, ["-i", "SRR1", "SRR2"])
    result = run_job(script, workDir, index=3, env=env, check=False)
    assert result.returncode != 0 and "exceeds the 2 accessions given" in result.stdout
