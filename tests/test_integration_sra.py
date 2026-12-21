# Integration test of "sra download", which downloads two small public runs from the SRA
# (a paired and a single-end run) and checks their reads against the runs' published spot
# counts. Requires the SRA Toolkit at $PSST_TEST_SRATOOLS (the directory containing
# bin/prefetch), or else with prefetch on PATH, and access to NCBI.

import gzip, os, shutil, socket

import pytest

from conftest import run_psst, run_array_job

pytestmark = pytest.mark.integration

# Accessions to the number of spots (reads, or read pairs) and their read files
RUNS = {
    "SRR1553607": (203445, ["SRR1553607_1.fq.gz", "SRR1553607_2.fq.gz"]), # paired 101-bp reads, 25 MB
    "SRR41676929": (30, ["SRR41676929.fq.gz"]) # single-end reads, 64 kB
}

def sratools_dir():
    if "PSST_TEST_SRATOOLS" in os.environ:
        return os.environ["PSST_TEST_SRATOOLS"]
    prefetch = shutil.which("prefetch")
    return os.path.dirname(os.path.dirname(os.path.realpath(prefetch))) if prefetch != None else None

@pytest.fixture(scope="module")
def downloaded(tmp_path_factory):
    '''
    Downloads the runs with "sra download".

    Returns:
        base -- the work directory.
    '''
    sratoolsDir = sratools_dir()
    if sratoolsDir == None or not os.path.isfile(os.path.join(sratoolsDir, "bin", "prefetch")):
        pytest.skip("requires the SRA Toolkit at $PSST_TEST_SRATOOLS, or prefetch on PATH")
    try:
        socket.create_connection(("www.ncbi.nlm.nih.gov", 443), timeout=10).close()
    except OSError:
        pytest.skip("requires access to NCBI")
    base = tmp_path_factory.mktemp("sra")
    run_psst(["sra", "download", "-i", *RUNS, "--sratools", sratoolsDir, "--cpus", "2"], base)
    run_array_job(str(base / "sra_download.sh"), str(base))
    return base

def test_sra_download(downloaded):
    outDir = downloaded / "sra_reads"
    assert sorted(os.listdir(outDir)) == sorted(f for _, files in RUNS.values() for f in files)
    for accession, (spots, files) in RUNS.items():
        for fileName in files:
            with gzip.open(outDir / fileName, "rt") as fileIn:
                lines = fileIn.read().splitlines()
            assert len(lines) == 4 * spots
            assert lines[0].startswith(f"@{accession}.1 ") and lines[2].startswith("+")
