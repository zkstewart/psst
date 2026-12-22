# Integration test which runs the "binge cluster" job script with BINge, GMAP and MMseqs2 on
# simulated genomes of related species, and checks that each gene's orthologs, and those of
# genes missing from the reference genomes, are clustered together. Run with
# 'pytest -m integration'; BINge is found at $PSST_TEST_BINGE, or else beside the psst
# repository.

import csv, gzip, os, random, shutil

import pytest

import sim
from conftest import TESTS_DIR, run_psst, run_job, require_tools, tool_dir

pytestmark = pytest.mark.integration

BINGE = os.environ.get("PSST_TEST_BINGE", os.path.join(os.path.dirname(os.path.dirname(TESTS_DIR)), "BINge"))
CODONS = [ a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA") ]

def make_gene(rng):
    '''
    Returns:
        parts -- a list of a gene's 3 exon and 2 intron sequences, in order, whose exons
                 join into an open reading frame.
    '''
    exons = [ "".join(rng.choices(CODONS, k=100)) for _ in range(3) ]
    exons[0], exons[2] = "ATG" + exons[0], exons[2] + "TAA"
    introns = [ "GTAAGT" + "".join(rng.choices("ACGT", k=200)) + "TTTTTTTCAG" for _ in range(2) ]
    return [ exons[0], introns[0], exons[1], introns[1], exons[2] ]

def diverge(rng, parts):
    '''
    Returns:
        diverged -- a gene like parts, but with synonymous C/T changes at the ends of ~20% of
                    codons which allow them (all codons ending in C or T do).
    '''
    diverged = list(parts)
    for e in (0, 2, 4):
        codons = [ parts[e][i:i+3] for i in range(0, len(parts[e]), 3) ]
        diverged[e] = "".join([ c[:2] + {"C": "T", "T": "C"}[c[2]] if c[2] in "CT" and rng.random() < 0.2 else c
                                for c in codons ])
    return diverged

def write_species(rng, prefix, genes, gz=False):
    '''
    Writes a species' genome as <prefix>.fasta and its annotation as <prefix>.gff3, with
    alternate genes on the reverse strand.
    '''
    name = os.path.basename(prefix)
    genome, gff3 = [], []
    position = 0
    for i, (geneID, parts) in enumerate(genes.items()):
        spacer = "".join(rng.choices("ACGT", k=2000))
        seq = "".join(parts)
        start = position + len(spacer)
        intervals, offset = [], 0
        for p, part in enumerate(parts):
            if p % 2 == 0:
                intervals.append((offset, offset + len(part)))
            offset += len(part)
        strand = "+" if i % 2 == 0 else "-"
        if strand == "-":
            seq = sim.revcomp(seq)
            intervals = [ (len(seq) - e, len(seq) - s) for s, e in intervals ][::-1]
        row = lambda ftype, s, e, phase, attributes: gff3.append(
            f"chr1\tsim\t{ftype}\t{start+s+1}\t{start+e}\t.\t{strand}\t{phase}\t{attributes}\n")
        row("gene", 0, len(seq), ".", f"ID={name}_{geneID}")
        row("mRNA", 0, len(seq), ".", f"ID={name}_{geneID}.t1;Parent={name}_{geneID}")
        for x, (s, e) in enumerate(intervals): # exon lengths are multiples of 3, so all phases are 0
            row("exon", s, e, ".", f"ID={name}_{geneID}.t1.exon{x};Parent={name}_{geneID}.t1")
            row("CDS", s, e, "0", f"ID={name}_{geneID}.t1.cds{x};Parent={name}_{geneID}.t1")
        genome += [spacer, seq]
        position = start + len(seq)
    genome.append("".join(rng.choices("ACGT", k=2000)))
    sim.write_fasta(f"{prefix}.fasta", { "chr1": "".join(genome) })
    with (gzip.open(f"{prefix}.gff3.gz", "wt") if gz else open(f"{prefix}.gff3", "w")) as fileOut:
        fileOut.writelines(gff3)

def test_binge_cluster(tmp_path):
    require_tools("gmap", "gmap_build", "mmseqs")
    if not os.path.isfile(os.path.join(BINGE, "BINge.py")):
        pytest.skip(f"requires BINge at {BINGE} (or set $PSST_TEST_BINGE)")
    rng = random.Random(9)
    ancestor = { f"g{i}": make_gene(rng) for i in range(8) }
    novel = { f"n{i}": make_gene(rng) for i in range(2) } # not in the reference genomes
    species = { s: { g: diverge(rng, parts) for g, parts in (ancestor | novel).items() } for s in ["A", "B", "C", "D"] }
    withoutNovel = lambda s: { g: parts for g, parts in species[s].items() if g in ancestor }
    for name in ["references", "others", "transcripts", "work"]:
        (tmp_path / name).mkdir()
    write_species(rng, str(tmp_path / "references" / "A"), withoutNovel("A"), gz=True)
    write_species(rng, str(tmp_path / "references" / "B"), withoutNovel("B"))
    os.remove(tmp_path / "references" / "B.gff3") # B is a reference without an annotation
    write_species(rng, str(tmp_path / "others" / "C"), species["C"])
    sim.write_fasta(tmp_path / "transcripts" / "D.fasta",
                    { f"D_{g}.t1": "".join(parts[::2]) for g, parts in species["D"].items() })

    workDir = tmp_path / "work"
    # The species' genes are ~95% identical, so unaligned orthologs need a lower --identity than the default
    run_psst(["binge", "cluster", "-i", str(tmp_path / "references"), "--ig", str(tmp_path / "others"),
              "--ix", str(tmp_path / "transcripts"), "--binge", BINGE, "--gmap", tool_dir("gmap_build"),
              "--mmseqs", tool_dir("mmseqs"), "--cpus", "4", "--identity", "0.92"], workDir)
    try:
        run_job(str(workDir / "binge_cluster.sh"), str(workDir))
        with open(workDir / "binge_results" / "analysis" / "most_recent" / "BINge_clustering_result.tsv") as fileIn:
            rows = list(csv.DictReader([ line for line in fileIn if not line.startswith("#") ], delimiter="\t"))
    finally:
        shutil.rmtree(workDir / "binge_results" / "analysis", ignore_errors=True) # MMseqs2's index is ~8 GB
    clusters = {}
    for row in rows:
        clusters.setdefault((row["cluster_type"], row["cluster_num"]), set()).add(row["sequence_id"].split(":")[-1].split("|")[-1])
    found = { frozenset(ids): clusterType for (clusterType, _), ids in clusters.items() }
    expected = { frozenset([ f"{s}_{g}.t1" for s in "ACD" ]): "binned" for g in ancestor }
    expected.update({ frozenset([ f"{s}_{g}.t1" for s in "CD" ]): "unbinned" for g in novel })
    assert found == expected
