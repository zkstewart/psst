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


import fnmatch, gzip, os

from .pbs import finalise_job

# Letters which occur in protein sequences but are not IUPAC nucleotide codes
PROTEIN_ONLY_LETTERS = set("EFILPQZJO*")

def read_first_sequence(fileName, numLines=50):
    '''
    Parameters:
        fileName -- a string of a (optionally gzipped) FASTA or GFF3 file location.
        numLines -- OPTIONAL; an int of the maximum number of lines to read; default == 50.
    Returns:
        isFasta -- a boolean indicating whether the file begins with '>'.
        sequence -- a string of the first lines of the first sequence in upper case, or an
                    empty string if the file is not FASTA.
    '''
    opener = gzip.open if fileName.endswith(".gz") else open
    with opener(fileName, "rt", errors="replace") as fileIn:
        if not fileIn.readline().startswith(">"):
            return False, ""
        sequence = []
        for _, line in zip(range(numLines), fileIn):
            if line.startswith(">"):
                break
            sequence.append(line.strip().upper())
    return True, "".join(sequence)

def is_fasta(fileName):
    return read_first_sequence(fileName)[0]

def is_protein(fileName):
    '''
    Returns:
        isProtein -- a boolean indicating whether the first sequence of a FASTA file has
                     letters which only occur in proteins.
    '''
    return not PROTEIN_ONLY_LETTERS.isdisjoint(read_first_sequence(fileName)[1])

def strip_suffix(fileName, suffixes):
    '''
    Parameters:
        fileName -- a string of a file name.
        suffixes -- a list of suffix strings, each also matched when followed by '.gz'.
    Returns:
        prefix -- a string of the file name without the longest suffix it ends with, or
                  None if it ends with none of them (or is nothing but a suffix).
    '''
    name = os.path.basename(fileName)
    for suffix in sorted([ s + gz for s in suffixes for gz in ("", ".gz") ], key=len, reverse=True):
        if name.endswith(suffix):
            return name[:-len(suffix)] or None
    return None

def scan_directory(directory, suffixes, flag, exclude=[], named=[]):
    '''
    Locates the files directly within a directory which end with any suffix.

    Parameters:
        directory -- a string of the directory location.
        suffixes -- a list of suffix strings (see strip_suffix()).
        flag -- a string of the argument flag for error messages.
        exclude -- OPTIONAL; a list of glob patterns of file names to ignore.
        named -- OPTIONAL; a collection of real paths to ignore, being files the user gave
                 individually.
    Returns:
        files -- a dict of file prefixes to absolute file locations, sorted by prefix; a
                 gzipped file is ignored if it is also present uncompressed.
    '''
    found = {}
    for name in sorted(os.listdir(directory)):
        location = os.path.join(os.path.abspath(directory), name)
        prefix = strip_suffix(name, suffixes)
        if prefix == None or name.startswith(".") or not os.path.isfile(location):
            continue
        if os.path.realpath(location) in named or any([ fnmatch.fnmatchcase(name, e) for e in exclude ]):
            continue
        found.setdefault(prefix, []).append(location)
    files = {}
    for prefix, locations in sorted(found.items()):
        locations = [ f for f in locations if not (f.endswith(".gz") and f[:-3] in locations) ]
        if len(locations) > 1:
            names = ", ".join([ os.path.basename(f) for f in locations ])
            raise ValueError(f"{flag} directory {directory} has multiple files for '{prefix}' ({names}); " +
                             "ignore those not wanted with --exclude")
        files[prefix] = locations[0]
    return files

def split_value(value, flag, counts, layout):
    '''
    Splits a comma-separated value of files as BINge does, checking that they exist.

    Parameters:
        value -- a string of one or more comma-separated file locations.
        flag -- a string of the argument flag for error messages.
        counts -- a list of ints of how many files can be given.
        layout -- a string describing how files should be given, for error messages.
    Returns:
        files -- a list of absolute file locations.
    '''
    files = value.split(",")
    if len(files) not in counts:
        raise ValueError(f"{flag} '{value}' must be a directory or {layout}")
    for file in files:
        if not os.path.isfile(file):
            raise FileNotFoundError(f"{flag} file '{file}' does not exist!")
    return [ os.path.abspath(f) for f in files ]

def named_files(values):
    '''
    Returns:
        named -- a set of the real paths of files given individually among values, which
                 directories given to the same argument should not find again.
    '''
    return set([ os.path.realpath(f) for v in values for f in v.split(",") if os.path.isfile(f) ])

def names_of(files):
    return ", ".join([ os.path.basename(f) for f in files ])

def find_genomes(values, flag, needsAnnotation, fastaSuffixes, annotSuffixes, exclude=[]):
    '''
    Finds the genomes given to BINge's -i or --ig. Each value can be:
        - 'annotation,FASTA' files, as BINge takes;
        - one file; an annotation is paired with the FASTA of the same prefix beside it,
          as is a FASTA with its annotation if needsAnnotation is True;
        - a directory, or an 'annotation directory,FASTA directory' pair, whose FASTAs and
          annotations are paired by prefix. Files given individually are not found again,
          so a pair which is named differently can be given alongside its directory.

    Parameters:
        values -- a list of strings given to the argument.
        flag -- a string of the argument flag for messages.
        needsAnnotation -- a boolean indicating whether genomes must have an annotation.
        fastaSuffixes, annotSuffixes -- lists of suffix strings identifying files.
        exclude -- OPTIONAL; a list of glob patterns of file names to ignore in directories.
    Returns:
        genomes -- a list of (annotation or None, FASTA) tuples of absolute locations.
        warnings -- a list of strings describing potential problems.
    '''
    named = named_files(values)
    genomes, warnings = [], []
    for value in values:
        directories = value.split(",")
        if len(directories) > 2 or not all([ os.path.isdir(d) for d in directories ]):
            # Take individual files
            files = split_value(value, flag, [1, 2], "'annotation.gff3,genome.fasta'" +
                                ("" if needsAnnotation else " or 'genome.fasta'"))
            if len(files) == 2:
                genomes.append((files[0], files[1]))
                continue
            file = files[0]
            isAnnotation = strip_suffix(file, annotSuffixes) != None
            prefix = strip_suffix(file, annotSuffixes if isAnnotation else fastaSuffixes)
            partner = scan_directory(os.path.dirname(file), fastaSuffixes if isAnnotation else annotSuffixes,
                                     flag, exclude).get(prefix) if prefix != None else None
            if isAnnotation or needsAnnotation:
                if partner == None:
                    raise FileNotFoundError(f"{flag} file '{file}' has no {'FASTA' if isAnnotation else 'annotation'} " +
                                            "of the same prefix beside it; give them as 'annotation.gff3,genome.fasta'")
                genomes.append((file, partner) if isAnnotation else (partner, file))
            else:
                if partner != None:
                    warnings.append(f"{flag} genome {file} was given without its annotation ({os.path.basename(partner)}); " +
                                    f"to use it, give '{partner}' instead")
                genomes.append((None, file))
            continue

        # Pair files within a directory
        annotDir, fastaDir = directories[0], directories[-1]
        fastas = scan_directory(fastaDir, fastaSuffixes, flag, exclude, named)
        annots = scan_directory(annotDir, annotSuffixes, flag, exclude, named)
        pairs = [ (annots.get(prefix), fasta) for prefix, fasta in fastas.items()
                  if prefix in annots or not needsAnnotation ]
        if pairs == [] and not any([ f.startswith(os.path.realpath(fastaDir) + os.sep) for f in named ]):
            wanted = "FASTA and annotation files of the same prefix" if needsAnnotation else "FASTA files"
            raise FileNotFoundError(f"No {wanted} were found in {flag} {value} (FASTA suffixes: " +
                                    f"{', '.join(fastaSuffixes)}; annotation suffixes: {', '.join(annotSuffixes)})")
        genomes += pairs

        # Report files which were not paired
        lonelyAnnots = [ f for prefix, f in annots.items() if prefix not in fastas ]
        lonelyFastas = [ f for prefix, f in fastas.items() if prefix not in annots ]
        if lonelyAnnots != []:
            warnings.append(f"{flag} {value} has annotation(s) without a FASTA of the same prefix, which will " +
                            f"not be used: {names_of(lonelyAnnots)}" +
                            (f" (FASTA(s) without an annotation: {names_of(lonelyFastas)})" if lonelyFastas != [] else "") +
                            "; pair files with 'annotation.gff3,genome.fasta' if needed")
        elif lonelyFastas != [] and needsAnnotation:
            warnings.append(f"{flag} {value} has FASTA(s) without an annotation of the same prefix, which will " +
                            f"not be used: {names_of(lonelyFastas)}")
    return genomes, warnings

def find_transcripts(values, flag, fastaSuffixes, annotSuffixes, trioSuffixes, exclude=[]):
    '''
    Finds the transcripts given to BINge's --ix. Each value can be:
        - one FASTA file of mRNA or CDS sequences, or 'mRNA,CDS,protein' files, as BINge takes;
        - a directory, whose files ending with trioSuffixes (which a FASTA suffix can follow)
          are grouped by prefix, and whose other FASTA files are taken individually. FASTA
          files which look like genomes or proteins are left out.

    Parameters:
        values, flag, fastaSuffixes, annotSuffixes, exclude -- see find_genomes().
        trioSuffixes -- a list of the 3 suffix strings of mRNA, CDS and protein files.
    Returns:
        transcripts -- a list of [FASTA] or [mRNA, CDS, protein] lists of absolute locations.
        warnings -- a list of strings describing potential problems.
    '''
    named = named_files(values)
    transcripts, warnings = [], []
    for value in values:
        if not os.path.isdir(value):
            transcripts.append(split_value(value, flag, [1, 3], "'transcripts.fasta' or 'mrna.fasta,cds.fasta,protein.fasta'"))
            continue

        # Group mRNA, CDS and protein files
        found = []
        moleculeSuffixes = [ [ s + f for f in [""] + fastaSuffixes ] for s in trioSuffixes ]
        mrnas, cdss, proteins = [ scan_directory(value, suffixes, flag, exclude, named) for suffixes in moleculeSuffixes ]
        for prefix in sorted(set(mrnas) | set(cdss) | set(proteins)):
            trio = [ files.get(prefix) for files in (mrnas, cdss, proteins) ]
            if None not in trio:
                found.append(trio)
                continue
            present = [ f for f in trio if f != None ]
            nucleotide = trio[1] or trio[0] # BINge predicts CDS from a lone file, so prefer the CDS itself
            if nucleotide != None:
                found.append([nucleotide])
            if nucleotide == None or len(present) > 1:
                warnings.append(f"{flag} {value} has only {names_of(present)} for '{prefix}' rather than mRNA, CDS and " +
                                "protein files; " + (f"only {os.path.basename(nucleotide)} will be used" if nucleotide != None
                                                     else "it will not be used"))

        # Take other FASTA files individually, unless they are genomes or proteins
        annots = { strip_suffix(f, annotSuffixes): f for f in sorted(os.listdir(value)) }
        for prefix, fasta in scan_directory(value, fastaSuffixes, flag, exclude, named).items():
            if strip_suffix(fasta, sum(moleculeSuffixes, [])) != None: # grouped above
                continue
            partner = annots.get(prefix) or mrnas.get(prefix) or cdss.get(prefix) or proteins.get(prefix)
            if partner != None:
                warnings.append(f"{flag} {value} has {os.path.basename(fasta)} alongside {os.path.basename(partner)}, so it " +
                                "is assumed to be a genome and will not be used" +
                                ("; give annotated genomes to --ig" if prefix in annots else ""))
            elif is_protein(fasta):
                warnings.append(f"{flag} {value} has {os.path.basename(fasta)}, which has protein sequences and " +
                                "will not be used")
            else:
                found.append([fasta])
        if found == [] and not any([ f.startswith(os.path.realpath(value) + os.sep) for f in named ]):
            raise FileNotFoundError(f"No transcript FASTA files were found in {flag} {value} (FASTA suffixes: " +
                                    f"{', '.join(fastaSuffixes)}; mRNA, CDS and protein suffixes: {', '.join(trioSuffixes)})")
        transcripts += found
    return transcripts, warnings

def binge_cluster(args):
    '''
    Generates (and optionally submits) a PBS job script which initialises a BINge working
    directory with genomes and sequences, then clusters the sequences.

    Parameters:
        args -- an argparse.Namespace containing validated "binge cluster" arguments.
    '''
    finalise_job(args, "binge/run_binge_cluster.sh", {
        "condaEnv": args.condaEnv,
        "bingeDir": args.bingeDir,
        "gmapDir": args.gmapDir,
        "mmseqsDir": args.mmseqsDir,
        "genomes": args.genomeInputs,
        "annotated": args.annotatedInputs,
        "transcripts": args.transcriptInputs,
        "outputDir": args.outputDir,
        "microbial": "true" if args.microbial else "false",
        "translationTable": args.translationTable,
        "clusterer": args.clusterer,
        "identity": args.identity,
        "voteThreshold": args.voteThreshold,
        "cpus": args.cpus
    })
