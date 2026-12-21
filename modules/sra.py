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

import re, urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

from .mapping import get_array_size
from .pbs import finalise_job

# SRA accessions grouping runs: experiments (e.g., SRX1234567), samples (SRS) and studies (SRP),
# with their runinfo columns
SRA_CONTAINER_REGEX = re.compile(r"^[SED]R[XSP]\d+$")
CONTAINER_COLUMNS = { "X": "Experiment", "S": "Sample", "P": "SRAStudy" }
EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def eutils(endpoint, params):
    '''
    Parameters:
        endpoint -- a string of the E-utilities endpoint (e.g., 'esearch.fcgi').
        params -- a dict of the query parameters.
    Returns:
        root -- an xml.etree.ElementTree.Element of the XML response.
    '''
    data = urllib.parse.urlencode({ **params, "tool": "psst" }).encode()
    try:
        with urllib.request.urlopen(f"{EUTILS_URL}/{endpoint}", data=data, timeout=60) as response:
            return ET.fromstring(response.read())
    except (urllib.error.URLError, OSError, ET.ParseError) as e:
        raise ConnectionError(f"Could not query NCBI to find the runs of SRA experiment, sample or study " +
                              f"accessions ({e}); give their run accessions (e.g., SRR1234567) instead")

def resolve_sra_runs(containers):
    '''
    Finds the runs of SRA experiment, sample and study accessions with NCBI's E-utilities.

    Parameters:
        containers -- a list of strings of SRA experiment, sample or study accessions.
    Returns:
        runs -- a dict of each accession to a list of its run accessions, in NCBI's order.
    '''
    search = eutils("esearch.fcgi", { "db": "sra", "usehistory": "y", "retmax": 0,
                                      "term": " OR ".join(f"{c}[Accession]" for c in containers) })
    runs = { c: [] for c in containers }
    if int(search.findtext("Count", "0")) == 0:
        return runs
    runinfo = eutils("efetch.fcgi", { "db": "sra", "rettype": "runinfo", "retmax": 100000,
                                      "query_key": search.findtext("QueryKey"), "WebEnv": search.findtext("WebEnv") })
    for row in runinfo.iter("Row"):
        for c in containers:
            if row.findtext(CONTAINER_COLUMNS[c[2]]) == c and row.findtext("Run") not in runs[c]:
                runs[c].append(row.findtext("Run"))
    return runs

def sra_download(args):
    '''
    Generates (and optionally submits) a PBS array job script which downloads SRA runs
    with the SRA Toolkit's prefetch, extracts their reads with fasterq-dump, and gzips
    them. Each subjob downloads one accession; the array size is a placeholder if no
    accessions were given, and no array is requested if there is only one.

    Parameters:
        args -- an argparse.Namespace containing validated "sra download" arguments.
    '''
    finalise_job(args, "sra/run_sra_download.sh", {
        "sratoolsDir": args.sratoolsDir,
        "accessions": args.accessions,
        "outputDir": args.outputDir,
        "cpus": args.cpus
    }, arraySize=get_array_size(None if args.accessions == None else len(args.accessions)))
