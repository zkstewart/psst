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

from .mapping import get_array_size
from .pbs import finalise_job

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
