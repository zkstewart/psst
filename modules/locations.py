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

import os

from .config import CONFIG

# Location of job script templates within this repository
TEMPLATE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "templates")

# Locations below are read from my_config.json or default_config.json (see config.py)

# Program locations on the HPC
MMSEQS_DIR = CONFIG["programs"]["mmseqs_dir"]
VARSCRIPT_DIR = CONFIG["programs"]["various_scripts_dir"]
ANNOTARIUM_DIR = CONFIG["programs"]["annotarium_dir"]
COMPLEASM_DIR = CONFIG["programs"]["compleasm_dir"]
DORADO_DIR = CONFIG["programs"]["dorado_dir"]
BASESPACE_DIR = CONFIG["programs"]["basespace_dir"]
BINGE_DIR = CONFIG["programs"]["binge_dir"]
SRATOOLS_DIR = CONFIG["programs"]["sratools_dir"]
CDHIT_DIR = CONFIG["programs"]["cdhit_dir"]
PAF2DOTPLOT_DIR = CONFIG["programs"]["paf2dotplot_dir"]
THREEDDNA_DIR = CONFIG["programs"]["threeddna_dir"]
PAIRTOOLS_CONDA_ENV = CONFIG["programs"]["pairtools_conda_env"]
CACTUS_CONDA_ENV = CONFIG["programs"]["cactus_conda_env"]
READQC_CONDA_ENV = CONFIG["programs"]["readqc_conda_env"]
FASTQC_MODULE = CONFIG["programs"]["fastqc_module"]
KRAKEN2_CONDA_ENV = CONFIG["programs"]["kraken2_conda_env"]
SMUDGEPLOT_CONDA_ENV = CONFIG["programs"]["smudgeplot_conda_env"]
SALMON_DIR = CONFIG["programs"]["salmon_dir"]
STAR_MODULE = CONFIG["programs"]["star_module"]
MINIMAP2_DIR = CONFIG["programs"]["minimap2_dir"]
CHOPPER_DIR = CONFIG["programs"]["chopper_dir"]
VG_DIR = CONFIG["programs"]["vg_dir"]
BRAKER3_SIF = CONFIG["programs"]["braker3_sif"]

# Database locations on the HPC
REFSEQ_PLANT_FASTA = CONFIG["databases"]["refseq_plant_fasta"]
UNIREF90_FASTA = CONFIG["databases"]["uniref90_fasta"]
IDMAPPING_FILE = CONFIG["databases"]["uniref_idmapping_file"]
OBO_FILE = CONFIG["databases"]["go_obo_file"]
BRAKER_PROTEINS_FASTA = CONFIG["databases"]["braker_proteins_fasta"]
KRAKEN2_DB = CONFIG["databases"]["kraken2_db"]

# Reference genome locations on the HPC
REFERENCE_FASTA = CONFIG["references"]["reference_fasta"]
