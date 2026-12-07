import cmd
from email.message import EmailMessage
import os
import base64
import io
import pathlib
import random
import shutil
import smtplib
from sys import meta_path
import uuid
import re
import sys
import shlex
import secrets

from email.message import EmailMessage

import gzip
import zipfile

import pandas as pd
import json
import yaml
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from dash import Dash, dcc, html, Input, Output, State
import dash_ag_grid as dag

import dash_bootstrap_components as dbc

import threading
import subprocess
import time

import dash_uploader as du
import logging

from pathlib import Path

import uuid
import json


from dash.exceptions import PreventUpdate
import dash


# optional libs: python-magic (python-magic-bin on Windows) and pyclamd for ClamAV
try:
    import magic
    HAS_MAGIC = True
except Exception:
    magic = None
    HAS_MAGIC = False

try:
    import pyclamd
    HAS_PYCLAMD = True
except Exception:
    pyclamd = None
    HAS_PYCLAMD = False

# --------------------------------------------------
# Configuration
# --------------------------------------------------

MAX_GENOMES = 80
MIN_VALID_GENOMES = 2



CONFIG_YAML = "panexplorer_config.yaml"
tmp_dir = "tmp"
with open(CONFIG_YAML, "r") as f:
    conf = yaml.safe_load(f)
session_dir = conf.get("session_dir")
web_url = conf.get("web_url")
ADMIN_MAIL = conf.get("admin_mail")
UPLOAD_DIR = conf.get("upload_dir")

ncbi_datasets_exe = conf.get("ncbi_datasets_exe") or "datasets"

os.makedirs(UPLOAD_DIR, exist_ok=True)

# Upload safety configuration
MAX_UPLOAD_SIZE_MB = conf.get("max_upload_size_mb", 300)
MAX_UPLOAD_SIZE_BYTES = int(MAX_UPLOAD_SIZE_MB * 1024 * 1024)
ALLOWED_EXT = {"gb", "gbk", "gbff", "genbank"}

ALLOWED_EXTENSIONS = {'.gb', '.gbk', '.gbff'}

def is_allowed_filename(filename):
    ext = os.path.splitext(filename)[1].lower()
    return ext in ALLOWED_EXTENSIONS

def is_text_file(decoded_bytes, blocksize=512):
    # heuristique simple : vérifier s'il y a des bytes non textuels
    textchars = bytearray({7, 8, 9, 10, 12, 13, 27}
                          | set(range(0x20, 0x100)))
    return not bool(decoded_bytes.translate(None, textchars))

def parse_contents(contents, filename):
    if not is_allowed_filename(filename):
        return "Extension not allowed"

    content_type, content_string = contents.split(',')
    decoded = base64.b64decode(content_string)

    # Check binary
    if not is_text_file(decoded):
        return False

    return True

logger = logging.getLogger(__name__)
logging.basicConfig(level=logging.INFO)

#session = random.randint(1, 9000000)


# --------------------------------------------------
# Layout
# --------------------------------------------------

layout = html.Div(
    children=[
        dcc.Store(id="session", storage_type="session"),
        dcc.Store(id="file-count", data=0),
        dcc.Store(id="upload-counts"),
        html.Div(id="page-submission-content",style={"display": "block"}, children=[
            html.Br(),
            # html.H5("Project name:"),
            # dcc.Input(id="project-name", type="text", placeholder="Enter project name",style={"width":"550px"}),
            # html.Label("Alphanumeric, no spaces, underscores (_) or hyphens (-) only."),

            #dbc.Alert("Import of new genomes is not available temporarily...", color="danger"),

            html.H5("Email address:"),
            dcc.Input(id="email-address", type="email", placeholder="Enter email address", style={"width": "50%"}),
            html.Label("Must be a valid email address."),

            html.H5("What is your inputs:"),
            dcc.Dropdown(id="input-type", options=[{"label": "Prokaryotic public genomes: Enter a list of assembly accessions (GCA or GCF)", "value": "public"}, 
                                                   {"label": "Prokaryotic private genomes: Upload genbank files", "value": "upload"}, 
                                                   {"label": "Eukaryotic genomes: Upload FASTA + GFF files", "value": "eukaryotic"}
                                                   ], style={"width":"750px"}),

            html.Br(),

            html.Div(id="input-options"),
            #dcc.Input(id="session", type="hidden", value=str(session)),
            html.Br(),
            dcc.Loading(
                type="circle",
                children=html.Div(id="output-area")
            ),
            html.Br(),
            dcc.Loading(
                type="circle",
                children=html.Div(id="output-area3")
            ),
            
        ]),
        html.Br(),
        dcc.Loading(
                type="circle",
                children=html.Div(id="output-area2")
            ),
        
    ]
)

# --------------------------------------------------
# Utility functions
# --------------------------------------------------

def fix_locus_line(line):
    MONTH_MAP = {
        # english
        "JAN": "JAN", "JAN.": "JAN",
        "FEB": "FEB", "FEB.": "FEB",
        "MAR": "MAR", "MAR.": "MAR",
        "APR": "APR", "APR.": "APR",
        "MAY": "MAY",
        "JUN": "JUN", "JUN.": "JUN",
        "JUL": "JUL", "JUL.": "JUL",
        "AUG": "AUG", "AUG.": "AUG",
        "SEP": "SEP", "SEPT": "SEP", "SEPT.": "SEP",
        "OCT": "OCT", "OCT.": "OCT",
        "NOV": "NOV", "NOV.": "NOV",
        "DEC": "DEC", "DEC.": "DEC",

        # french
        "JANV": "JAN", "JANV.": "JAN",
        "FÉVR": "FEB", "FÉVR.": "FEB",
        "FEVR": "FEB", "FEVR.": "FEB",
        "MARS": "MAR",
        "AVR": "APR", "AVR.": "APR",
        "MAI": "MAY",
        "JUIN": "JUN",
        "JUIL": "JUL", "JUIL.": "JUL",
        "AOÛT": "AUG", "AOUT": "AUG",
        "SEPT": "SEP", "SEPT.": "SEP",
        "OCT": "OCT", "OCT.": "OCT",
        "NOV": "NOV", "NOV.": "NOV",
        "DÉC": "DEC", "DÉC.": "DEC",
        "DEC": "DEC", "DEC.": "DEC",
    }
    
    if line.startswith("LOCUS"):
        # capture LOCUS + nom + taille collée + unité
        match = re.match(r"(LOCUS\s+)(\w+)\s+(bp|aa)", line)
        if match:
            return f"{match.group(1)}{match.group(2)} 100 {match.group(3)}\n"
        
        # correct date format in LOCUS line
        match = re.search(r'(\d{1,2})-([A-Za-z\.]+)-(\d{4})$', line.strip())
        if match:
            day, month, year = match.groups()
            month = month.upper()
            if month in MONTH_MAP:
                month = MONTH_MAP[month]
                new_date = f"{int(day):02d}-{month}-{year}"
                line = re.sub(r'\d{1,2}-[A-Za-z\.]+-\d{4}$', new_date, line)
    return line




def is_valid_genbank(decoded_text):
    """
    Check whether the uploaded file is a valid GenBank file.
    Returns (is_valid, records_or_error).
    """
    try:
        handle = io.StringIO(decoded_text)

        records = list(SeqIO.parse(handle, "genbank"))

        if not records:
            return False, "No GenBank records found"

        if not all(isinstance(r, SeqRecord) for r in records):
            return False, "Invalid GenBank structure"

        return True, records

    except Exception as e:
        return False, str(e)

def validate_session_id(session_id):
    """
    Validate that session_id is a valid UUID format.
    """
    try:
        uuid.UUID(str(session_id))
        return True
    except (ValueError, AttributeError):
        return False

def validate_gca_accession(accession: str) -> bool:
    """
    Validate that accession matches GCA/GCF format strictly.
    Format: GCA_XXXXXX.X or GCF_XXXXXX.X
    """
    return bool(re.fullmatch(r"^GC[AF]_\d{9}(\.\d+)?$", accession.strip()))

def validate_email_strict(email: str) -> bool:
    """
    Validate email address more strictly and reject Gmail addresses.
    """
    # Simple but effective regex for emails
    pattern = r'^[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}$'
    if not (bool(re.match(pattern, email.strip())) and len(email) < 254):
        return False
    # Reject Gmail addresses
    if email.strip().lower().endswith('@gmail.com'):
        return False
    return True

def is_safe_path(path: str, base_dir: str) -> bool:
    """
    Verify that `path` is within `base_dir` to prevent directory traversal.
    Returns True if safe, False otherwise.
    """
    try:
        real_path = os.path.realpath(path)
        real_base = os.path.realpath(base_dir)
        return real_path.startswith(real_base + os.sep) or real_path == real_base
    except (OSError, ValueError):
        return False


def sanitize_filename(filename: str) -> str:
    """
    Sanitize filename to prevent path traversal and injection attacks.
    Only allows alphanumeric, underscores, hyphens, and dots (for extension).
    Removes any path separators and traversal attempts.
    """
    # Remove any path separators
    filename = os.path.basename(filename)
    # Remove null bytes
    #filename = filename.replace('\x00', '')
    # Only allow safe characters
    safe_name = re.sub(r'[^a-zA-Z0-9._-]', '', filename)
    # Prevent empty filenames
    if not safe_name:
        safe_name = 'unnamed'
    return safe_name

def save_genbank_file(decoded_bytes, original_filename,session):
    """
    Save a validated GenBank file to disk.
    """

    filepath = os.path.join(f"{UPLOAD_DIR}/{session}", sanitize_filename(original_filename))

    with open(filepath, "wb") as f:
        f.write(decoded_bytes)

    return filepath


def is_string_without_special_character(valeur):
    return isinstance(valeur, str) and re.fullmatch(r"[a-zA-Z0-9_-]+", valeur) is not None

def is_list_GCA(valeur):
    return isinstance(valeur, str) and re.fullmatch(r"[a-zA-Z0-9_, .]+", valeur) is not None

def has_valid_gene_identifiers(records):
    """
    Check if GenBank records contain either locus_tag or protein_id qualifiers.
    Returns (True, None) if valid, (False, error_message) otherwise.
    """
    has_locus_tag = False
    has_protein_id = False
    
    for record in records:
        for feature in record.features:
            if feature.type == "CDS":
                if "locus_tag" in feature.qualifiers:
                    has_locus_tag = True
                if "protein_id" in feature.qualifiers:
                    has_protein_id = True
                
                #if has_locus_tag or has_protein_id:
                #    return True, None
    
    if not has_locus_tag:
        return False, "GenBank file must contain locus_tag qualifiers in CDS features"
    
    return True, None

def summarize_records(records, original_name, stored_filename):
    """
    Summarize a GenBank file at the FILE level.
    """
    contig_count = len(records)
    genome_size = sum(len(r.seq) for r in records)

    cds_count = 0
    gene_count = 0
    for record in records:
        for feature in record.features:
            if feature.type == "CDS":
                cds_count += 1
            elif feature.type == "gene":
                gene_count += 1
    # /country was renamed /geo_loc_name by INSDC: read both, first non-empty value of all the records
    country = source_metadata_from_records(records).get("Country", "")

    return {
        "File name": original_name,
        "Valid": "✅",
        "Error": "",
        "Country": country,
        "Number of contigs": contig_count,
        "Genome size (bp)": genome_size,
        "CDS": cds_count,
        "Stored file": stored_filename,
    }


def process_genbank_files(input_dir, output_dir):

    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    forzip_dir = output_dir / "forzip"

    forzip_dir.mkdir(parents=True, exist_ok=True)

    duplicate_definitions = {}
    nb_files_ok = 0

    for file_path in input_dir.iterdir():

        if not file_path.is_file():
            continue

        filename = file_path.name
        clean_filename = re.sub(r"[_\.\-]", "", filename)

        evidences_LOCUS = 0
        evidences_ACCESSION = 0
        evidences_gene = 0
        evidences_seq = 0

        nb_locus_tag = 0
        nb_protein_id = 0

        locus_num = 0
        current_locus = None

        concat = []

        print(filename)

        with open(file_path, "r", encoding="utf-8", errors="ignore") as fi:

            for line in fi:

                if "product=" in line:
                    evidences_gene += 1

                if "locus_tag=" in line:
                    nb_locus_tag += 1

                if "protein_id=" in line:
                    nb_protein_id += 1

                # LOCUS
                m = re.match(r"^LOCUS\s+([^\s]+)\s+", line)
                if m:
                    locus_num += 1
                    current_locus = m.group(1)

                    new_locus_name = f"{clean_filename}{locus_num}"

                    # replace only the name token: str.replace() also rewrote every occurrence of a short
                    # name (e.g. "1") inside the sequence length and the date ("7210253 bp" -> "72<name>0253 bp")
                    line = line[:m.start(1)] + new_locus_name + line[m.end(1):]

                    evidences_LOCUS += 1

                # ACCESSION
                if line.startswith("ACCESSION"):
                    evidences_ACCESSION += 1

                    new_locus_name = f"{clean_filename}{locus_num}"
                    line = f"ACCESSION   {new_locus_name}\n"

                # DEFINITION
                m = re.match(r"^DEFINITION  (.*)$", line)
                if m:

                    strain = m.group(1).split(",")[0]
                    strain = re.sub(r"[^\w_ ]", "", strain)

                    informations_strain = strain.split()

                    # annotation bakta
                    if strain == "chromosome":
                        strain = "Genus species"
                        line = f"DEFINITION  {clean_filename}\n"

                    elif (
                        "contig" in strain
                        or "scaffold" in strain
                        or re.search(r"NODE_\d+", strain)
                    ):
                        strain = "Genus species"
                        line = f"DEFINITION  {clean_filename}\n"

                    # annotation dfast
                    elif "Genus sp unspecified DNA" in strain:
                        strain = "Genus species"
                        line = f"DEFINITION  {clean_filename}\n"

                    # annotation prokka
                    elif "Genus species strain" in line:
                        line = f"DEFINITION  {clean_filename}\n"

                    # definition not explicit enough
                    elif len(informations_strain) < 10:
                        duplicate_definitions[strain] = (
                            duplicate_definitions.get(strain, 0) + 1
                        )
                        line = f"DEFINITION  {clean_filename}\n"

                    elif duplicate_definitions.get(strain, 0) > 1:
                        line = f"DEFINITION  {clean_filename}\n"

                    else:
                        duplicate_definitions[strain] = (
                            duplicate_definitions.get(strain, 0) + 1
                        )

                # ORIGIN
                if line.startswith("ORIGIN"):
                    evidences_seq += 1

                concat.append(line)

        # Validation des fichiers
        if (
            evidences_gene > 45
            and evidences_seq > 0
            and (nb_locus_tag > 0)
            and evidences_ACCESSION > 0
        ):

            output_file = forzip_dir / f"{clean_filename}.gb"

            with open(output_file, "w", encoding="utf-8") as outgb:
                outgb.writelines(concat)

            nb_files_ok += 1

        else:

            if evidences_gene <= 45:
                error = (
                    f"{clean_filename}: ERROR: Too few genes detected "
                    "(less than 45)"
                )

            elif evidences_seq == 0:
                error = (
                    f"{clean_filename}: ERROR: "
                    "Genbank file does not contain genomic sequence"
                )

            elif evidences_ACCESSION == 0:
                error = (
                    f"{clean_filename}: ERROR: "
                    "Genbank file does not contain ACCESSION tag"
                )

            elif nb_locus_tag == 0:
                error = (
                    f"{clean_filename}: ERROR: "
                    "No locus_tag or protein_id found"
                )

            else:
                error = f"{clean_filename}: ERROR"

            print(error)

    # Création du ZIP
    zip_path = output_dir / "genomes.zip"

    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:

        for gb_file in forzip_dir.glob("*.gb"):
            zipf.write(gb_file, arcname=gb_file.name)

    print(f"\n{nb_files_ok} fichiers valides traités.")
    print(f"Archive créée : {zip_path}")

def check_fasta(fichier_fasta: str) -> bool:

    chemin = Path(fichier_fasta)
    if not chemin.is_file():
        return False

    if chemin.suffix.lower() not in [".fa", ".fasta", ".fna",".gz"]:
        return False

    caracteres_valides = set("ACGTNacgtn")

    try:

        if str(fichier_fasta).endswith(".gz"):
            handle = gzip.open(fichier_fasta, "rt")
        else:
            handle = open(fichier_fasta, "r")

        with handle:
            sequences = list(SeqIO.parse(handle, "fasta"))

        # Aucun contig/chromosome trouvé
        if len(sequences) == 0:
            return False

        for record in sequences:
            seq = str(record.seq).upper()

            if len(seq) == 0:
                return False

            if not set(seq).issubset(caracteres_valides):
                return False

        return True

        

    except Exception:
        return False

def check_gff(gff_file: str) -> bool:

    chemin = Path(gff_file)
    if not chemin.is_file():
        return False
    if chemin.suffix.lower() not in [".gff", ".gff3", ".gtf"]:
        return False
    try:
        with open(chemin, "r", encoding="utf-8") as f:
            for ligne in f:
                ligne = ligne.strip()

                if ligne == "##FASTA":
                    break

                if not ligne or ligne.startswith("#"):
                    continue

                colonnes = ligne.split("\t")
                print(str(len(colonnes)))
                if len(colonnes) != 9:
                    return False

            return True

    except Exception:
        return False


##############################################################################################
# Genome statistics (number of sequences, size) and GPS coordinates, computed once at submission
# and stored in the project directory, so that panexplorer2.py does not have to read the genomes:
#   - genome_assembly_stats.tsv : strain, nb_sequences, length   (read by panexplorer2.py)
#   - metadata.xls              : Latitude / Longitude columns filled from the /lat_lon qualifier
##############################################################################################

def parse_lat_lon(value):
    """'16.05 N 2.28 W' (GenBank /lat_lon) or '16.05, -2.28' -> (lat, lon) in decimal degrees, or None."""
    if not value:
        return None
    v = str(value).strip()
    m = re.match(r"^\s*([0-9.]+)\s*([NS])[\s,]+([0-9.]+)\s*([EW])\s*$", v, re.I)
    if m:
        lat = float(m.group(1)) * (-1 if m.group(2).upper() == "S" else 1)
        lon = float(m.group(3)) * (-1 if m.group(4).upper() == "W" else 1)
    else:
        m = re.match(r"^\s*(-?[0-9.]+)\s*[,;\s]\s*(-?[0-9.]+)\s*$", v)
        if not m:
            return None
        lat, lon = float(m.group(1)), float(m.group(2))
    if -90 <= lat <= 90 and -180 <= lon <= 180:
        return round(lat, 5), round(lon, 5)
    return None


# GenBank /source qualifiers (and NCBI BioSample attributes) copied into metadata.xls
# qualifier -> metadata.xls column ; /country and /geo_loc_name (new INSDC name) both go to Country
SOURCE_METADATA_QUALIFIERS = {
    "geo_loc_name": "Country",
    "country": "Country",
    "lat_lon": "lat_lon",
    "isolation_source": "Isolation_source",
    "collection_date": "Collection_year",
    "organism": "Organism",
    "host": "Host",
}
METADATA_EXTRA_COLUMNS = ["Host", "Isolation_source", "Collection_year", "Latitude", "Longitude"]

# Continent of the INSDC country names (/country, /geo_loc_name: "Country: region"). countryinfo is
# used for the names absent from this table.
def _build_country_table():
    """{lowercase INSDC country name: continent}."""
    table = {}
    vocabulary = {
        "Africa": ["algeria", "angola", "benin", "botswana", "burkina faso", "burundi", "cabo verde", "cape verde",
                   "cameroon", "cameroun", "central african republic", "chad", "comoros", "congo",
                   "democratic republic of the congo", "republic of the congo", "djibouti", "egypt",
                   "equatorial guinea", "eritrea", "eswatini", "swaziland", "ethiopia", "gabon", "gambia", "ghana",
                   "guinea", "guinea-bissau", "ivory coast", "cote d'ivoire", "côte d'ivoire", "kenya", "lesotho",
                   "liberia", "libya", "madagascar", "malawi", "mali", "mauritania", "mauritius", "mayotte",
                   "morocco", "mozambique", "namibia", "niger", "nigeria", "reunion", "réunion", "rwanda",
                   "saint helena", "sao tome and principe", "senegal", "seychelles", "sierra leone", "somalia",
                   "south africa", "south sudan", "sudan", "tanzania", "togo", "tunisia", "uganda",
                   "western sahara", "zambia", "zimbabwe"],
        "Asia": ["afghanistan", "armenia", "azerbaijan", "bahrain", "bangladesh", "bhutan", "brunei", "cambodia",
                 "china", "georgia", "hong kong", "india", "indonesia", "iran", "iraq", "israel", "japan", "jordan",
                 "kazakhstan", "kuwait", "kyrgyzstan", "laos", "lebanon", "macau", "malaysia", "maldives",
                 "mongolia", "myanmar", "burma", "nepal", "north korea", "oman", "pakistan", "palestine",
                 "philippines", "qatar", "saudi arabia", "singapore", "south korea", "korea", "sri lanka", "syria",
                 "taiwan", "tajikistan", "thailand", "timor-leste", "east timor", "turkmenistan",
                 "united arab emirates", "uzbekistan", "viet nam", "vietnam", "yemen", "gaza strip", "west bank"],
        "Europe": ["albania", "andorra", "austria", "belarus", "belgium", "bosnia and herzegovina", "bulgaria",
                   "croatia", "cyprus", "czechia", "czech republic", "denmark", "estonia", "faroe islands",
                   "finland", "france", "germany", "gibraltar", "greece", "guernsey", "hungary", "iceland",
                   "ireland", "isle of man", "italy", "jersey", "kosovo", "latvia", "liechtenstein", "lithuania",
                   "luxembourg", "malta", "moldova", "monaco", "montenegro", "netherlands", "north macedonia",
                   "macedonia", "norway", "poland", "portugal", "romania", "russia", "san marino", "serbia",
                   "slovakia", "slovenia", "spain", "svalbard", "sweden", "switzerland", "turkey", "turkiye",
                   "ukraine", "united kingdom", "uk", "england", "scotland", "wales", "northern ireland",
                   "greenland"],
        "North America": ["usa", "united states", "united states of america", "canada", "mexico", "bermuda",
                          "belize", "costa rica", "el salvador", "guatemala", "honduras", "nicaragua", "panama",
                          "antigua and barbuda", "bahamas", "barbados", "cuba", "dominica", "dominican republic",
                          "grenada", "guadeloupe", "haiti", "jamaica", "martinique", "montserrat", "puerto rico",
                          "saint kitts and nevis", "saint lucia", "saint vincent and the grenadines",
                          "trinidad and tobago", "turks and caicos islands", "cayman islands", "virgin islands",
                          "british virgin islands", "aruba", "curacao", "saint pierre and miquelon"],
        "South America": ["argentina", "bolivia", "brazil", "chile", "colombia", "ecuador",
                          "falkland islands (islas malvinas)", "falkland islands", "french guiana", "guyana",
                          "paraguay", "peru", "suriname", "uruguay", "venezuela"],
        "Oceania": ["australia", "fiji", "french polynesia", "guam", "kiribati", "marshall islands", "micronesia",
                    "micronesia, federated states of", "nauru", "new caledonia", "new zealand",
                    "northern mariana islands", "palau", "papua new guinea", "samoa", "american samoa",
                    "solomon islands", "tonga", "tuvalu", "vanuatu", "wallis and futuna", "cook islands", "niue",
                    "norfolk island"],
        "Antarctica": ["antarctica"],
    }
    for continent, names in vocabulary.items():
        for name in names:
            table[name] = continent
    return table


_COUNTRY_TABLE = _build_country_table()


def continent_of_country(country):
    """'USA: Dallas' -> 'North America' ; '' or unknown country -> ''."""
    if is_missing_metadata(country):
        return ""
    name = str(country).split(":", 1)[0].strip()
    key = re.sub(r"\s+", " ", name.lower())
    continent = _COUNTRY_TABLE.get(key) or _COUNTRY_TABLE.get(key.replace("the ", "", 1))
    if continent:
        return continent
    try:
        from countryinfo import CountryInfo
        info = CountryInfo(name)
        subregion = str(info.subregion() or "")
        region = str(info.region() or "")
        if region == "Americas":
            return "South America" if "South" in subregion else "North America"
        return region
    except Exception:
        return ""


def collection_year(value):
    """Year of an INSDC /collection_date ('2019-05-12', 'May-2019', '12-May-2019', '2019-05-12T10:00Z',
    '2018/2019' -> '2018/2019' ...); '' if no year."""
    years = re.findall(r"(?<!\d)(1[89]\d\d|20\d\d)(?!\d)", str(value or ""))
    if not years:
        return ""
    first, last = years[0], years[-1]
    return first if first == last or "/" not in str(value) else f"{first}/{last}"
# INSDC / BioSample null values
_MISSING_METADATA_VALUES = {"", "unknown", "missing", "not collected", "not applicable", "not provided",
                            "not available", "restricted access", "na", "n/a", "none", "nan", "null", "-",
                            "missing: control sample", "missing: data agreement established pre-2023",
                            "missing: endangered species", "missing: human-identifiable",
                            "missing: lab stock", "missing: third party data"}


def is_missing_metadata(value):
    return value is None or str(value).strip().strip('"').strip().lower() in _MISSING_METADATA_VALUES


def _add_source_metadata(meta, qualifier, value):
    """Keep the first non-missing value of each qualifier (the first record is usually the chromosome)."""
    col = SOURCE_METADATA_QUALIFIERS.get(qualifier)
    if not col or col in meta:
        return
    value = re.sub(r"\s+", " ", str(value).strip().strip('"')).strip()
    if is_missing_metadata(value):
        return
    if col == "lat_lon":
        coords = parse_lat_lon(value)
        if coords:
            meta["lat_lon"] = coords
        return
    if col == "Collection_year":
        value = collection_year(value)
        if not value:
            return
    meta[col] = value


def source_metadata_from_records(records):
    """{Country, Organism, Host, Isolation_source, Collection_year, lat_lon: (lat, lon)} from the source features
    of Biopython SeqRecords (missing keys = no usable value)."""
    meta = {}
    for record in records:
        for feature in record.features:
            if feature.type != "source":
                continue
            for qualifier in SOURCE_METADATA_QUALIFIERS:
                for value in feature.qualifiers.get(qualifier, []):
                    _add_source_metadata(meta, qualifier, value)
    return meta


def biosample_metadata(accession):
    """Same keys as source_metadata_from_records, from the BioSample attributes of a public assembly
    ('datasets summary' json written in tmp_dir by check_public_genomes). Used when the GenBank file
    has no such qualifiers."""
    meta = {}
    f = os.path.join(tmp_dir, f"{accession}.json")
    if not os.path.exists(f):
        return meta
    try:
        with open(f) as fh:
            for line in fh:
                data = json.loads(line)
                biosample = (data.get("assembly_info") or {}).get("biosample") or {}
                for att in biosample.get("attributes") or []:
                    name = str(att.get("name", "")).strip().lower()
                    _add_source_metadata(meta, name, att.get("value"))
                organism = (data.get("organism") or {}).get("organism_name") \
                    or ((biosample.get("description") or {}).get("organism") or {}).get("organism_name")
                if organism:
                    _add_source_metadata(meta, "organism", organism)
    except Exception as e:
        logger.warning("Could not read the BioSample attributes in %s: %s", f, e)
    return meta


def genbank_stats_and_gps(path):
    """Read a GenBank file (.gb/.gbk/.gbff, gzipped or not): number of records (chromosomes, plasmids,
    contigs...), total length (bp) and the first /lat_lon found in a source feature."""
    nb, total, meta = genbank_stats_and_metadata(path)
    return nb, total, meta.get("lat_lon")


def genbank_stats_and_metadata(path):
    """Read a GenBank file (.gb/.gbk/.gbff, gzipped or not): number of records (chromosomes, plasmids,
    contigs...), total length (bp) and the metadata of the source features (see source_metadata_from_records)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    nb, total = 0, 0
    meta = {}
    in_source = False          # inside a "source" feature
    qualifier, buffer = None, None
    locus_len, seq_len, in_seq = 0, 0, False

    def _flush():
        if qualifier is not None:
            _add_source_metadata(meta, qualifier, buffer)

    def _record_length():
        # length of the sequence itself (ORIGIN section) when present, else the LOCUS size
        return seq_len if seq_len > 0 else locus_len

    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if in_seq:
                if line.startswith("//"):
                    in_seq = False
                else:
                    seq_len += sum(1 for c in line if c.isalpha())
                continue
            if line.startswith("LOCUS"):
                if nb:
                    total += _record_length()
                nb += 1
                m = re.match(r"^LOCUS\s+\S+\s+(\d+)\s+bp", line)
                locus_len, seq_len = (int(m.group(1)) if m else 0), 0
            elif line.startswith("ORIGIN") or line.startswith("CONTIG") or (line[:1].isalpha()):
                _flush()
                qualifier, buffer, in_source = None, None, False
                if line.startswith("ORIGIN"):
                    in_seq = True
            elif len(line) > 5 and line.startswith("     ") and line[5] != " ":
                # new feature: "     source          1..5000"
                _flush()
                qualifier, buffer = None, None
                in_source = line[5:21].strip() == "source"
            elif in_source and line.startswith("                     "):
                text = line.strip()
                if text.startswith("/"):
                    _flush()
                    qualifier, buffer = None, None
                    key, _, value = text[1:].partition("=")
                    if key in SOURCE_METADATA_QUALIFIERS:
                        qualifier, buffer = key, value
                elif qualifier is not None:
                    # qualifier value continued on the next line
                    buffer += " " + text
    _flush()
    if nb:
        total += _record_length()
    return nb, total, meta


def fasta_stats(path):
    """Number of sequences and total length of a FASTA file (gzipped or not)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    nb, total = 0, 0
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                nb += 1
            else:
                total += len(line.strip())
    return nb, total


GENOME_STATS_FILE = "genome_assembly_stats.tsv"


def read_genome_stats(project_dir):
    """{strain: (nb_sequences, length)} already stored in <project_dir>/genome_assembly_stats.tsv (valid rows only)."""
    stats = {}
    stats_file = os.path.join(project_dir, GENOME_STATS_FILE)
    if os.path.exists(stats_file):
        try:
            df = pd.read_csv(stats_file, sep="\t", dtype={"strain": str})
            for r in df.itertuples():
                nb, length = int(r.nb_sequences), int(r.length)
                if nb > 0 and length > 0:
                    stats[str(r.strain)] = (nb, length)
        except Exception as e:
            logger.warning("Could not read %s: %s", stats_file, e)
    return stats


def upload_summary_stats(project_dir):
    """{cleaned file name: (number of contigs, genome size)} from <project_dir>/summary_upload.csv, i.e. the values
    computed with Biopython when the GenBank files were checked at upload. The key is the file name without
    "_", "." and "-", as done by process_genbank_files (SCIR233.gbff -> SCIR233gbff)."""
    stats = {}
    summary = os.path.join(project_dir, "summary_upload.csv")
    if not os.path.exists(summary):
        return stats
    try:
        df = pd.read_csv(summary, sep="\t", dtype=str)
        for r in df.to_dict("records"):
            if str(r.get("Valid")) != "✅":
                continue
            try:
                nb = int(float(r.get("Number of contigs")))
                length = int(float(r.get("Genome size (bp)")))
            except (TypeError, ValueError):
                continue
            if nb > 0 and length > 0:
                stats[re.sub(r"[_\.\-]", "", str(r.get("File name")))] = (nb, length)
    except Exception as e:
        logger.warning("Could not read %s: %s", summary, e)
    return stats


def ncbi_summary_stats(accession):
    """(number of scaffolds, total sequence length) of a public assembly, from the
    'datasets summary' json written in tmp_dir by check_public_genomes, or None."""
    f = os.path.join(tmp_dir, f"{accession}.json")
    if not os.path.exists(f):
        return None
    try:
        with open(f) as fh:
            for line in fh:
                data = json.loads(line)
                asm = data.get("assembly_stats", {})
                nb = int(asm.get("number_of_scaffolds") or asm.get("number_of_contigs") or 0)
                length = int(asm.get("total_sequence_length") or 0)
                if nb > 0 and length > 0:
                    return nb, length
    except Exception as e:
        logger.warning("Could not read %s: %s", f, e)
    return None


def annotate_project_genomes(project_dir, fasta_files=None, known_stats=None, known_metadata=None):
    """Write <project_dir>/genome_assembly_stats.tsv and add to metadata.xls the metadata of the GenBank source
    features: Country (/country or /geo_loc_name, only if empty), Organism, Host, Isolation_source, Collection_year,
    Latitude / Longitude (/lat_lon).
    The Continent is deduced from the Country when it is empty.
    known_metadata: optional {strain: {Country, Organism, Isolation_source, Collection_year, lat_lon}} used when
    the GenBank file has no value (e.g. BioSample attributes of public genomes).
    fasta_files: optional {strain: fasta path} for the projects submitted as GFF + FASTA.
    known_stats: optional {strain: (nb_sequences, length)} known at submission (upload check, NCBI summary).
    The values already stored in genome_assembly_stats.tsv are kept, so that the later calls (after the
    workflow) do not replace the sizes computed at submission; only the missing genomes are read."""
    try:
        genomes_dir = os.path.join(project_dir, "genomes", "genomes")
        stats = read_genome_stats(project_dir)
        for strain, v in (known_stats or {}).items():
            try:
                if v and int(v[0]) > 0 and int(v[1]) > 0:
                    stats[str(strain)] = (int(v[0]), int(v[1]))
            except (TypeError, ValueError, IndexError):
                continue
        gps = {}
        metadata = {}
        if os.path.isdir(genomes_dir):
            # original .gbff.gz first: the .gb files are rewritten by GetSequences.pl / the workflow
            def _order(f):
                return (0 if f.endswith(".gbff.gz") else 1, f)
            for f in sorted(os.listdir(genomes_dir), key=_order):
                m = re.match(r"^(.+)\.(gbff\.gz|gbff|gbk|gb)$", f)
                if not m:
                    continue
                strain = m.group(1)
                if strain in stats and strain in metadata:
                    continue
                if strain in stats and f.endswith(".gb"):
                    continue    # size already known, and no metadata in the .gb rewritten from the .gbff.gz
                try:
                    nb, total, meta = genbank_stats_and_metadata(os.path.join(genomes_dir, f))
                except Exception as e:
                    logger.warning("Could not read %s: %s", f, e)
                    continue
                if nb and total and strain not in stats:
                    stats[strain] = (nb, total)
                if strain not in metadata:
                    metadata[strain] = meta
        # values of the GenBank files first, then the ones given by the caller (BioSample...)
        for strain, meta in (known_metadata or {}).items():
            merged = dict(meta or {})
            merged.update(metadata.get(str(strain), {}))
            metadata[str(strain)] = merged
        for strain, meta in metadata.items():
            if meta.get("lat_lon"):
                gps[strain] = meta["lat_lon"]
        for strain, fasta in (fasta_files or {}).items():
            if strain not in stats and os.path.exists(fasta):
                try:
                    nb, total = fasta_stats(fasta)
                    if nb:
                        stats[strain] = (nb, total)
                except Exception as e:
                    logger.warning("Could not read %s: %s", fasta, e)

        if stats:
            stats_file = os.path.join(project_dir, GENOME_STATS_FILE)
            if is_safe_path(stats_file, session_dir):
                pd.DataFrame([{"strain": k, "nb_sequences": v[0], "length": v[1]} for k, v in stats.items()],
                             columns=["strain", "nb_sequences", "length"]).to_csv(stats_file, sep="\t", index=False)

        metadata_file = os.path.join(project_dir, "metadata.xls")
        if os.path.exists(metadata_file) and is_safe_path(metadata_file, session_dir):
            df = pd.read_csv(metadata_file, sep="\t", dtype=str, keep_default_na=False)
            changed = False
            # projects annotated before 2026-12-06 (full date): keep only the year
            if "Collection_date" in df.columns and "Collection_year" not in df.columns:
                df["Collection_year"] = df["Collection_date"].map(collection_year)
                df = df.drop(columns="Collection_date")
                changed = True
            for col in ["Country", "Continent", "Organism"] + METADATA_EXTRA_COLUMNS:
                if col not in df.columns:
                    df[col] = ""
            for i, strain in df["Strain name"].astype(str).items():
                meta = metadata.get(strain) or metadata.get(sanitize_filename(strain)) or {}
                for col in ["Country", "Organism"] + [c for c in METADATA_EXTRA_COLUMNS if c not in ("Latitude", "Longitude")]:
                    if meta.get(col) and is_missing_metadata(df.at[i, col]):
                        df.at[i, col] = meta[col]
                        changed = True
                if is_missing_metadata(df.at[i, "Continent"]):
                    continent = continent_of_country(df.at[i, "Country"])
                    if continent:
                        df.at[i, "Continent"] = continent
                        changed = True
                coords = meta.get("lat_lon")
                if coords and is_missing_metadata(df.at[i, "Latitude"]):
                    df.at[i, "Latitude"], df.at[i, "Longitude"] = str(coords[0]), str(coords[1])
                    changed = True
            # no empty extra column in metadata.xls (they would be proposed to color the graphs)
            for col in METADATA_EXTRA_COLUMNS:
                if df[col].map(is_missing_metadata).all():
                    df = df.drop(columns=col)
            if changed:
                df.to_csv(metadata_file, sep="\t", index=False)
                os.chmod(metadata_file, 0o644)
    except Exception as e:
        logger.error("Error while computing genome statistics / GPS coordinates: %s", e)



PANGENOME_SOFTWARES = {"panacota": "PanACoTA", "orthofinder": "OrthoFinder", "pggb": "PGGB"}


def write_pangenome_software(session, software, min_percentage_identity, input_type, genome_relatedness=None):
    """Write <session_dir>/<session>/pangenome_software.json, read by panexplorer2.py
    to display the pan-genome software of the project."""
    if not validate_session_id(session) or software not in PANGENOME_SOFTWARES:
        return
    project_dir = os.path.join(session_dir, str(session))
    info_file = os.path.join(project_dir, "pangenome_software.json")
    if not is_safe_path(info_file, session_dir):
        return
    try:
        os.makedirs(project_dir, exist_ok=True)
        info = {
            "software": software,
            "software_name": PANGENOME_SOFTWARES[software],
            "min_percentage_identity": min_percentage_identity,
            "input_type": input_type,
            "genome_relatedness": genome_relatedness,
            "recommended_software": recommended_software(input_type, genome_relatedness),
            "submission_date": time.strftime("%Y-%m-%d %H:%M:%S"),
        }
        with open(info_file, "w", encoding="utf-8") as f:
            json.dump(info, f, indent=2)
        os.chmod(info_file, 0o644)
    except Exception as e:
        logger.warning("Could not write %s: %s", info_file, e)


##############################################################################################
# Recommendation of the pan-genome software according to the relatedness of the genomes
#   - closely related genomes (same species, ANI >= 95 %)  -> PGGB (whole-genome graph)
#   - more divergent genomes (ANI < 95 %)                  -> PanACoTA (prokaryotes) / OrthoFinder (eukaryotes)
# This is only a recommendation: the user keeps the choice of the software.
##############################################################################################

GENOME_RELATEDNESS_LABELS = {
    "close": "Closely related genomes: same species / intraspecific (ANI ≥ 95%)",
    "distant": "Divergent genomes: different species or genera (ANI < 95%)",
    "unknown": "I don't know",
}

GENOME_RELATEDNESS_OPTIONS = [{"label": label, "value": value} for value, label in GENOME_RELATEDNESS_LABELS.items()]

ANI_SPECIES_THRESHOLD = 95

# short explanation of each software, displayed under the software dropdown
SOFTWARE_NOTES = {
    "pggb": (
        "PGGB builds a pangenome variation graph from all-versus-all whole-genome alignments. It does not depend "
        "on the annotation: it captures SNPs, indels, structural variants and non-coding regions, and gives the "
        "graph (GFA), a VCF and the presence/absence of graph segments (gene clusters are obtained by projecting "
        "the annotations onto the graph). Alignments are reliable between closely related genomes "
        f"(ANI ≥ {ANI_SPECIES_THRESHOLD}%); with more divergent genomes many regions do not align and the graph "
        "becomes fragmented. Computation time and memory grow quickly with the number and size of genomes."
    ),
    "panacota": (
        "PanACoTA clusters the predicted proteins (MMseqs2) using the minimum percentage identity given below, "
        "and builds the core and accessory gene families. It is fast, scales to hundreds of genomes and remains "
        "robust between different species of a genus, but it only works at the gene level (no intergenic or "
        "structural variants)."
    ),
    "orthofinder": (
        "OrthoFinder infers orthogroups from all-versus-all protein similarities and gene trees. It handles "
        "divergent species and gene duplications (paralogs, frequent in eukaryotes), at the gene level only. "
        "It is slower than a simple protein clustering."
    ),
}


def default_software(input_type):
    """Default protein-based software of an input type."""
    return "orthofinder" if input_type == "eukaryotic" else "panacota"


def recommended_software(input_type, relatedness):
    """Recommended pan-genome software for an input type and a genome relatedness (None if no recommendation)."""
    if relatedness == "close":
        return "pggb"
    if relatedness in ("distant", "unknown"):
        return default_software(input_type)
    return None


def software_recommendation_note(input_type, relatedness, software):
    """(children, color) of the recommendation alert displayed under the software dropdown."""
    protein_tool = PANGENOME_SOFTWARES[default_software(input_type)]
    recommended = recommended_software(input_type, relatedness)
    children = []
    color = "info"

    if relatedness == "close":
        children.append(html.P([
            html.B("Recommendation: PGGB. "),
            f"Your genomes belong to the same species (ANI ≥ {ANI_SPECIES_THRESHOLD}%): whole-genome alignments are "
            "reliable, and a pangenome graph shows all the variation between them (genes, intergenic regions, "
            f"SNPs and structural variants). {protein_tool} remains a faster alternative if you only need gene families.",
        ]))
    elif relatedness == "distant":
        children.append(html.P([
            html.B(f"Recommendation: {protein_tool}. "),
            f"Below about {ANI_SPECIES_THRESHOLD}% ANI (different species or genera), large parts of the genomes no longer "
            "align and a PGGB graph would be fragmented and hard to interpret. Comparing the proteins "
            f"({protein_tool}) remains reliable at these distances.",
        ]))
    elif relatedness == "unknown":
        children.append(html.P([
            html.B(f"Recommendation: {protein_tool} (safe default). "),
            f"It works whatever the distance between the genomes. If they all belong to the same species "
            f"(ANI ≥ {ANI_SPECIES_THRESHOLD}%), PGGB gives a more complete view of the variation.",
        ]))
    else:
        children.append(html.P(
            "Tell us how closely related your genomes are to get a recommendation of the pan-genome software."
        ))

    if recommended and software and software != recommended:
        color = "warning"
        children.append(html.P([
            html.B("Note: "),
            f"you selected {PANGENOME_SOFTWARES.get(software, software)} instead of the recommended "
            f"{PANGENOME_SOFTWARES[recommended]}. You can keep this choice"
            + (" (PGGB on divergent genomes: expect a fragmented graph and long computation)."
               if software == "pggb" else "."),
        ]))

    if software in SOFTWARE_NOTES:
        children.append(html.P([html.B(f"About {PANGENOME_SOFTWARES[software]}: "), SOFTWARE_NOTES[software]],
                               style={"fontSize": "0.9em"}))

    children.append(html.P(
        f"How to know? Genomes of the same species usually share an ANI (Average Nucleotide Identity) ≥ "
        f"{ANI_SPECIES_THRESHOLD}%. If you are unsure, check the species names of your genomes or compute the ANI "
        "beforehand (e.g. FastANI or skani).",
        style={"fontSize": "0.85em", "marginBottom": 0},
    ))
    return children, color


def identity_container_style(software):
    """The minimum percentage identity is only used by PanACoTA: hidden for the other software
    (the field stays in the page, with its default value, for the submission callback)."""
    return {"display": "block"} if software == "panacota" else {"display": "none"}


def software_choice_block(input_type, software_options):
    """Question on the genome relatedness + software dropdown + recommendation, for each input type."""
    software = default_software(input_type)
    children, color = software_recommendation_note(input_type, None, software)
    return html.Div([
        html.H5("How closely related are your genomes?"),
        dcc.Dropdown(id="genome-relatedness", options=GENOME_RELATEDNESS_OPTIONS,
                     placeholder="Select the type of genomes to get a recommendation", style={"width": "750px"}),
        html.Label("Used to recommend the pan-genome software: PGGB for closely related genomes, "
                   f"{PANGENOME_SOFTWARES[software]} otherwise."),
        html.H5("Choose the pan-genome software"),
        dcc.Dropdown(id="software", options=software_options, value=software, style={"width": "300px"}),
        dbc.Alert(children, id="software-recommendation", color=color,
                  style={"marginTop": "10px", "width": "100%", "maxWidth": "1400px"}),
        html.Div(id="identity-container", style=identity_container_style(software), children=[
            html.H5("Minimum percentage identity:"),
            dcc.Input(id="min-percentage-identity", type="number", placeholder="Enter minimum percentage identity",
                      value=80, min=1, max=100, style={"width": "300px"}),
            html.Label("Percentage identity used by PanACoTA to cluster the proteins. Must be between 1 and 100."),
        ]),
    ])


def run_external_command(email_address, valid_list, min_percentage_identity, session, software,input_type, genome_relatedness=None):

    # Validate session to prevent injection attacks
    if not validate_session_id(session):
        logger.error("Invalid session ID attempted: %s", session)
        return

    # pan-genome software chosen at submission, displayed by panexplorer2.py
    write_pangenome_software(session, software, min_percentage_identity, input_type, genome_relatedness)

    path = UPLOAD_DIR + "/" + str(session)

    if input_type == "eukaryotic" and os.path.exists(path) and os.path.exists(f"{session_dir}/{session}/summary_upload.csv"):

        countries = {}
        dict_strains = {}
        fasta_files = {}

        # Remove invalid genomes before proceeding
        df = pd.read_csv(f"{session_dir}/{session}/summary_upload.csv", sep="\t")
        upload_path = os.path.join(UPLOAD_DIR, session)
        output_dir = Path(upload_path)
        forzip_dir = output_dir / "forzip"
        forzip_dir.mkdir(parents=True, exist_ok=True)

        for row in df.itertuples():
            basename = row[1]
            valid = row[2]
            if valid == "✅":
                shutil.copyfile(f"{upload_path}/{basename}.gff", f"{upload_path}/forzip/{basename}.gff")
                shutil.copyfile(f"{upload_path}/{basename}.fasta", f"{upload_path}/forzip/{basename}.fasta")

                subprocess.run(["gzip", f"{upload_path}/forzip/{basename}.fasta"], check=True)

                dict_strains[basename] = basename
                fasta_files[basename] = f"{upload_path}/forzip/{basename}.fasta.gz"
                # with gzip.open(f"{upload_path}/{basename}.fasta.gz", "rb") as f_in:
                #     with open(f"{upload_path}/forzip/{basename}.fasta", "wb") as f_out:
                #         shutil.copyfileobj(f_in, f_out)

                source = os.path.join(upload_path, f"{basename}.gff")
                dest = os.path.join(session_dir, session, "genomes", "genomes", f"{basename}.gff")
                
                if is_safe_path(dest, session_dir):
                    subprocess.run(['mv', source, dest], check=True)

                pass
            else:
                file_to_remove = os.path.join(UPLOAD_DIR, session, file_name)
                if is_safe_path(file_to_remove, UPLOAD_DIR) and os.path.exists(file_to_remove):
                    os.remove(file_to_remove)
        

        with zipfile.ZipFile(f"{upload_path}/gff.zip", "w") as zipf:
            for gff_file in forzip_dir.glob("*.gff"):
                zipf.write(gff_file, arcname=gff_file.name)

        with zipfile.ZipFile(f"{upload_path}/fastas.zip", "w") as zipf:
            for fasta_file in forzip_dir.glob("*.fasta.gz"):
                zipf.write(fasta_file, arcname=fasta_file.name)

        subprocess.run(['perl', 'GetSequences.pl', '-i', os.path.join(session_dir, session, "genomes", "genomes")], check=True)

        metadata_file = os.path.join(session_dir, session, "metadata.xls")
        if is_safe_path(metadata_file, session_dir):
            with open(metadata_file, "w") as f:
                f.write("Strain name\tCountry\tContinent\tOrganism\n")
                for accession, strain in dict_strains.items():
                    country = countries.get(strain, "")
                    f.write(f"{strain}\t{country}\t\t\n")
            os.chmod(metadata_file, 0o644)
        annotate_project_genomes(os.path.join(session_dir, session), fasta_files)
        
    
    elif os.path.exists(path) and os.path.exists(f"{session_dir}/{session}/summary_upload.csv"):
            
            countries = {}
            # Remove invalid genomes before proceeding
            df = pd.read_csv(f"{session_dir}/{session}/summary_upload.csv", sep="\t")
            for row in df.itertuples():
                file_name = row[1]
                valid = row[2]
                country = row[4]
                file_name = file_name.replace("_", "")
                file_name = file_name.replace("-", "")
                file_name = file_name.replace(".", "")
                countries[file_name] = country
                if valid == "✅":
                    pass
                else:
                    file_to_remove = os.path.join(UPLOAD_DIR, session, file_name)
                    if is_safe_path(file_to_remove, UPLOAD_DIR) and os.path.exists(file_to_remove):
                        os.remove(file_to_remove)
            upload_path = os.path.join(UPLOAD_DIR, session)

            # process = subprocess.run(
            #     ['python', 'modifyGenbank.py', upload_path, upload_path]
            # )

            process_genbank_files(upload_path, upload_path)

            
            dict_strains = {}
            known_stats = {}
            summary_stats = upload_summary_stats(os.path.join(session_dir, session))
            filepaths = []
            forzip_dir = os.path.join(UPLOAD_DIR, session, "forzip")

            if os.path.isdir(forzip_dir):
                for file in os.listdir(forzip_dir):
                    print(file)
                    if file.endswith(".gb"):
                        print("yes")
                        filepaths.append(os.path.join(forzip_dir, file))
            
            print(filepaths)
            for filepath in filepaths:
                name = os.path.basename(filepath)
                safe_name = sanitize_filename(name)

                

                dest_gbff = os.path.join(session_dir, session, "genomes", "genomes", f"{safe_name}.gbff")

                print(filepath)
                print(dest_gbff)

                if not is_safe_path(dest_gbff, session_dir):
                    logger.warning("Path traversal attempt detected: %s", dest_gbff)
                    continue

                shutil.copyfile(filepath, dest_gbff)
                
                subprocess.run(["gzip", dest_gbff], check=True)

                dest_gbff_gz = f"{dest_gbff}.gz"
                result = subprocess.run(['zgrep', '-A', '2', 'DEFINITION', dest_gbff_gz],
                                                   capture_output=True, text=True)
                get_organism_line = result.stdout
                
                lines_organism = get_organism_line.split("\n")
                first_line = lines_organism[0]
                second_line = lines_organism[1] if len(lines_organism) > 1 else ""
                if re.match(r"^            (.*)", second_line):
                    get_organism_line = first_line + " " + re.match(r"^            (.*)", second_line).group(1)
                else:
                    get_organism_line = first_line
                strain = ""
                if re.match(r"DEFINITION  (.*)$", get_organism_line):
                    strain = re.match(r"DEFINITION  (.*)$", get_organism_line).group(1)
                    strain = strain.replace(".", "")
                    info = strain.split(",")
                    strain = info[0]
                    strain = strain.replace(" ", "_")
                    strain = strain.replace("strain_", "")
                    strain = strain.replace("_chromosome", "")
                    strain = strain.replace("_genome", "")
                    strain = strain.replace("_str_", "_")
                    strain = re.sub(r"[^\w\-\_]", "", strain)
                    strain = strain.replace("-", "_")
                
                # Sanitize strain name before using in filesystem
                safe_strain = sanitize_filename(strain) if strain else safe_name
                dest_strain_gz = os.path.join(session_dir, session, "genomes", "genomes", f"{safe_strain}.gbff.gz")
                
                if is_safe_path(dest_strain_gz, session_dir):
                    subprocess.run(['mv', dest_gbff_gz, dest_strain_gz], check=True)

                dict_strains[name] = strain
                print(strain+" "+name + "\n")
                name2 = pathlib.Path(name).stem
                if name2 in summary_stats:
                    known_stats[safe_strain] = summary_stats[name2]
                country = countries[name2] 
                countries[strain] = country
                
            subprocess.run(['perl', 'GetSequences.pl', '-i', os.path.join(session_dir, session, "genomes", "genomes")], check=True)

            metadata_file = os.path.join(session_dir, session, "metadata.xls")
            if is_safe_path(metadata_file, session_dir):
                with open(metadata_file, "w") as f:
                    f.write("Strain name\tCountry\tContinent\tOrganism\n")
                    for accession, strain in dict_strains.items():
                        country = countries.get(strain, "")
                        f.write(f"{strain}\t{country}\t\t\n")
                os.chmod(metadata_file, 0o644)
            annotate_project_genomes(os.path.join(session_dir, session), known_stats=known_stats)

    elif valid_list and valid_list.count(",") + 1 > 1:

        accessions = [acc.strip() for acc in valid_list.split(",") if acc.strip()]
        
        # Validate all accessions before processing
        for accession in accessions:
            if not validate_gca_accession(accession):
                logger.error("Invalid accession format: %s", accession)
                continue
        
        dict_strains = {}   
        countries = {}
        for accession in accessions:
                    
                nb_tries = 1
                result = None
                if os.path.exists(os.path.join(tmp_dir, f"{accession}.zip")):
                    os.remove(os.path.join(tmp_dir, f"{accession}.zip"))
                while nb_tries < 6 and not os.path.exists(os.path.join(tmp_dir, f"{accession}.zip")):
                    nb_tries += 1
                    cmd = [ncbi_datasets_exe, 'download', 'genome', 'accession', accession, 
                        '--filename', os.path.join(tmp_dir, f"{accession}.zip"), '--include', 'genome,gbff,protein']
                    
                    print(cmd)
                    result = subprocess.run(cmd)
                returned_value = result.returncode

                if returned_value == 0:
                    filepath = os.path.join(tmp_dir, f"{accession}.zip")
                    
                    extract_dir = os.path.join(tmp_dir, accession)
                    os.makedirs(extract_dir, exist_ok=True)
                    with zipfile.ZipFile(filepath, 'r') as zip_ref:
                        zip_ref.extractall(extract_dir)

                    gbff_files = []
                    for root, dirs, files in os.walk(extract_dir):
                        for file in files:
                            if file.endswith(".gbff") or file.endswith(".gbk") or file.endswith(".gb"):
                                gbff_files.append(os.path.join(root, file))

                    if gbff_files:
                        
                        for gbff_file in gbff_files:
                            with open(gbff_file, "r", encoding="utf-8", errors="replace") as f:
                                decoded_text = f.read()

                            is_valid, result = is_valid_genbank(decoded_text)


                            # Valid GenBank → save and summarize
                            with open(gbff_file, "rb") as f:
                                decoded_bytes = f.read()
                            filepath = save_genbank_file(decoded_bytes, os.path.basename(gbff_file), session)
                            stored_filename = os.path.basename(filepath)

                            summary = summarize_records(result, accession, stored_filename)

                            dest_gbff = os.path.join(session_dir, session, "genomes", "genomes", f"{accession}.gbff")
                            if is_safe_path(dest_gbff, session_dir):
                                subprocess.run(['cp', '-rf', gbff_file, dest_gbff], check=True)
                                subprocess.run(['gzip', dest_gbff], check=True)

                                countries[accession] = summary['Country']

                                dest_gbff_gz = f"{dest_gbff}.gz"
                                result = subprocess.run(['zgrep', '-A', '2', 'DEFINITION', dest_gbff_gz],
                                                       capture_output=True, text=True)
                                get_organism_line = result.stdout


                                lines_organism = get_organism_line.split("\n")
                                first_line = lines_organism[0]
                                second_line = lines_organism[1] if len(lines_organism) > 1 else ""
                                if re.match(r"^            (.*)", second_line):
                                    get_organism_line = first_line + " " + re.match(r"^            (.*)", second_line).group(1)
                                else:
                                    get_organism_line = first_line
                                strain = ""
                                if re.match(r"DEFINITION  (.*)$", get_organism_line):
                                    strain = re.match(r"DEFINITION  (.*)$", get_organism_line).group(1)
                                    strain = strain.replace(".", "")
                                    info = strain.split(",")
                                    strain = info[0]
                                    strain = strain.replace(" ", "_")
                                strain = strain.replace("strain_", "")
                                strain = strain.replace("_chromosome", "")
                                strain = strain.replace("_genome", "")
                                strain = strain.replace("_str_", "_")
                                strain = re.sub(r"[^\w\-\_]", "", strain)
                                strain = strain.replace("-", "_")
                            
                            # Sanitize strain name before using in filesystem
                            safe_strain = sanitize_filename(strain) if strain else accession
                            dest_strain_gz = os.path.join(session_dir, session, "genomes", "genomes", f"{safe_strain}.gbff.gz")
                            
                            if is_safe_path(dest_strain_gz, session_dir):
                                subprocess.run(['mv', dest_gbff_gz, dest_strain_gz], check=True)

                                dict_strains[accession] = safe_strain
        
        known_stats = {}
        known_metadata = {}
        for accession, strain in dict_strains.items():
            ncbi_stats = ncbi_summary_stats(accession)
            if ncbi_stats:
                known_stats[strain] = ncbi_stats
            known_metadata[strain] = biosample_metadata(accession)

        genomes_dir = os.path.join(session_dir, session, "genomes", "genomes")
        subprocess.run(['perl', 'GetSequences.pl', '-i', genomes_dir], check=True)

        metadata_file = os.path.join(session_dir, session, "metadata.xls")
        if is_safe_path(metadata_file, session_dir):
            with open(metadata_file, "w") as f:
                f.write("Strain name\tCountry\tContinent\tOrganism\n")
                for accession, strain in dict_strains.items():
                    country = countries.get(accession, "")
                    if is_missing_metadata(country):
                        country = known_metadata.get(strain, {}).get("Country", "")
                    f.write(f"{strain}\t{country}\t\t\n")
            os.chmod(metadata_file, 0o644)
        annotate_project_genomes(os.path.join(session_dir, session), known_stats=known_stats,
                                 known_metadata=known_metadata)

    try:
        script_path = os.path.join(os.path.dirname(__file__), "PanExplorer_galaxy_bioblend.py")
        logpath = os.path.join(tmp_dir, f"panexplorer_{session}.log")

        cmd_args = None
        upload_genomes_zip = os.path.join(UPLOAD_DIR, session, "genomes.zip")
        upload_fastas_zip = os.path.join(UPLOAD_DIR, session, "fastas.zip")
        upload_gff_zip = os.path.join(UPLOAD_DIR, session, "gff.zip")

        if os.path.exists(upload_genomes_zip) and validate_session_id(session) and is_string_without_special_character(software):
            try:
                pct_identity = int(min_percentage_identity)
                if 1 <= pct_identity <= 100:
                    cmd_args = [sys.executable, script_path, 
                                "--z", upload_genomes_zip,
                                "--o", os.path.join(session_dir, str(session)), "--p", str(pct_identity),
                                "--s", software, "--n", str(session)]
            except (ValueError, TypeError):
                logger.error("Invalid min_percentage_identity: %s", min_percentage_identity)

        elif os.path.exists(upload_fastas_zip) and os.path.exists(upload_gff_zip) and validate_session_id(session) and is_string_without_special_character(software):
            try:
                pct_identity = int(min_percentage_identity)
                if 1 <= pct_identity <= 100:
                    cmd_args = [sys.executable, script_path, 
                                "--z", upload_gff_zip,
                                "--f", upload_fastas_zip,
                                "--o", os.path.join(session_dir, str(session)), "--p", str(pct_identity),
                                "--s", software, "--n", str(session)]
            except (ValueError, TypeError):
                logger.error("Invalid min_percentage_identity: %s", min_percentage_identity)

        elif valid_list and valid_list.count(",") + 1 > 1 and validate_session_id(session) and is_string_without_special_character(software):
            try:
                pct_identity = int(min_percentage_identity)
                if 1 <= pct_identity <= 100:
                    cmd_args = [sys.executable, script_path, "--i", valid_list,
                                "--o", os.path.join(session_dir, str(session)), "--p", str(pct_identity),
                                "--s", software, "--n", str(session)]
            except (ValueError, TypeError):
                logger.error("Invalid min_percentage_identity: %s", min_percentage_identity)

        if cmd_args:
            os.makedirs(tmp_dir, exist_ok=True)
            with open(logpath, "ab") as logf:

                popen_kwargs = {"stdout": logf, "stderr": subprocess.STDOUT, "stdin": subprocess.DEVNULL}
                if os.name != "nt":
                    popen_kwargs["start_new_session"] = True

                proc = subprocess.Popen(cmd_args, **popen_kwargs)
                proc.wait()
            if validate_session_id(session):
                # written again in case the workflow has rewritten the project directory
                write_pangenome_software(session, software, min_percentage_identity, input_type, genome_relatedness)
                annotate_project_genomes(os.path.join(session_dir, str(session)))

    except subprocess.CalledProcessError as e:
        logger.error("Subprocess error: %s", str(e))
    except Exception as e:
        logger.error("Error in run_external_command: %s", str(e))

    send_email(email_address, session)
    

def send_email(to, session):
    """
    Send email notification via the IRD SMTP server.
    """
    # Validate session and email
    if not validate_session_id(session):
        logger.error("Invalid session ID: %s", session)
        return

    if not validate_email_strict(to):
        logger.error("Invalid recipient email: %s", to)
        return

    message = f"""\
Hi,

Your PanExplorer job {session} is done. You can click the link below to see your results:
https://panexplorer2.ird.fr/browse?session={session}

Your data will be available on the server for 15 days from the time they are generated.

See you soon on PanExplorer,

The PanExplorer team
"""

    subject = f"PanExplorer results session {session}"

    try:
        # Email to user
        msg = EmailMessage()
        msg["From"] = "panexplorer@ird.fr"
        msg["To"] = to
        msg["Subject"] = subject
        msg.set_content(message)

        with smtplib.SMTP("smtp.intranet.ird.fr", 25, timeout=30) as smtp:
            smtp.send_message(msg)

        logger.info("Email sent successfully to %s", to)

        # Notification to administrator
        message_for_admin = f"""\
The PanExplorer job {session} is done. It has been sent to {to}:
https://panexplorer2.ird.fr/browse?session={session}
"""

        admin_msg = EmailMessage()
        admin_msg["From"] = "panexplorer@ird.fr"
        admin_msg["To"] = ADMIN_MAIL
        admin_msg["Subject"] = subject
        admin_msg.set_content(message_for_admin)

        with smtplib.SMTP("smtp.intranet.ird.fr", 25, timeout=30) as smtp:
            smtp.send_message(admin_msg)

        logger.info("Admin notification sent to %s", ADMIN_MAIL)

    except Exception as e:
        logger.exception("Error sending email: %s", e)



# --------------------------------------------------
# Callback
# --------------------------------------------------

def register_callbacks(app):
    du.configure_upload(app, folder=UPLOAD_DIR)

    @app.callback(
        Output("output-area", "children", allow_duplicate=True),
        Output("check-gca-button", "style", allow_duplicate=True),
        Input("check-gca-button", "n_clicks"),
        State("public-genomes", "value"),
        State("session","data"),
        State("GCA_GCF", "value"),
        prevent_initial_call=True,
        background=True
    )
    def check_public_genomes(n_clicks, gca_list,session,gca_gcf):

        if n_clicks is None:
            raise PreventUpdate
        
        if n_clicks == 0:
            raise PreventUpdate
        

        if not validate_session_id(session):
            return html.Div("Error: Invalid session.")

        if not gca_list:
            return html.Div("Please enter at least 3 Genbank assembly accession (GCA).")

        if is_list_GCA(gca_list) == False:
            return html.Div("Please enter at least 3 Genbank assembly accession (GCA). The list is not recognized...")
        
        gca_accessions = [gca.strip() for gca in gca_list.split(",") if gca.strip()]

        # remove duplicates
        gca_accessions = list(set(gca_accessions))

        # Validate each accession format
        for accession in gca_accessions:
            if not validate_gca_accession(accession):
                return html.Div(f"Invalid accession format: {accession}. Must be GCA_XXXXXX.X or GCF_XXXXXX.X")

        if len(gca_accessions) > 200:
            return html.Div("Error: maximum number of genomes exceeded (200 allowed).")
        
        rows = []
        valid_genome_count = 0
        list_of_valid_accessions = []
        os.makedirs(f"{UPLOAD_DIR}/{session}", exist_ok=True)  # Fix race condition with exist_ok=True
        

        os.makedirs(f"{session_dir}/{session}/genomes/genomes", exist_ok=True)  # Fix race condition
        dict_strains = {}   
        countries = {}
        for accession in gca_accessions:

            if gca_gcf == "GCA":
                x = re.search("^GCA_\d+(\.\d+)?$", accession)
            elif gca_gcf == "GCF":
                x = re.search("^GCF_\d+(\.\d+)?$", accession)
            if not x:
                return html.Div(f"Does not respect {gca_gcf} accession format. Must be {gca_gcf}_XXXXXX.X only")
            else:

                # cmd = [ncbi_datasets_exe, 'download', 'genome', 'accession', accession, 
                #        '--filename', f'{tmp_dir}/{accession}.zip', '--include', 'genome,gbff,protein']

                
                

                with open(f"{tmp_dir}/{accession}.json", "w") as json_file:
                    cmd = [ncbi_datasets_exe, 'summary', 'genome', 'accession', accession, "--as-json-lines"]
                    subprocess.run(cmd, stdout=json_file, check=True)

                assemblies = {}
                accession_valid = 0
                with open(f"{tmp_dir}/{accession}.json") as f:
                    for line in f:
                        data = json.loads(line)


                        acc = data["accession"]
                        if acc:
                            accession_valid = 1
                        asm = data["assembly_stats"]
                        organism = data["organism"]["organism_name"]
                        if "annotation_info" in data.keys() and "assembly_stats" in data.keys():
                            cds = data["annotation_info"]["stats"]["gene_counts"]["protein_coding"]
                            contigs = data["assembly_stats"]["number_of_scaffolds"]
                            genome_size = data["assembly_stats"]["total_sequence_length"]
                            rows.append({
                                "File name": accession,
                                "Valid": "✅",
                                "Error": "",
                                "Country": None,
                                "Number of contigs": contigs,
                                "Genome size (bp)": genome_size,
                                "CDS": cds,
                                "Stored file": accession,
                            })

                            list_of_valid_accessions.append(accession)
                            valid_genome_count += 1

                        else:
                            rows.append({
                                    "File name": accession,
                                    "Valid": "❌",
                                    "Error": "Genome is not annotated",
                                    "Country": None,
                                    "Number of contigs": None,
                                    "Genome size (bp)": None,
                                    "CDS": None,
                                    "Stored file": None,
                                })
                            continue

                if accession_valid == 0:
                    rows.append({
                                        "File name": accession,
                                        "Valid": "❌",
                                        "Error": "GCA accession not recognized",
                                        "Country": None,
                                        "Number of contigs": None,
                                        "Genome size (bp)": None,
                                        "CDS": None,
                                        "Stored file": None,
                                    })
                    continue
        
        df = pd.DataFrame(rows)

        grid = dag.AgGrid(
            rowData=df.to_dict("records"),
            columnDefs=[
                {
                    "headerName": col,
                    "field": col,
                    "sortable": True,
                    "filter": True,
                }
                for col in df.columns
            ],
            defaultColDef={
                "resizable": True,
                "minWidth": 120,
            },
            dashGridOptions={
                "pagination": True,
                "paginationPageSize": 10,
            },
            style={"height": "420px", "width": "100%"},
        )

        go_button = html.Div(
            style={"marginTop": "20px"},
            children=[
                html.Button(
                    f"Step 2: Send data to the pipeline ({valid_genome_count} valid genomes)",
                    id="go-button",
                    style={
                        "display": "block",
                        "backgroundColor": "#1E90FF",
                        "color": "white"
                    },
                    n_clicks=0
                ),
                
            ]
        )
        divs = [html.H4("Upload validation summary"), grid]

        if valid_genome_count >= MIN_VALID_GENOMES:
            divs.append(go_button)
            divs.append(dcc.Input(id="valid_list", type="hidden", value=",".join(list_of_valid_accessions)))
            divs.append(dcc.Input(id="session_id", type="hidden", value=str(session)))

        return html.Div(divs), {"display": "none"} if valid_genome_count >= MIN_VALID_GENOMES else {"display": "block","backgroundColor": "#1E90FF","color": "white"}
    


    @app.callback(
        Output("output-area2", "children",allow_duplicate=True),
        Output("page-submission-content", "style"),
        Input("go-button", "n_clicks"),
        #State("project-name", "value"),
        State("email-address", "value"),
        State("valid_list", "value"),
        State("software", "value"),
        State("session", "data"),
        State("min-percentage-identity", "value"),
        State("input-type", "value"),
        State("genome-relatedness", "value"),
        prevent_initial_call=True
    )
    def go_to_pipeline_public(n_clicks, email_address, valid_list, software, session, min_percentage_identity,input_type, genome_relatedness=None):

        if n_clicks is None:
            raise PreventUpdate
        
        if n_clicks == 0:
            raise PreventUpdate


        # if (not project_name or not re.match("^[A-Za-z0-9_-]+$", project_name)):
        #     return dbc.Alert("Error: Invalid project name. Must be alphanumeric with no spaces, underscores (_) or hyphens (-) only.", color="danger") , {"display": "block"}
        if (not email_address or not validate_email_strict(email_address)):
            if email_address and email_address.strip().lower().endswith('@gmail.com'):
                return dbc.Alert("Error: Gmail addresses are not accepted. Please use your institutional or professional email address.", color="danger") , {"display": "block"}
            return dbc.Alert("Error: Invalid email address.", color="danger") , {"display": "block"}
        if software != "panacota":
            # not used by PGGB / OrthoFinder, but the workflow script expects a valid value
            try:
                if not (1 <= int(min_percentage_identity) <= 100):
                    min_percentage_identity = 80
            except (TypeError, ValueError):
                min_percentage_identity = 80
        if software == "panacota" and (not min_percentage_identity or not (1 <= int(min_percentage_identity) <= 100)):
            return dbc.Alert("Error: Minimum percentage identity must be between 1 and 100.", color="danger") , {"display": "block"}
        if not validate_session_id(session):
            return dbc.Alert("Error: Invalid session.", color="danger") , {"display": "block"}


        thread = threading.Thread(
            target=run_external_command,
            args=(email_address, valid_list, min_percentage_identity, session, software,input_type, genome_relatedness),
            daemon=True
        )
        thread.start()

        return dbc.Alert(
            [
                html.H4("Well done!", className="alert-heading"),
                html.P("Data have been sent to the pipeline. You will receive an email once it is complete. Data are available in the URL: "),
                #html.Hr(),
                html.A(f"{web_url}/browse?session={session}", href=f"{web_url}/browse?session={session}", target="_blank", className="alert-link"),
            ],
            color="success",
        ) , {"display": "none"}
        #) , {"display": "block"}
    
    @app.callback(
        Output("session", "data"),
        Input("session", "data"),
        prevent_initial_call=False
    )
    def init_session(session):
        if session is None:
            return str(uuid.uuid4())
        return session

    @app.callback(
        Output("software", "value"),
        Output("software-recommendation", "children"),
        Output("software-recommendation", "color"),
        Output("identity-container", "style"),
        Input("genome-relatedness", "value"),
        Input("software", "value"),
        State("input-type", "value"),
        prevent_initial_call=True
    )
    def recommend_software(relatedness, software, input_type):
        """Preselect the recommended software when the type of genomes is chosen (the user can still change it)
        and explain the recommendation."""
        triggered = [t["prop_id"] for t in (dash.callback_context.triggered or [])]
        new_software = dash.no_update
        if "genome-relatedness.value" in triggered:
            recommended = recommended_software(input_type, relatedness)
            if recommended and recommended != software:
                new_software = recommended
                software = recommended
        children, color = software_recommendation_note(input_type, relatedness, software)
        return new_software, children, color, identity_container_style(software)

    @app.callback(
        Output("input-options", "children"),
        Input("input-type", "value"),
        Input("session", "data"),
    )
    def apply_import(input_type,session):
        #session = str(uuid.uuid4())  # Generate secure UUID instead of random number
        if input_type == "public":
            return html.Div([
                #dcc.Input(id="session", type="hidden", value=str(session)),
                software_choice_block(input_type, [{"label": "PanACoTA (faster)", "value": "panacota"}, {"label": "PGGB (Pan Genome Graph Builder)", "value": "pggb"}]),

                html.H5("Public genomes. Enter a list of assembly accessions (GCA or GCF). Must be annotated (up to 200 genomes)"),
                dcc.Dropdown(id="GCA_GCF", options=[{"label": "GCA (GenBank assembly)", "value": "GCA"}, {"label": "GCF (RefSeq assembly)", "value": "GCF"}], value="GCA", style={"width":"300px"}),
                html.Label("Restrict the analysis to either GenBank assemblies (GCA) or RefSeq assemblies (GCF)"),
                dcc.Input(id="public-genomes", type="text", placeholder="GCA_000001234.1,GCA_000005678.1", style={"width": "75%"}),
                html.Label("Coma separated list (Genbank assembly GCA,GCF)"),
                html.Button("Step 1: Check accessions",
                    style={
                        "backgroundColor": "#1E90FF",   # bleu
                        "color": "white"
                    },id="check-gca-button", n_clicks=0)
            ])
        elif input_type == "upload":
            MAX_GENOMES = 200
            return html.Div([
                #dcc.Input(id="session", type="hidden", value=str(session)),
                software_choice_block(input_type, [{"label": "PanACoTA (faster)", "value": "panacota"}, {"label": "PGGB (Pan Genome Graph Builder)", "value": "pggb"}]),
                html.Br(),
                html.H5("Step 1/3: Upload your own genomes. Must be annotated (up to 200 genomes)"),
                html.Label("Upload genbank files (accepted extension: .gb, .gbk, .gbff, .genbank). Selection of multiple files is possible. Must be annotated genomes. "),
                html.Label(f"Maximum: {MAX_GENOMES} genomes."),
                

                html.Div([
                    
                    du.Upload(
                        id='upload-files',
                        text='Upload GenBank files',
                        max_files=500,
                        filetypes=['gb', 'gbk', 'gbff'],
                        upload_id=session
                    ),
                    dcc.Loading(html.Div(id="file-list")),
                    html.Div(id="upload-list", style={"marginTop": "20px"}),
                    html.Div(id="upload-status", style={"marginTop": "20px"}),
                    html.H5("Step 2/3: Check upload status and compatibility by clicking the button below"),
                    html.Button(
                         "Check uploaded files",
                         id="check-status-button",
                         style={"display": "block", "backgroundColor": "#1E90FF", "color": "white"}
                    ),
                ])

            ])
        elif input_type == "eukaryotic":
            MAX_GENOMES = 20
            return html.Div([
                #dcc.Input(id="session", type="hidden", value=str(session)),
                software_choice_block(input_type, [{"label": "Orthofinder", "value": "orthofinder"}, {"label": "PGGB (Pan Genome Graph Builder)", "value": "pggb"}]),

                html.H5("Step 1/3: Eukaryotic genomes. Upload your own annotated genomes (FASTA + GFF files) (up to 20 genomes)"),
                html.Label("For each genome, upload a gzipped FASTA file of the genome sequence + a GFF annotation file."),
                html.Label("In order to make the association between sequence and annotation, they must be named with the same basename as follows: genome1.fasta, genome1.gff, myspeciesXXX.fasta, myspeciesXXX.gff... "),
                html.Label("Selection of multiple files is possible."),
                html.Label(f"Maximum: {MAX_GENOMES} genomes."),
                
                du.Upload(
                        id='upload-gff-fasta',
                        text='Upload GFF files and fasta.gz files',
                        max_files=40,
                        filetypes=['gff', 'fasta'],
                        upload_id=session
                    ),

                dcc.Loading(html.Div(id="file-list")),
                html.Div(id="upload-list", style={"marginTop": "20px"}),
                html.Div(id="upload-status", style={"marginTop": "20px"}),
                html.H5("Step 2/3: Check upload status and compatibility by clicking the button below"),
                html.Button(
                    "Check uploaded files",
                    id="check-status-button-eukaryotic",
                    style={"display": "block", "backgroundColor": "#1E90FF", "color": "white"}
                ),
            ])
        else:
            return html.Div()



    @app.callback(
        Output("output-area3", "children", allow_duplicate=True),
        Input("check-status-button-eukaryotic","n_clicks"),
        State("session", "data"),
        State("upload-counts", "data"),
        prevent_initial_call=True,
        background=True
    )
    def refresh_table_eukaryotic(n_clicks, session, upload_counts):

        if not validate_session_id(session):
            return html.Div("Error: Invalid session."+session)
        
        print("counts: " + str(upload_counts))

        filepaths = []

        session_genomes_dir = f"{session_dir}/{session}/genomes/genomes"
        os.makedirs(session_genomes_dir, exist_ok=True)

        rows = []
        valid_genome_count = 0
        
        dict_strains_gff = {}
        dict_strains_fasta = {}
        dict_strains = {}

        upload_session_dir = f"{UPLOAD_DIR}/{session}"
        for file in os.listdir(upload_session_dir):
            print(file)
            original_name = os.path.basename(file)

            if file.endswith(".gff"):
                basename = Path(original_name).stem
                dict_strains[basename]=1

                newfile = sanitize_filename(file)

                print(f"Processing uploaded file: {file} -> {newfile}")
                filepath = os.path.join(upload_session_dir, newfile)
                filepaths.append(filepath)

                if check_gff(filepath):
                    dict_strains_gff[basename]=1
                

            
            if file.endswith(".fasta"):
                basename1 = Path(original_name).stem
                basename = Path(basename1).stem
                dict_strains[basename]=1

                newfile = sanitize_filename(file)

                print(f"Processing uploaded file: {file} -> {newfile}")
                filepath = os.path.join(upload_session_dir, newfile)
                filepaths.append(filepath)

                print("filepath: "+ filepath)
                print("basename: " + basename + " " + basename1)

                if check_fasta(filepath):
                    dict_strains_fasta[basename]=1

        for basename in dict_strains:
            if basename in dict_strains_fasta and basename in dict_strains_gff:
                valid_genome_count += 1
                rows.append({
                            "File name": basename,
                            "Valid": "✅",
                            "Fasta": "ok",
                            "GFF": "ok",
                            })
            elif basename in dict_strains_fasta and basename not in dict_strains_gff:
                rows.append({
                            "File name": basename,
                            "Valid": "❌",
                            "Fasta": "ok",
                            "GFF": "not ok",
                            })
            elif basename not in dict_strains_fasta and basename in dict_strains_gff:
                rows.append({
                            "File name": basename,
                            "Valid": "❌",
                            "Fasta": "not ok",
                            "GFF": "ok",
                            })
            else:
                rows.append({
                            "File name": basename,
                            "Valid": "❌",
                            })
            print(basename)

        df = pd.DataFrame(rows)
        df.to_csv(f"{session_dir}/{session}/summary_upload.csv", sep="\t", index=False)

        grid = dag.AgGrid(
            rowData=df.to_dict("records"),
            columnDefs=[
                {
                    "headerName": col,
                    "field": col,
                    "sortable": True,
                    "filter": True,
                }
                for col in df.columns
            ],
            defaultColDef={
                "resizable": True,
                "minWidth": 120,
            },
            dashGridOptions={
                "pagination": True,
                "paginationPageSize": 10,
            },
            style={"height": "420px", "width": "100%"},
        )

        go_button = html.Div(
            style={"marginTop": "20px"},
            children=[
                html.H5("Step 3/3: Once you have verified that all the genomes you want are listed in the table above, you can submit them to the analysis pipeline"),
                html.Button(
                    f"Send data to the pipeline ({valid_genome_count} valid genomes)",
                    id="go-button",
                    style={"display": "block", "backgroundColor": "#1E90FF", "color": "white"},
                    n_clicks=0
                ),
                
            ]
        )
        divs = [html.H4("Upload validation summary"), grid]

        if valid_genome_count >= MIN_VALID_GENOMES:
            divs.append(go_button)
            divs.append(dcc.Input(id="valid_list", type="hidden", value=""))
            divs.append(dcc.Input(id="session_id", type="hidden", value=str(session)))
        return html.Div(divs)


    #######################################################################
    # check fasta during upload
    #######################################################################
    # @du.callback(
    #     Output("output-area3", "children", allow_duplicate=True),
    #     id='upload-gff-fasta'
    # )
    # def handle_upload(filenames):
        
    #     for file in filenames:

    #         if file.endswith('.fasta.gz'):

    #             if not control_fasta_gz(file):
    #                 os.remove(file)
    #                 return "Invalid fasta.gz file"

    #         elif file.endswith('.gff'):
    #             # control GFF
    #             pass

    # def control_fasta_gz(fasta_file):
    #     try:
    #         number_of_sequences = 0

    #         with gzip.open(fasta_file, "rt") as handle:
    #             for record in SeqIO.parse(handle, "fasta"):

    #                 number_of_sequences += 1
    #                 seq = str(record.seq).upper()

    #                 if len(seq) == 0:
    #                     return False

    #                 #if not set(seq).issubset(caracteres_valides):
    #                 #    return False

    #         return number_of_sequences > 0

    #     except Exception:
    #         return False


    #######################################################################
    # check fasta after upload
    #######################################################################
    @app.callback(
        Output("output-area3", "children", allow_duplicate=True),
        Input("check-status-button","n_clicks"),
        State("session", "data"),
        State("upload-counts", "data"),
        prevent_initial_call=True,
        background=True
    )
    def refresh_table(n_clicks, session, upload_counts):

        if not validate_session_id(session):
            return html.Div("Error: Invalid session."+session)
        
        print("counts: " + str(upload_counts))

        filepaths = []

        session_genomes_dir = f"{session_dir}/{session}/genomes/genomes"
        os.makedirs(session_genomes_dir, exist_ok=True)

        rows = []
        valid_genome_count = 0
        
        dict_strains = {}

        upload_session_dir = f"{UPLOAD_DIR}/{session}"
        #if not os.path.isdir(upload_session_dir):
        #    return html.Div("Error: Upload directory not found.")

        for file in os.listdir(upload_session_dir):


            original_name = os.path.basename(file)
            if file.endswith(".gb") or file.endswith(".gbk") or file.endswith(".gbff") or file.endswith(".genbank"):
                newfile = sanitize_filename(file)

                print(f"Processing uploaded file: {file} -> {newfile}")
                filepath = os.path.join(upload_session_dir, newfile)
                filepaths.append(filepath)

                
                with open(os.path.join(upload_session_dir, file)) as infile, open(os.path.join(upload_session_dir, newfile+".2"), "w") as outfile:
                    for line in infile:
                        outfile.write(fix_locus_line(line))
                
                os.rename(os.path.join(upload_session_dir, newfile+".2"), filepath)
                original_name = os.path.basename(filepath)

                if file != newfile:
                    os.remove(os.path.join(upload_session_dir, file))

                # skip if file already in table
                if any(r["Stored file"] == original_name for r in rows):
                    continue

                try:

                    records = list(SeqIO.parse(filepath, "genbank"))

                    if not records:
                        raise ValueError("No GenBank records found")

                    contigs = len(records)
                    genome_size = sum(len(r.seq) for r in records)
                    country = source_metadata_from_records(records).get("Country", "")

                    genes = sum(1 for r in records for f in r.features if f.type == "gene")
                    cds = sum(1 for r in records for f in r.features if f.type == "CDS")

                    if cds < 10:
                        rows.append({
                            "File name": original_name,
                            "Valid": "❌",
                            "Error": "Genome is not annotated",
                            "Country": None,
                            "Number of contigs": None,
                            "Genome size (bp)": None,
                            "CDS": None,
                            "Stored file": None,
                            })
                        continue
                    
                    # Check for locus_tag or protein_id identifiers
                    has_identifiers, identifier_error = has_valid_gene_identifiers(records)
                    if not has_identifiers:
                        rows.append({
                            "File name": original_name,
                            "Valid": "❌",
                            "Error": identifier_error,
                            "Country": None,
                            "Number of contigs": None,
                            "Genome size (bp)": None,
                            "CDS": None,
                            "Stored file": None,
                            })
                        continue
                    
                    rows.append({
                        "File name": original_name,
                        "Valid": "✅",
                        "Error": "",
                        "Country": country,
                        "Number of contigs": contigs,
                        "Genome size (bp)": genome_size,
                        "CDS": cds,
                        "Stored file": original_name,
                    })

                    valid_genome_count += 1

                except Exception as e:
                    rows.append({
                        "File name": original_name,
                        "Valid": "❌",
                        "Error": str(e),
                        "Country": None,
                        "Number of contigs": None,
                        "Genome size (bp)": None,
                        "CDS": None,
                        "Stored file": None,
                    })

        

        df = pd.DataFrame(rows)
        df.to_csv(f"{session_dir}/{session}/summary_upload.csv", sep="\t", index=False)
        

        grid = dag.AgGrid(
            rowData=df.to_dict("records"),
            columnDefs=[
                {
                    "headerName": col,
                    "field": col,
                    "sortable": True,
                    "filter": True,
                }
                for col in df.columns
            ],
            defaultColDef={
                "resizable": True,
                "minWidth": 120,
            },
            dashGridOptions={
                "pagination": True,
                "paginationPageSize": 10,
            },
            style={"height": "420px", "width": "100%"},
        )

        go_button = html.Div(
            style={"marginTop": "20px"},
            children=[
                html.H5("Step 3/3: Once you have verified that all the genomes you want are listed in the table above, you can submit them to the analysis pipeline"),
                html.Button(
                    f"Send data to the pipeline ({valid_genome_count} valid genomes)",
                    id="go-button",
                    style={"display": "block", "backgroundColor": "#1E90FF", "color": "white"},
                    n_clicks=0
                ),
                
            ]
        )
        divs = [html.H4("Upload validation summary"), grid]

        # count the number of files in the upload directory
        nb_uploaded_files = len(os.listdir(UPLOAD_DIR + "/" + session))  
        nb_rows = len(rows)

        if valid_genome_count >= MIN_VALID_GENOMES:

            if nb_uploaded_files != nb_rows:
                return html.Div(divs), {"display": "block","backgroundColor": "#1E90FF","color": "white"}
            else:
                divs.append(go_button)
                divs.append(dcc.Input(id="valid_list", type="hidden", value=""))
                divs.append(dcc.Input(id="session_id", type="hidden", value=str(session)))
        #return html.Div(divs), {"display": "block","backgroundColor": "#1E90FF","color": "white"} if valid_genome_count >= MIN_VALID_GENOMES else {"display": "block","backgroundColor": "#1E90FF","color": "white"}
        return html.Div(divs)


from dash import clientside_callback

clientside_callback(
    """
    function(session_id) {
        if (session_id) {
            session_id = String(session_id).replace(/^"+|"+$/g, '');
            window.sessionStorage.setItem("session", session_id);
            console.log("SYNC SESSION =", session_id);
        }
        return "";
    }
    """,
    Output("upload-status", "children"),
    Input("session", "data")
)

