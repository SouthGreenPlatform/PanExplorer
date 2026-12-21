# app.py — Application Dash unique + authentification SQLite + mode "session-only"
import os
import io
import base64
import sqlite3
import secrets
import logging
import uuid
from datetime import datetime, time, timedelta
from functools import wraps, lru_cache
from typing import Tuple, Optional, List, Dict, Any
import time as time_module

PANEXPLORER_DEBUG = os.environ.get("PANEXPLORER_DEBUG", "0") == "1"
def dprint(*args, **kwargs):
    """Debug print, silent in production (export PANEXPLORER_DEBUG=1 to enable)."""
    if PANEXPLORER_DEBUG:
        print(*args, **kwargs)

from werkzeug.utils import secure_filename

from flask import Flask, render_template_string, request, redirect, flash, jsonify
from flask_login import LoginManager, UserMixin, login_user, logout_user, current_user, login_required
from werkzeug.security import generate_password_hash, check_password_hash

import dash
from dash import html, dcc, Input, Output, State, Patch, callback_context, DiskcacheManager, ctx, no_update, ALL
import dash_bootstrap_components as dbc
import dash_leaflet as dl

# --- Export SVG pour toutes les figures Plotly (bouton appareil photo de la modebar) ---
# dcc.Graph est remplacé par un wrapper qui ajoute toImageButtonOptions au config.
# Un toImageButtonOptions défini localement sur un graphe garde la priorité (ex. {"format": "png"}
# pour une très grosse heatmap).
_ORIGINAL_DCC_GRAPH = dcc.Graph

def _graph_with_svg_export(*args, **kwargs):
    config = dict(kwargs.pop("config", None) or {})
    graph_id = kwargs.get("id", args[0] if args else None)
    image_opts = {
        "format": "svg",
        "filename": graph_id if isinstance(graph_id, str) else "panexplorer_figure",
    }
    image_opts.update(config.get("toImageButtonOptions") or {})
    config["toImageButtonOptions"] = image_opts
    config.setdefault("displaylogo", False)
    return _ORIGINAL_DCC_GRAPH(*args, config=config, **kwargs)

dcc.Graph = _graph_with_svg_export

import diskcache

import pandas as pd
import yaml
import json

import random
import re
import shutil
import base64
import glob
import struct

import numpy as np

import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots

from dash.dependencies import Output, Input
from dash.exceptions import PreventUpdate

import folium
import folium.plugins

import subprocess

import dash_bio as dash_bio

import sys
sys.path.insert(0, "plotly-upset")

import plotly_upset
from plotly_upset.plotting import plot_upset

import submit_genomes
import homepage

import xml.etree.ElementTree as ET

from countryinfo import CountryInfo

from draw_haplotype_network import plot_haplotype_network
from clustering_PAV import analyze_pav_matrix
from clustering_PAV import r_hclust, r_merge_rotate, r_merge_leaf_order

# Genome tree of the gene PAV: same method as the PanExplorer workflow (R/heatmap.R,
# dist(method="manhattan") + hclust(method="ward.D")), so that the tree follows the order of the
# genomes in the matrix (1.Orthologs_Cluster.txt)
GENES_TREE_HCLUST_METHOD = "ward.D"
GENES_TREE_METRIC = "cityblock"
# One distance for the tree, the clusters and the ordination: on a 0/1 matrix, sqrt(Manhattan) is the
# Euclidean distance, so the ordination is exactly a PCA of the presence/absence matrix
GENES_ORDINATION_TITLE = "PCA of the gene presence/absence matrix"
SEGMENTS_ORDINATION_TITLE = "PCA of the segment presence/absence matrix"
PCA_AXIS_LABELS = {"PCoA1": "PC1", "PCoA2": "PC2"}


# Configure logging
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

cache = diskcache.Cache("./cache")
long_callback_manager = DiskcacheManager(cache)

cog_labels = {
    "J": "Translation, ribosomal structure and biogenesis",
    "K": "Transcription",
    "A": "RNA processing and modification",
    "B": "Chromatin structure and dynamics",
    "L": "Replication, recombination and repair",
    "D": "Cell cycle control, cell division, chromosome partitioning",
    "V": "Defense mechanisms",
    "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones",
    "C": "Energy production and conversion",
    "E": "Amino acid transport and metabolism",
    "F": "Nucleotide transport and metabolism",
    "G": "Carbohydrate transport and metabolism",
    "H": "Coenzyme transport and metabolism",
    "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only",
    "S": "Function unknown",
    "Y": "Nuclear structure",
    "Z": "Cytoskeleton",
    "W": "Extracellular structures",
    "X": "Mobilome: prophages, transposons"
}

def _gfa_node_id(segment_name):
    """GFA node ID of a segment name of node_pav.tsv / the segments heatmap.

    generateNodePAVfromGFA.pl names segments "<rank>_<GFA node ID>" (e.g. "1_180654"):
    odgi / Bandage need the GFA node ID only ("180654"). A plain ID is returned unchanged.
    """
    name = str(segment_name).strip()
    rank, sep, node = name.rpartition("_")
    if sep and node.isdigit():
        return node
    return name


def get_image_dimensions(path: str) -> Tuple[float, float]:
    """Get image dimensions without external dependencies."""
    width, height = 800, 600
    try:
        if path.endswith('.png'):
            with open(path, 'rb') as f:
                head = f.read(24)
                if len(head) == 24 and head.startswith(b'\211PNG\r\n\032\n'):
                    width, height = struct.unpack('>ii', head[16:24])
        elif path.endswith('.svg') or path.endswith('svg'):
            tree = ET.parse(path)
            root = tree.getroot()
            w_str = root.attrib.get('width', '')
            h_str = root.attrib.get('height', '')
            if not w_str or not h_str:
                viewbox = root.attrib.get('viewBox', '').split()
                if len(viewbox) == 4:
                    width = float(viewbox[2])
                    height = float(viewbox[3])
            else:
                width = float(w_str.replace('px', '').replace('pt', ''))
                height = float(h_str.replace('px', '').replace('pt', ''))
    except Exception as e:
        logger.warning("Could not determine image dimensions for %s: %s", path, e)
    return width, height


def validate_fasta_input(raw_text: str) -> Tuple[bool, str, str, str]:
    """Validate FASTA input and return (is_valid, processed_text, error_msg, seq_type)."""
    max_len = 200000
    if not raw_text or not raw_text.strip():
        return False, "", "FASTA input is empty.", ""

    lines = [line.strip() for line in raw_text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        return False, "", "FASTA must start with a header line beginning with '>'", ""

    # Include U for RNA, and standard ambiguity codes
    valid_chars = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*-")
    # Core nucleotides used to calculate if the sequence is mostly DNA/RNA
    core_nucleotides = set("ACGTUN-") 
    
    total_len = 0
    nucleotide_count = 0
    cleaned_lines = []

    for line in lines:
        if line.startswith(">"):
            cleaned_lines.append(line)
            continue

        cleaned = re.sub(r"\s+", "", line).upper()
        if not cleaned:
            continue

        for ch in cleaned:
            if ch not in valid_chars:
                return False, "", f"Invalid character in FASTA: '{ch}'", ""
            if ch in core_nucleotides:
                nucleotide_count += 1

        total_len += len(cleaned)
        cleaned_lines.append(cleaned)

    if total_len < 20:
        return False, "", "FASTA sequence is too short (min 20 bp/aa).", ""

    if total_len > max_len:
        return False, "", f"FASTA sequence is too long (max {max_len} bp/aa).", ""

    # Threshold-based detection: If > 85% of chars are standard DNA/RNA bases, call it DNA.
    # This prevents proteins composed of ambiguous DNA letters from being misclassified.
    seq_type = "dna" if (nucleotide_count / total_len) > 0.85 else "protein"
    
    # Reconstruct the cleaned FASTA text safely
    processed_text = "\n".join(cleaned_lines) + "\n"
    
    return True, processed_text, "", seq_type

# Optional: ag-grid (used in original app). If absent, fallback to html table.
try:
    import dash_ag_grid as dag
    AGGRID_AVAILABLE = True
except Exception:
    AGGRID_AVAILABLE = False

colors = ["#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", '#19D3F3', '#FF6692', '#B6E880', '#FF97FF', '#FECB52', '#800080', '#008080', '#C0C0C0', '#808080']


def natural_key(value):
    """Sort key: 'Pop_2' < 'Pop_10', 2 < 10."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(value))]


def is_missing_category(value):
    return str(value) in ("none", "None", "nan", "NaN", "") or value is None


def category_color_map(values):
    """Same colors everywhere (trees, PCoA, PCA, maps, haplotype networks):
    the categories, sorted in natural order, take the colors of the global list in that order."""
    cats = sorted({str(v) for v in values if not is_missing_category(v)}, key=natural_key)
    return {c: colors[i % len(colors)] for i, c in enumerate(cats)}


def population_color_map(values):
    """sNMF populations: Pop_N always gets the N-th color, whatever the populations present."""
    cmap = {}
    others = []
    for v in {str(v) for v in values if not is_missing_category(v)}:
        m = re.match(r"^Pop_(\d+)$", v)
        if m:
            cmap[v] = colors[(int(m.group(1)) - 1) % len(colors)]
        else:
            others.append(v)
    for v in sorted(others, key=natural_key):
        cmap[v] = "#7f7f7f"
    return cmap


def clean_country(value):
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return value
    return str(value).split(":", 1)[0].strip()


def _year_text(value):
    """2019.0 / 2019 / '2019.0' -> '2019' ; other values (e.g. '2018/2019') unchanged ; NaN kept."""
    if value is None:
        return value
    if isinstance(value, float):
        if np.isnan(value):
            return value
        return str(int(value)) if value.is_integer() else str(value)
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    text = str(value).strip()
    if re.fullmatch(r"-?\d+\.0+", text):
        return text.split(".", 1)[0]
    return text


def fix_metadata_years(df):
    """pandas reads a year column with empty cells as float (2019.0): years are shown as text ('2019')
    in every metadata table read by the application (columns whose name contains 'year')."""
    try:
        for col in df.columns:
            if "year" in str(col).lower():
                df[col] = df[col].map(_year_text).astype(object)
    except Exception as e:
        logger.warning(f"fix_metadata_years: {e}")
    return df


MAP_MODE_COUNTRY = "country"
MAP_MODE_GPS = "gps"


def _float_or_none(value):
    try:
        if value is None:
            return None
        v = float(str(value).strip())
        return None if np.isnan(v) else v
    except (TypeError, ValueError):
        return None


def genome_gps(row):
    """(lat, lon) of a genome from the Latitude / Longitude columns of metadata.xls
    (or the old 'GPS_coordinates' column 'lat,lon'), None if missing or invalid."""
    lat, lon = _float_or_none(row.get("Latitude")), _float_or_none(row.get("Longitude"))
    if (lat is None or lon is None) and row.get("GPS_coordinates") is not None:
        parts = str(row.get("GPS_coordinates")).replace(";", ",").split(",")
        if len(parts) == 2:
            lat, lon = _float_or_none(parts[0]), _float_or_none(parts[1])
    if lat is None or lon is None or not (-90 <= lat <= 90) or not (-180 <= lon <= 180):
        return None
    return lat, lon


def has_gps_coordinates(rows):
    return any(genome_gps(r) for r in rows or [])


@lru_cache(maxsize=1024)
def _country_latlng(country):
    try:
        lat, lon = CountryInfo(country).latlng()[:2]
        return float(lat), float(lon)
    except Exception:
        return None


def map_location(row, mode):
    """Where a genome is drawn on the maps: (key, label, lat, lon, exact) or None.
    mode 'gps': GPS coordinates (rounded to 3 decimals, ~100 m) when known, otherwise the centre of the
    country (exact=False) ; mode 'country': centre of the country."""
    country = clean_country(row.get("Country"))
    country = "" if country is None or str(country).lower() in ("", "nan", "none", "unknown") else str(country)
    if mode == MAP_MODE_GPS:
        gps = genome_gps(row)
        if gps:
            lat, lon = round(gps[0], 3), round(gps[1], 3)
            coords = f"{lat:.3f}, {lon:.3f}"
            return f"g:{lat:.3f},{lon:.3f}", (f"{country} ({coords})" if country else coords), lat, lon, True
    if not country:
        return None
    latlng = _country_latlng(country)
    if not latlng:
        return None
    label = country if mode != MAP_MODE_GPS else f"{country} (no GPS coordinates: centre of the country)"
    return "c:" + country, label, latlng[0], latlng[1], mode != MAP_MODE_GPS


def map_mode_control(has_gps, value=None):
    """Radio buttons 'Locate genomes by: Countries / GPS coordinates' (hidden when no GPS coordinates)."""
    return html.Div([
        html.Small("Locate genomes by: ", style={"color": "grey", "marginRight": "6px"}),
        dcc.RadioItems(
            id="map_location_mode",
            options=[{"label": " Countries", "value": MAP_MODE_COUNTRY},
                     {"label": " GPS coordinates", "value": MAP_MODE_GPS}],
            value=value or (MAP_MODE_GPS if has_gps else MAP_MODE_COUNTRY),
            inline=True,
            labelStyle={"marginRight": "14px", "fontSize": "0.9em"},
        ),
    ], id="map_location_mode_container",
        style={"display": "flex", "alignItems": "center", "justifyContent": "center", "marginBottom": "4px"}
        if has_gps else {"display": "none"})

# Constants
METADATA_PREVIEW_ROWS = 500
DEFAULT_COLORS = colors
MAX_LEGACY_SESSION_LENGTH = 12

tabs_styles = {
    'height': '46px',
    'borderBottom': '1px solid #E5E7EB',
    'marginBottom': '14px'
}
# ---- lower tabs (types of views and analyses): light underlined style ----
tab_style = {
    'border': 'none',
    'borderBottom': '3px solid transparent',
    'padding': '8px 16px',
    'fontWeight': '600',
    'fontSize': '14px',
    'backgroundColor': 'transparent',
    'color': '#6B7280'
}

tab_selected_style = {
    'border': 'none',
    'borderBottom': '3px solid #3B82F6',
    'padding': '8px 16px',
    'fontSize': '14px',
    'backgroundColor': 'transparent',
    'color': '#111827',
    'fontWeight': '700'
}

# ---- upper tabs (types of markers: genes, segments, SNPs, ...): "folder" tabs, filled when selected ----
marker_tabs_styles = {
    'height': 'auto',
    'borderBottom': '3px solid #9CA3AF',
    'marginBottom': '18px'
}

marker_tab_style = {
    'border': '1px solid #D1D5DB',
    'borderBottom': 'none',
    'borderRadius': '10px 10px 0 0',
    'padding': '8px 18px',
    'marginRight': '4px',
    'fontWeight': '600',
    'fontSize': '13px',
    'letterSpacing': '0.3px',
    'backgroundColor': '#F3F4F6',
    'color': '#374151'
}

marker_tab_selected_style = {
    'border': '1px solid #9CA3AF',
    'borderTop': '3px solid #4B5563',
    'borderBottom': 'none',
    'borderRadius': '10px 10px 0 0',
    'padding': '8px 18px',
    'marginRight': '4px',
    'fontWeight': '700',
    'fontSize': '13px',
    'letterSpacing': '0.3px',
    'backgroundColor': '#D1D5DB',
    'color': '#111827',
    'boxShadow': '0 -2px 6px rgba(0,0,0,.12)'
}

layout_config = {
#    "labels": {"display": False},
    "innerRadius": 365,
    "outerRadius": 370,
    "cornerRadius": 4,
    "labels": {
        "size": 22,
        "color": "#4d4d4d",
        "outerRadius": 100
    },
    "ticks": {
        "color": "#4d4d4d",
        "labelColor": "#4d4d4d",
        "spacing": 10000,
        "labelSuffix": "Mb",
        "labelDenominator": 1000000,
        "labelSize": 12,
    },
    "legend": {
        "title": "Legend",
    }
}

stack_config = {
    "innerRadius": 0.7,
    "outerRadius": 1,
    "thickness": 2,
    "margin": 800000,
    "direction": "out",
    "color": {"name": "color"},
    "strokeWidth": 0,
}

columnDefs_segments = [
    {"field": "Node", "headerName": "Segment/Node", "filter": "agTextColumnFilter", "pinned": "left"},
    {"field": "Size", "headerName": "Size (bp)", "filter": "agNumberColumnFilter", "type": "numericColumn"},
    {"field": "Type", "headerName": "Type", "filter": "agTextColumnFilter"},
    {"field": "Nb_genomes", "headerName": "Nb of genomes", "filter": "agNumberColumnFilter", "type": "numericColumn"},
    {"field": "Start", "headerName": "Start on reference", "filter": "agNumberColumnFilter", "type": "numericColumn"},
    {"field": "End", "headerName": "End on reference", "filter": "agNumberColumnFilter", "type": "numericColumn"},
    {"field": "Strand", "headerName": "Strand on reference", "filter": "agTextColumnFilter"},
    {"field": "Genomes", "headerName": "Present in (strain-specific)", "filter": "agTextColumnFilter", "flex": 1},
]

columnDefs_pangwas_segments = [
    {"field": "Node", "headerName": "Segment/Node", "filter": "agTextColumnFilter", "pinned": "left", "width": 140},
    {"field": "Chrom", "headerName": "Chrom", "filter": "agTextColumnFilter", "width": 100},
    {"field": "Start", "headerName": "Start on reference", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 140},
    {"field": "End", "headerName": "End on reference", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 140},
    {"field": "Size", "headerName": "Size (bp)", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 110},
    {"field": "Odds_ratio", "filter": "agNumberColumnFilter", "width": 120},
    {"field": "Naive_p", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Bonferroni_p", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Benjamini_H_p", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Number_pos_present_in", "headerName": "Group: present", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Number_pos_not_present_in", "headerName": "Group: absent", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Number_neg_present_in", "headerName": "Others: present", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Number_neg_not_present_in", "headerName": "Others: absent", "filter": "agNumberColumnFilter", "width": 130},
    {"field": "Pattern", "headerName": "PAV pattern", "filter": "agTextColumnFilter", "width": 120},
    {"field": "Segments_with_pattern", "headerName": "Segments with this pattern", "filter": "agNumberColumnFilter", "width": 170},
]

columnDefs_snps = [
    {"field": "SNP", "headerName": "SNP", "filter": "agTextColumnFilter", "pinned": "left", "width": 150},
    {"field": "Chrom", "headerName": "Chrom", "filter": "agTextColumnFilter", "width": 110},
    {"field": "Position", "headerName": "Position", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 120},
    {"field": "Variation", "headerName": "Variation (Ref/Alt)", "filter": "agTextColumnFilter", "width": 150},
    {"field": "Type", "headerName": "Type", "filter": "agTextColumnFilter", "width": 130},
    {"field": "MAF", "headerName": "MAF", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 100},
    {"field": "Nb_alt", "headerName": "Nb genomes with Alt", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 160},
    {"field": "Nb_missing", "headerName": "Missing", "filter": "agNumberColumnFilter", "type": "numericColumn", "width": 100},
    {"field": "Minor_allele_in", "headerName": "Minor allele carried by", "filter": "agTextColumnFilter", "flex": 1, "minWidth": 250},
]

highlight_config1 = {
    "innerRadius": 330,
    "outerRadius": 350,
    "color": "#20A277",
}
highlight_config2 = {
    "innerRadius": 300,
    "outerRadius": 320,
    "color": "#4be950",
}
highlight_config3 = {
    "innerRadius": 260,
    "outerRadius": 280,
    "color": "red",
}
highlight_config4 = {
    "innerRadius": 230,
    "outerRadius": 250,
    "color": "purple",
}
columnDefs = [
    {
        "field": "Strain name",
        "headerName": "Strain name",
        "checkboxSelection": True,
        "headerCheckboxSelection": True,
        "headerCheckboxSelectionFilteredOnly": True,
        "filter": "agTextColumnFilter",
        "pinned": "left",
        "flex": 2,
        "minWidth": 250
    },
    # secondary selection: genomes of the group to compare to the other selected genomes
    # (search for group-specific clusters / pan-GWAS). Editable only if the genome is selected.
    {
        "field": "Group",
        "headerName": "Compared group",
        # custom renderer (assets/group_checkbox.js): the click does not toggle the row selection
        "cellRenderer": "GroupCheckbox",
        "pinned": "left",
        "width": 150,
        "filter": False,
        "headerTooltip": "Tick the genomes to compare to the rest of the selected genomes (only possible for selected genomes)",
    },
    # reference genome for the projections (circos, segments...): one radio button per genome
    {
        "field": "Reference",
        "headerName": "Reference",
        "cellRenderer": "ReferenceRadio",   # assets/reference_radio.js
        "pinned": "left",
        "width": 115,
        "filter": False,
        "headerTooltip": "Reference genome used for the projections (by default, the genome with the fewest chromosomes/contigs)",
    },
    {"field": "Nb_sequences", "headerName": "Chromosomes / contigs", "filter": "agNumberColumnFilter", "width": 170,
     "headerTooltip": "Number of sequences (chromosomes, plasmids, scaffolds, contigs) of the assembly"},
    {"field": "Genome_size_Mb", "headerName": "Genome size (Mb)", "filter": "agNumberColumnFilter", "width": 150},
    {"field": "Country", "headerName": "Country", "filter": "agTextColumnFilter", "flex": 1, "minWidth": 120},
    {"field": "Continent", "headerName": "Continent", "filter": "agTextColumnFilter", "flex": 1, "minWidth": 120},
    {"field": "Organism", "headerName": "Organism", "filter": "agTextColumnFilter", "flex": 2, "minWidth": 200}
]

columnDefs2 = [
    {"field": "ID", "headerName": "Locus", "width": 170, "filter": "agTextColumnFilter", "pinned": "left",
     "checkboxSelection": True, "headerCheckboxSelection": True, "headerCheckboxSelectionFilteredOnly": True},
    {"field": "Repeat", "headerName": "Repeat unit", "width": 200, "filter": "agTextColumnFilter"},
    {"field": "Nb_alleles", "headerName": "Nb alleles", "width": 120, "filter": "agNumberColumnFilter"},
    {"field": "Min_repeats", "headerName": "Min repeats", "width": 130, "filter": "agNumberColumnFilter"},
    {"field": "Max_repeats", "headerName": "Max repeats", "width": 130, "filter": "agNumberColumnFilter"},
    {"field": "HGDI", "headerName": "Diversity (HGDI)", "width": 150, "filter": "agNumberColumnFilter"},
    {"field": "Flanking", "width": 600, "filter": "agTextColumnFilter"},
]


VNTR_CIRCOS_COLORS = {"all": "#10B981", "selected": "red", "search": "#2563EB"}

columnDefs4 = [
    {"field": "Species","width": 400},
    {"field": "Genes","width": 400},
    {"field": "Product","width": 400},
]
columnDefs5 = [
    {"field": "ClutserID","width": 200},
    {"field": "COG term","width": 400},
    {"field": "Product","width": 200},
    {"field": "type","width": 200},
    {"field": "sum","width": 100},
]

columnDefs6 = [
    {"field": "strain", "flex": 2, "minWidth": 120},
    {"field": "HierarchicalClustering", "headerName": "Cluster", "flex": 1, "minWidth": 80},
]

columnDefs7 = [
    {"field": "Gene","width": 100},
    {"field": "Odds_ratio","width": 200},
    {"field": "Naive_p","width": 200},
    {"field": "Bonferroni_p","width": 200},
    {"field": "Number_pos_present_in","width": 200},
    {"field": "Number_neg_present_in","width": 200},
    {"field": "Number_pos_not_present_in","width": 200},
    {"field": "Number_neg_not_present_in","width": 200}
]
data = ""


# ---------- Config ----------
DB_PATH = "example_auth.db"
CONFIG_YAML = "panexplorer_config.yaml"

#session = random.randint(1, 9000000)

with open(CONFIG_YAML, "r") as f:
    conf = yaml.safe_load(f)

plink_exe = conf.get("plink_exe") or "plink"
plink2_exe = conf.get("plink2_exe") or "plink2"
snmf_exe = conf.get("snmf_exe") or "sNMF"
vcf2geno_exe = conf.get("vcf2geno_exe") or "vcf2geno"
scoary_exe = conf.get("scoary_exe") or "scoary2"
SECRET_KEY = conf.get("secret_key") or secrets.token_hex(32) or secrets.token_hex(32)
WEB_URL = conf.get("web_url") or "localhost:8050"
tmp_dir = conf.get("tmp_dir") or "tmp"
# sizes proposed for the minimal size of the segments (tab Segments), same list as generateNodePAVfromGFA.pl
SEGMENTS_MIN_LENGTH_STEPS = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]
SEGMENTS_MIN_LENGTH_DEFAULT = 100   # bp, default value of the slider

# ---------- DB helpers ----------
def init_db():
    need_create = not os.path.exists(DB_PATH)
    with sqlite3.connect(DB_PATH) as conn:
        c = conn.cursor()
        if need_create:
            c.execute("""
                CREATE TABLE IF NOT EXISTS users (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    username TEXT UNIQUE NOT NULL,
                    password_hash TEXT NOT NULL
                )
            """)
            c.execute("""
                CREATE TABLE IF NOT EXISTS projects (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    title TEXT NOT NULL,
                    path TEXT NOT NULL,
                    is_public INTEGER NOT NULL DEFAULT 1,
                    owner_id INTEGER,
                    session_code TEXT,
                    session_expiration TEXT,
                    FOREIGN KEY(owner_id) REFERENCES users(id)
                )
            """)
        conn.commit()


def query_db(query, args=(), one=False):
    with sqlite3.connect(DB_PATH) as conn:
        cur = conn.execute(query, args)
        rows = cur.fetchall()
    return (rows[0] if rows else None) if one else rows

def execute_db(query, args=()):
    with sqlite3.connect(DB_PATH) as conn:
        conn.execute(query, args)
        conn.commit()

# ---------- Login Rate Limiting ----------
login_attempts = {}  # {username: [(timestamp, success), ...]}
MAX_LOGIN_ATTEMPTS = 5
LOGIN_ATTEMPT_WINDOW = 900  # 15 minutes in seconds
LOCKOUT_DURATION = 1800  # 30 minutes in seconds

def validate_username(username):
    """Validate username format and length."""
    if not username or not isinstance(username, str):
        return False
    if len(username) < 3 or len(username) > 64:
        return False
    # Only alphanumeric, underscore, hyphen
    return bool(re.match(r'^[a-zA-Z0-9_-]+$', username))

def check_rate_limit(username):
    """Check if user has exceeded login attempt limit."""
    now = time_module.time()
    
    if username not in login_attempts:
        login_attempts[username] = []
    
    # Clean old attempts outside the window
    login_attempts[username] = [
        (ts, success) for ts, success in login_attempts[username]
        if now - ts < LOGIN_ATTEMPT_WINDOW
    ]
    
    # Check for lockout (multiple failed attempts)
    recent_failures = [ts for ts, success in login_attempts[username] if not success]
    if len(recent_failures) >= MAX_LOGIN_ATTEMPTS:
        # Check if user is in lockout period
        if now - recent_failures[-1] < LOCKOUT_DURATION:
            return False, "Too many login attempts. Try again later."
        else:
            # Lockout period expired – clear old failures so user can retry
            login_attempts[username] = []
    
    return True, ""

def record_login_attempt(username, success):
    """Record a login attempt."""
    if username not in login_attempts:
        login_attempts[username] = []
    login_attempts[username].append((time_module.time(), success))

# ---------- Sync projects (from YAML folder list) ----------
def sync_projects_from_yaml():
    if not os.path.exists(CONFIG_YAML):
        print("panexplorer_config.yaml not found.")
        return
    with open(CONFIG_YAML, "r") as f:
        conf = yaml.safe_load(f)
    data_dir = conf.get("data_dir") or conf.get("directory") or "data"
    if not os.path.isdir(data_dir):
        print(f"data_dir {data_dir} not found. Check panexplorer_config.yaml")
        return
    subdirs = [f.name for f in os.scandir(data_dir) if f.is_dir()]
    # optionally filter numeric folders (like in original)
    # subdirs = [d for d in subdirs if not d[0].isdigit()]
    #execute_db("INSERT INTO projects (title, path, session_code) VALUES (?, ?, ?)", ('3038197835880205192092415', '/mnt/c/Users/dereeper/Documents/formation_python_scientifique_2022/dash/data/3038197835880205192092415', '3038197835880205192092415'))
    for sub in subdirs:
        path = os.path.join(data_dir, sub)
        exists = query_db("SELECT id FROM projects WHERE path = ?", (path,), one=True)
        if not exists:
            execute_db("INSERT INTO projects (title, path, is_public) VALUES (?, ?, ?)", (sub, path, 1))
            print("Add project:", sub, path)

# ---------- Flask + Login ----------
server = Flask(__name__)
# gzip compression of the JSON responses (tables, figures): large gain over the network
try:
    from flask_compress import Compress
    Compress(server)
except ImportError:
    print("flask-compress not installed: responses are not compressed (pip install flask-compress)")
server.secret_key = SECRET_KEY
server.config['MAX_CONTENT_LENGTH'] = 500 * 1024 * 1024  # 500 MB
server.config['PERMANENT_SESSION_LIFETIME'] = timedelta(hours=24)
server.config['SESSION_COOKIE_SECURE'] = True  # Only send over HTTPS
server.config['SESSION_COOKIE_HTTPONLY'] = True  # No JavaScript access
server.config['SESSION_COOKIE_SAMESITE'] = 'Lax'  # CSRF protection

login_manager = LoginManager()
login_manager.init_app(server)
login_manager.login_view = "login"

class User(UserMixin):
    def __init__(self, id_, username):
        self.id = str(id_)
        self.username = username

@login_manager.user_loader
def load_user(user_id):
    r = query_db("SELECT id, username FROM users WHERE id = ?", (int(user_id),), one=True)
    if r:
        return User(r[0], r[1])
    return None

LOGIN_PAGE = """
<!doctype html>
<html>
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Login</title>
<style>
body { font-family: Arial, sans-serif; }
.container { max-width: 400px; margin: 50px auto; padding: 20px; border: 1px solid #ccc; border-radius: 5px; }
.messages { color: red; margin-bottom: 20px; }
form { display: flex; flex-direction: column; }
label { margin-bottom: 5px; margin-top: 10px; }
input[type="text"], input[type="password"] { padding: 8px; margin-bottom: 10px; border: 1px solid #ccc; border-radius: 3px; }
input[type="submit"] { padding: 10px; background-color: #007bff; color: white; border: none; border-radius: 3px; cursor: pointer; }
input[type="submit"]:hover { background-color: #0056b3; }
.help-text { font-size: 0.85em; color: #666; margin-top: 15px; }
</style>
</head>
<body>
<div class="container">
<h2>Login</h2>
{% with messages = get_flashed_messages() %}
  {% if messages %}
    <div class="messages">
    {% for m in messages %}
      <p>{{ m }}</p>
    {% endfor %}
    </div>
  {% endif %}
{% endwith %}
<form method="post">
  <label for="username">Username:</label>
  <input type="text" id="username" name="username" required maxlength="64" autocomplete="username">
  
  <label for="password">Password:</label>
  <input type="password" id="password" name="password" required autocomplete="current-password">
  
  <input type="submit" value="Login">
</form>
<p><a href="/">Back to home</a></p>
</div>
</body>
</html>
"""

ALLOWED_EXTENSIONS = {".gbk", ".gbff", ".gb", ".genbank"}

def allowed_file(filename):
    return os.path.splitext(filename)[1].lower() in ALLOWED_EXTENSIONS


def is_likely_genbank(file_stream, max_lines=50):
    """
    Vérifie rapidement si un fichier ressemble à un GenBank.
    Lit uniquement les premières lignes (rapide et safe).
    """

    try:
        # Lire les premières lignes seulement
        file_stream.seek(0)
        head = file_stream.read(4096).decode("utf-8", errors="ignore")
        file_stream.seek(0)

        lines = head.splitlines()

        # On regarde les 50 premières lignes max
        lines = lines[:max_lines]

        # Flags des champs typiques GenBank
        has_locus = False
        has_definition = False
        has_origin = False

        for line in lines:
            line = line.strip()

            if line.startswith("LOCUS"):
                has_locus = True
            elif line.startswith("DEFINITION"):
                has_definition = True
            elif line.startswith("ORIGIN"):
                has_origin = True

        # Critère minimal
        return has_locus and has_definition

    except Exception:
        return False


@server.route("/upload", methods=["POST"])
def upload_file():
    if 'file' not in request.files:
        return jsonify({"error": "No file"}), 400

    f = request.files['file']
    filename = secure_filename(f.filename)

    # check extension
    if not allowed_file(filename):
        return jsonify({"error": "Invalid file type"}), 400
    
    # check genbank content
    if not is_likely_genbank(f.stream):
        return jsonify({"error": "Not a valid GenBank file"}), 400
    
    session = request.form.get("session")

    UPLOAD_DIR = conf.get("upload_dir", "uploads")

    upload_path = os.path.join(UPLOAD_DIR, str(session))
    os.makedirs(upload_path, exist_ok=True)

    filepath = os.path.join(upload_path, filename)
    f.save(filepath)

    return jsonify({"status": "ok", "filename": filename})

@server.route("/login", methods=["GET","POST"])
def login():
    if request.method == "POST":
        username = request.form.get("username", "").strip()
        password = request.form.get("password", "")
        
        # Validate username format
        if not validate_username(username):
            flash("Invalid username format. Use 3-64 alphanumeric characters, underscore, or hyphen.")
            return render_template_string(LOGIN_PAGE)
        
        # Check rate limiting
        allowed, msg = check_rate_limit(username)
        if not allowed:
            flash(msg)
            return render_template_string(LOGIN_PAGE)
        
        # Query user (constant-time comparison)
        r = query_db("SELECT id, username, password_hash FROM users WHERE username = ?", (username,), one=True)
        
        # Always check password (even if user doesn't exist) to prevent user enumeration
        # Use a dummy hash if user not found
        password_hash = r[2] if r else generate_password_hash("dummy_password_that_wont_match")
        password_match = check_password_hash(password_hash, password)
        
        if r and password_match:
            user_obj = User(r[0], r[1])
            login_user(user_obj, remember=False)
            record_login_attempt(username, True)
            return redirect("/")
        
        # Generic error message to prevent user enumeration
        record_login_attempt(username, False)
        flash("Invalid username or password. Please try again.")
    
    return render_template_string(LOGIN_PAGE)

@server.route("/logout")
@login_required
def logout():
    logout_user()
    return redirect("/")

# ---------- Dash App ----------
external_stylesheets = [dbc.themes.FLATLY]
app = dash.Dash(__name__, server=server, external_stylesheets=external_stylesheets, suppress_callback_exceptions=True, background_callback_manager=long_callback_manager)
app.server.config['MAX_CONTENT_LENGTH'] = 500 * 1024 * 1024
app.title = "PanExplorer v2"

# Police custom (Inter) chargee via Google Fonts + squelette HTML de base.
# Le fichier assets/custom.css (charge automatiquement par Dash) gere le reste du theme.
app.index_string = '''
<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>{%title%}</title>
        {%favicon%}
        {%css%}
        <link rel="preconnect" href="https://fonts.googleapis.com">
        <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
        <link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&display=swap" rel="stylesheet">
    </head>
    <body>
        {%app_entry%}
        <footer>
            {%config%}
            {%scripts%}
            {%renderer%}
        </footer>
    </body>
</html>
'''

print("MAX_CONTENT_LENGTH =", app.server.config.get('MAX_CONTENT_LENGTH'))

# IDs used: 'url', 'projets', 'metadata_table', 'project_detail' (keeps similarity with original)
def main_layout():
    

    return html.Div([
        dcc.Location(id="url", refresh=False),

        dbc.Navbar(
            dbc.Container(
                [
                    html.A(
                        html.Img(src="/assets/panexplorer_logo8.png", height="48px"),
                        href="/",
                        style={"textDecoration": "none"},
                    ),
                    dbc.NavbarToggler(id="navbar-toggler", n_clicks=0),
                    dbc.Collapse(
                        html.Div(
                            dbc.Nav(
                                [
                                    dbc.NavItem(dbc.NavLink("Home", href="/", className="nav-item-box", active="exact")),
                                    dbc.NavItem(dbc.NavLink("Browse projects", href="/browse", className="nav-item-box", active="exact")),
                                    dbc.NavItem(dbc.NavLink("Import genomes", href="/submit_genomes", className="nav-item-box", active="exact")),
                                ],
                                navbar=True,
                            ),
                            className="nav-frame",
                        ),
                        id="navbar-collapse",
                        navbar=True,
                        className="ms-4",
                    ),
                ],
                fluid=True,
            ),
            color="white",
            dark=False,
            sticky="top",
        ),

        html.Div(id="page-content")
    ])

app.layout = main_layout()


# Rend la navbar utilisable sur mobile (bouton hamburger)
@app.callback(
    Output("navbar-collapse", "is_open"),
    Input("navbar-toggler", "n_clicks"),
    State("navbar-collapse", "is_open"),
)
def toggle_navbar_collapse(n_clicks, is_open):
    if n_clicks:
        return not is_open
    return is_open





def validate_session_id(session_id):
    """
    Validate that session_id is a valid UUID format or legacy numeric format.
    """
    try:
        uuid.UUID(str(session_id))
        return True
    except (ValueError, AttributeError):
        # Also accept legacy numeric sessions for backward compatibility (bounded length)
        return isinstance(session_id, str) and session_id.isdigit() and len(session_id) <= MAX_LEGACY_SESSION_LENGTH

# Helper: project by session code
def get_project_by_session(code):
    r = query_db("SELECT id, title, path, is_public, owner_id, session_expiration FROM projects WHERE session_code = ?", (code,), one=True)
    if not r:
        return None
    return {"id": r[0], "title": r[1], "path": r[2], "is_public": bool(r[3]), "owner_id": r[4], "session_expiration": r[5]}

# Helper: visible projects for user
def list_visible_projects(user):
    if user is None:
        rows = query_db("SELECT id, title, path, is_public, owner_id FROM projects WHERE is_public = 1 ORDER BY title")
    else:
        rows = query_db("""SELECT id, title, path, is_public, owner_id FROM projects
                           WHERE is_public = 1 OR owner_id = ? ORDER BY title""", (user['id'],))
    return [{"id": r[0], "title": r[1], "path": r[2], "is_public": bool(r[3]), "owner_id": r[4]} for r in rows]


def make_project_options(visible_projects, session_code):
    """Build dropdown options for project selection."""
    if session_code:
        return [{"label": session_code, "value": session_code}]
    return [
        {"label": p["title"] + ("" if p["is_public"] else " (private)"), "value": p["title"]}
        for p in visible_projects
    ]

# Helper: build dropdown options for project selector
def make_project_options(visible_projects, session_code):
    """Return list of option dicts for the project dropdown."""
    if session_code:
        return [{"label": session_code, "value": session_code}]
    return [
        {"label": f"{p['title']}{'(private)' if not p['is_public'] else ''}", "value": p['title']}
        for p in visible_projects
    ]


def build_browse_ui(session_code=None, project=None):
    """Construit l'UI de selection/exploration de projet.
    Utilisee a la fois par la navigation directe (clic sur "Browse projects")
    et par les liens contenant ?session=...&project=..., pour eviter que les
    deux chemins de routage divergent (c'etait la cause du bug qui obligeait
    a recharger la page)."""

    if session_code:
        if validate_session_id(session_code):
            proj = get_project_by_session(session_code)
            if not proj:
                dir = conf["session_dir"] + "/" + session_code
                if os.path.isdir(dir):
                    dprint("exists")
                else:
                    return html.Br(), dbc.Alert(html.P("Session does not exist", className="alert-heading"), color="danger")
        else:
            return html.Br(), dbc.Alert(html.P("Session is not accepted (must be UUID or legacy numeric ID)", className="alert-heading"), color="danger")

    if current_user.is_authenticated:
        user_row = query_db("SELECT id, username FROM users WHERE id = ?", (int(current_user.get_id()),), one=True)

        right_menu = dbc.Button(
                f"Logout ({user_row[1]})",
                href="/logout",
                external_link=True,
                color="secondary",
            )

        user_obj = {"id": user_row[0], "username": user_row[1]}
    else:

        right_menu = dbc.Button(
                f"Login",
                href="/login",
                external_link=True,
                color="primary"

            )
        user_obj = None

    visible = list_visible_projects(user_obj)
    options = make_project_options(visible, session_code)

    default_value = None
    if project:
        default_value = project
    elif options:
        default_value = options[0]["value"]
    else:
        default_value = None

    if os.path.exists(conf["session_dir"]+"/"+str(session_code)+"/1.Orthologs_Cluster.txt") and os.path.getsize(conf["session_dir"]+"/"+str(session_code)+"/1.Orthologs_Cluster.txt") == 0:
        ui = html.Div([
                html.Br(),
                dbc.Alert("Error: The pipeline failed with this dataset.", color="danger")
            ])
    else:
        ui = html.Div([
            html.Div(right_menu, style={"textAlign": "right", "marginTop": "0px", "marginRight": "2px"}),
            html.Div([
                html.Label("Choose a project: "),
                dcc.Dropdown(id="projets", options=options, value=default_value, style={"width": "450px"})
            ], style={"marginBottom": "1rem"}),
            html.Div(id="project-preview"),
            html.Hr(),
            html.Div(id="project-detail-area")  # where full PAV UI would go (graphs, tabs...)
        ], style={"padding": "10px"})

    return ui


def parse_url_search_params(search):
    """Extrait session/project depuis la query string de l'URL (ex: ?session=X&project=Y)."""
    session_code = None
    project = None
    if search:
        import urllib.parse
        params = urllib.parse.parse_qs(search.lstrip("?"))
        session_code = params.get("session", [None])[0]
        project = params.get("project", [None])[0]
    return session_code, project


def _page_header(title, subtitle):
    """Bandeau de titre des pages Browse / Import (styles .pe-page-header dans assets/zzz_theme.css)."""
    return html.Div(
        [html.H1(title, className="pe-page-header-title"),
         html.P(subtitle, className="pe-page-header-text")],
        className="pe-page-header",
    )


# Un SEUL callback gere tout le routage (pathname + search ensemble).
# Avoir deux callbacks separes (l'un sur pathname, l'autre sur search) cree
# une course : changer de page modifie souvent les deux a la fois (ex:
# quitter "/browse?session=X" pour "/submit_genomes" change le pathname ET
# vide le search), et chaque callback ecrit dans le meme Output - celui qui
# repond en second ecrasait l'autre. En les fusionnant, il n'y a plus qu'une
# seule reponse possible par navigation, basee sur l'etat complet de l'URL.
@app.callback(
    Output("page-content", "children"),
    Output("page-content", "className"),
    Input("url", "pathname"),
    Input("url", "search"),
)
def render_page(pathname, search):

    if pathname == "/submit_genomes":
        return html.Div([
            _page_header("Import genomes",
                         "Build a new pangenome: enter your email address, choose the type of genomes, "
                         "then provide accessions or upload your files."),
            submit_genomes.layout,
        ]), "pe-content-wide"

    if pathname == "/browse":
        session_code, project = parse_url_search_params(search)
        return html.Div([
            _page_header("Browse projects",
                         "Choose a project, select the genomes and the reference, then click "
                         "\u201cDisplay graphes\u201d to explore genes, segments, SNPs and repeats."),
            build_browse_ui(session_code, project),
        ]), "pe-content-wide"

    if pathname in (None, "", "/"):
        if search:
            # lien partageable du type "/?session=...&project=..."
            session_code, project = parse_url_search_params(search)
            return build_browse_ui(session_code, project), "pe-content-wide"
        return homepage.layout, ""

    raise PreventUpdate




# Load project metadata and present a table (simplified replacement for big app-pav callbacks)
@app.callback(
    Output("project-preview", "children"),
    Input("projets", "value")
)
def load_project_preview(proj_title):
    if not proj_title:
        return html.Div("Aucun projet sélectionné.")
    row = query_db("SELECT id, title, path, is_public FROM projects WHERE title = ?", (proj_title,), one=True)



    proj = None
    if not row:
        #return html.Div(f"Project not found in database. {proj_title}")
        proj = {"title": proj_title, "path": conf["session_dir"] + "/" + proj_title, "is_public": 0}
    else:
        proj = {"id": row[0], "title": row[1], "path": row[2], "is_public": bool(row[3])}
    path = proj["path"]
    meta_path = os.path.join(path, "metadata.xls")
    if not os.path.exists(meta_path):
        return html.Div([html.H6(proj["title"]), html.P("Aucun metadata.xls dans ce projet.")])
    # read metadata (first 500 rows for safety)
    try:
        df = fix_metadata_years(pd.read_csv(meta_path, sep="\t", nrows=500))
        df["Country"] = (
            df["Country"]
            .fillna("")
            .astype(str)
            .str.split(":", n=1)
            .str[0]
            .str.strip()
        )
        
        
    except Exception as e:
        return html.Div([html.H4(proj["title"]), html.P(f"Error reading metadata: {meta_path}")])
    # Show some info and table (ag-grid if available)
    children = []
    software_name = read_pangenome_software(path)
    software_info = (html.Div([html.B("Pan-genome software: "), software_name], id="pangenome_software_label",
                              style={"fontSize": "0.95em", "marginBottom": "4px"})
                     if software_name else None)

    ##########################################################################
    # geographical map
    ##########################################################################

    df_country = (
        df.groupby("Country")
        .size()
        .reset_index(name="count")
    )
    
    
    df_country["lat"] = df_country["Country"].apply(get_lat)
    df_country["lon"] = df_country["Country"].apply(get_lon)
    df_country = df_country[df_country["lat"].notna()]
    max_strains = df_country["count"].max()
    list_lat = df_country['lat'].tolist()
    markers = []
    panel_map = ""
    project_has_gps = has_gps_coordinates(df.to_dict("records"))
    map_mode_placed = False
    if len(list_lat) > 1 or project_has_gps:
        for _, row in df_country.iterrows():

            radius = 5 + 20 * (row["count"] / max_strains) ** 0.5

            markers.append(
                dl.CircleMarker(
                    center=[row["lat"], row["lon"]],
                    radius=radius,
                    children=[
                        dl.Tooltip(
                            f"{row['Country']}: {row['count']} strains"
                        )
                    ],
                    color="black",
                    fillColor="red",
                    fillOpacity=0.7,
                    weight=1,
                )
            )

        map = dl.Map(
                    id ="map_of_samples",
                    
                    children=[
                        dl.TileLayer(),
                        dl.LayerGroup(markers, id="country-markers")
                    ],
                    center=[20, 0],
                    zoom=3,
                    bounds=compute_map_bounds(df_country["lat"].tolist(), df_country["lon"].tolist()),
                    boundsOptions={"padding": [30, 30]},
                    style={"width": "100%", "height": "100%", "minHeight": "400px", "flex": "1"},
                )
        panel_map = dbc.Col(dbc.Card(
                                                            [
                                                                dbc.CardBody(
                                                                    [
                                                                        map_mode_control(project_has_gps),
                                                                        html.Small("Click on a marker to deselect (or select again) all its genomes."
                                                                                   + (" Blue-outlined markers: genomes without GPS coordinates, placed at the centre of their country." if project_has_gps else ""),
                                                                                   style={"color": "grey"}),
                                                                        map
                                                                    ],
                                                                    style={"textAlign": "center", "display": "flex", "flexDirection": "column", "height": "100%"}
                                                                ),
                                                            ],
                                                            style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}
                                                        ))
    
    if AGGRID_AVAILABLE:
        
        
        map_mode_placed = bool(panel_map)
        records = df.to_dict("records")
        stats = genome_assembly_stats(path, [str(r.get("Strain name")) for r in records])
        for i, r in enumerate(records):
            r["Group"] = False
            r["_row_id"] = str(i)
            nb_seq, size = stats.get(str(r.get("Strain name")), (None, None))
            r["Nb_sequences"] = nb_seq
            r["Genome_size_Mb"] = round(size / 1e6, 3) if size else None
        default_ref = best_reference_genome(records)
        for r in records:
            r["Reference"] = (str(r.get("Strain name")) == default_ref)
        extra_metadata_defs = _metadata_extra_column_defs(df, records)
        grid = dag.AgGrid(id="metadata_table",
                          getRowId="params.data._row_id",
                          #columnDefs=[{"field": c} for c in df.columns],
                          #style={'width': '100vh','padding': '15px'},
                          columnDefs=columnDefs + extra_metadata_defs,
                          selectedRows=records,
                          
                          selectAll=True,
                          defaultColDef={"sortable": True, "resizable": True, "filter": True},

                          rowData=records,
                          style={"height": "400px", "width": "100%"},
                          dashGridOptions={"rowSelection": "multiple", "rowMultiSelectWithClick": True,
                                           "animateRows": False},
                          #dashGridOptions={"rowSelection": {'mode': 'multiRow'}, "suppressRowClickSelection": True, "animateRows": False},
                          #dashGridOptions={"rowSelection":"multiple","pagination": True, "animateRows": False}
                          
                          )

        
        
        children+= [

            dbc.Row(
                                            [
                                                dbc.Col(dbc.Card(
                                                    [
                                                        dbc.CardBody(
                                                            [
                                                                html.Small("Click on rows (or use the checkboxes) to select the genomes to analyze.", style={"color": "grey"}),
                                                                software_info,
                                                                html.Div(id="reference_label", style={"color": "grey", "fontSize": "0.875em", "marginBottom": "4px"}),
                                                                html.H5(f"Genomes: {len(df)} / {len(df)} selected", id="nb_genomes_metadata", style={"color": "green"}),
                                                                html.Div([
                                                                    html.Button("Select all", id="select-all-strains", className="thin-button", n_clicks=0),
                                                                    html.Button("Deselect all", id="deselect-all-strains", className="thin-button", n_clicks=0),
                                                                ], style={"display": "flex", "gap": "8px", "marginBottom": "10px"}),
                                                                grid
                                                            ],
                                                            style={"textAlign": "left"}
                                                        ),
                                                    ],
                                                    style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                                )),
                                                  
                                                panel_map                                                                                                   
                                                
                                            ],
                                        style= {"padding":"15px"}
                                        ),
        ]   
        #children.append(grid)
        #children.append(map)
        children.append(html.Br())
        # reference genome chosen with the "Reference" column of the table (dropdown kept hidden)
        children.append(html.Div(dcc.Dropdown(id='reference', multi=False), style={"display": "none"}))
        

    else:
        # fallback: simple HTML table (first 50 rows)
        tbl = html.Table(
            [html.Tr([html.Th(c) for c in df.columns])] +
            [html.Tr([html.Td(str(v)) for v in row]) for row in df.head(50).values.tolist()],
            style={"maxHeight":"400px","overflow":"auto","display":"block"}
        )
        if software_info is not None:
            children.append(software_info)
        children.append(tbl)
    # small action buttons placeholders (update graphs)
    
    
    children.append(html.H5("Search for group-specific genes / pan-GWAS using Scoary"))

    children.append(
        html.Div([
            html.Small("Compared group: tick genomes in the 'Compared group' column, or paste a list below, then 'Apply list'.",
                       style={"color": "grey"}),
            dcc.Textarea(id="group_manual_list",
                         style={"width": "100%", "height": "70px", "marginTop": "6px"}),
            html.Div([
                html.Button("Apply list", id="group_apply_list", className="thin-button", n_clicks=0),
                html.Button("Clear group", id="group_clear", className="thin-button", n_clicks=0),
            ], style={"display": "flex", "gap": "8px", "marginTop": "4px"}),
            html.Div(id="group_summary", style={"marginTop": "6px"}),
            # value used by the analyses (also set by the heatmap / upset plot patterns); kept hidden
            html.Div(dcc.Dropdown(id='specific_to', multi=True), style={'display': 'none'}),
        ], style={'width': '100%', 'display': 'inline-block'}),

    )

    children.append(html.Br())
    children.append(
        dcc.Input(id='current_cluster', type='hidden'),
        
    )
    children.append(
        dcc.Input(id='current_session', type='hidden'),
        
    )
    if not map_mode_placed:
        # always in the layout: used by the maps of the analyses (pie charts of the clusters / populations)
        children.append(html.Div(map_mode_control(project_has_gps), style={"display": "none"}))
    if df["Strain name"].duplicated().any():
         children.append(
            dbc.Alert("Warning: 'Strain name' column contains duplicates. This may cause issues with the heatmap and projections. Consider making sure each strain has a unique name in the metadata.", color="warning")
        )
    
    
    #children.append(html.Button("Update Graphes", id="btn-update", n_clicks=0))
    #children.append(html.Div(id="update-status"))

    children+= [
        html.Br(),
        html.Button("Display graphes",
                    id="btn-update",
                    className="pe-btn-cta",
                    n_clicks=0),

        dcc.Loading(id="mainload", children=html.Div(id='mainloading', style={'whiteSpace': 'pre-line'})),

        html.Div(id='results', style={'display': 'none'}, children=[
            dcc.Tabs(id='tab1', style=marker_tabs_styles, className='marker-tabs', children=[
                
                dcc.Tab(label='Genes (Pangene Atlas)', style=marker_tab_style, selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[
                    
                    dbc.Row(
                                [
                                    html.Div(id='nb_of_genomes', style={"display": "none"}),
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#10B981"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_pangenes', style={"fontSize": "42px","fontWeight": "bold","color": "#10B981"}),
                                                    html.Div("Pangenes (Pangenome size)")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),   
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#EF4444"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_coregenes', style={"fontSize": "42px","fontWeight": "bold","color": "#EF4444"}),
                                                    html.Div("Core-genes")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),      
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#8B5CF6"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_singletons', style={"fontSize": "42px","fontWeight": "bold","color": "#8B5CF6"}),
                                                    html.Div("Singletons")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                     
                                    
                                ],
                            style= {"padding":"15px"}
                            ),

                    dcc.Tabs(id='tab2', style=tabs_styles, children=[

                        
                    dcc.Tab(label='PAV matrix', style=tab_style, selected_style=tab_selected_style, children=[                        

                                                    
                        analysis_level(1, "Exploration", "statistics, tables and figures of the selected genomes", [html.Div(id='pav_tab_content', children=[

                            html.Br(),
                            html.Div(style={"display": "flex","alignItems": "center", "gap": "10px"},children=[
                                html.Label("Display as:"),
                                dcc.RadioItems(
                                    options=[
                                        {'label': ' PAV matrix', 'value': 'PAV matrix'},
                                        {'label': ' Upset plot', 'value': 'Upset plot'},
                                        {'label': ' Statistics', 'value': 'Statistics'},
                                    ],
                                    value='PAV matrix',
                                    id='display_type',
                                    inline=True,
                                    className="pe-radio-group"
                                ),
                            ]),

                            html.Div(id='genes_chromosome_warning'),
                            html.Div(id='pav_controls_container', style={"display": "flex","alignItems": "center", "gap": "10px"},children=[

                                html.Div([
                                    html.Label("Order gene clusters by:"),
                                    dcc.Dropdown(
                                            ['Hierarchical clustering','Physical position in ref genome'],
                                            value = 'Hierarchical clustering',
                                            id='ordering',
                                            style={'width': '290px'},
                                            multi=False
                                        ),  
                                    ], style={'display': 'inline-block', 'margin-right': '10px','width':'290px'}),
                                # chromosome of the reference genome (PAV matrix + circos), shown only if the
                                # reference has several chromosomes
                                html.Div(id='genes_circos_chromosome_container', style={'display': 'none'}, children=[
                                    html.Label("Chromosome of the reference:", style={"whiteSpace": "nowrap"}),
                                    dcc.Dropdown(id='genes_circos_chromosome', clearable=False, style={"width": "260px"}),
                                ]),                                
                                html.Div([
                                    html.Label("Colorize PAV heatmap by:"),
                                    dcc.Dropdown(
                                            ['Default presence/absence','Level of presence','Gene copy number','Organism','Continent','Country','Cluster assigned to sample', 'Reference genome','Core-genes and singletons'],
                                            id='colorizing',
                                            value = 'Default presence/absence',
                                            style={'width': '265px'},
                                            multi=False
                                        ),
                                    ], style={'display': 'inline-block', 'margin-right': '10px','width':'265px'}),

                                html.Div([
                                    html.Label("Colorize sample labels by:"),
                                    dcc.Dropdown(
                                            ['Organism','Continent','Country','Cluster assigned to sample'],
                                            id='colorizing_labels',
                                            value = 'Organism',
                                            style={'width': '220px'},
                                            multi=False
                                        ),
                                    ], style={'display': 'inline-block', 'margin-right': '10px','width':'220px'}),

                                # html.Div([
                                #     html.Label("Highlight:"),
                                #     dcc.Dropdown(
                                #             ['None','Reference genome','Core-genes','Strain-specific genes'],
                                #             id='highlight',
                                #             value = 'None',
                                #             style={'width': '350px'},
                                #             multi=False
                                #         ),
                                #     ], style={'display': 'inline-block', 'margin-right': '10px','width':'350px'}),
                                # html.Div([
                                #     html.Label("Sample ordering:"),
                                #     dcc.Dropdown(
                                #             ['Hierarchical clustering'],
                                #             id='sample_ordering',
                                #             value = 'Hierarchical clustering',
                                #             style={'width': '350px'},
                                #             multi=False
                                #         ),
                                #     ], style={'display': 'inline-block', 'margin-right': '10px','width':'350px'}),

                                
                            ]),

                            # ── Search in the gene PAV matrix: keyword / COG / KEGG / reference region ──
                            html.Div(id='pav_search_container', style={"display": "flex", "alignItems": "flex-end", "gap": "10px", "flexWrap": "wrap", "marginTop": "8px"}, children=[
                                html.Div([
                                    html.Label("Search clusters by:"),
                                    dcc.Dropdown(
                                            id='pav_search_type',
                                            options=[
                                                {'label': 'Keyword (function, gene name/ID)', 'value': 'keyword'},
                                                {'label': 'COG (ID, category letter or term)', 'value': 'cog'},
                                                {'label': 'KEGG (KO, module/pathway ID or name)', 'value': 'kegg'},
                                            ],
                                            value='keyword',
                                            clearable=False,
                                            style={'width': '290px'},
                                            multi=False
                                        ),
                                    ], style={'display': 'inline-block', 'width': '290px'}),
                                html.Div([
                                    html.Label("Terms (comma-separated):"),
                                    dcc.Input(
                                            id='cluster_search',
                                            type='text',
                                            debounce=True,
                                            placeholder='e.g. transporter, dnaK  |  COG1192, L  |  K02013, map02010',
                                            style={'width': '330px'},
                                            value = '',
                                        ),
                                    ], style={'display': 'inline-block', 'width': '330px'}),
                                html.Div([
                                    html.Label("Reference genome region(s):"),
                                    dcc.Input(
                                            id='bedfile',
                                            type='text',
                                            debounce=True,
                                            placeholder='e.g. chr1:10000-50000  or  chr1 10000 50000',
                                            style={'width': '300px'},
                                            value = '',
                                        ),
                                    ], style={'display': 'inline-block', 'width': '300px'}),
                                html.Div([
                                    html.Label("Several terms:"),
                                    dcc.RadioItems(
                                            id='pav_search_combine',
                                            options=[{'label': ' any (OR)', 'value': 'or'}, {'label': ' all (AND)', 'value': 'and'}],
                                            value='or',
                                            inline=True,
                                            inputStyle={'marginRight': '3px', 'marginLeft': '6px'},
                                        ),
                                    ], style={'display': 'inline-block'}),
                                html.Div([
                                    html.Label("Display:"),
                                    dcc.RadioItems(
                                            id='pav_search_mode',
                                            options=[{'label': ' Highlight', 'value': 'highlight'}, {'label': ' Filter (show matches only)', 'value': 'filter'}],
                                            value='highlight',
                                            inline=True,
                                            inputStyle={'marginRight': '3px', 'marginLeft': '6px'},
                                        ),
                                    ], style={'display': 'inline-block'}),
                                html.Div([
                                    html.Button("Search", id="highlight_button", className="thin-button", n_clicks=0),
                                    html.Button("Reset", id="pav_search_reset", className="thin-button", n_clicks=0, style={'marginLeft': '6px'}),
                                    ], style={'display': 'inline-block'}),
                            ]),
                            html.Div(id='pav_search_status', style={'marginTop': '4px', 'fontSize': '13px', 'color': '#555'}),
                            dcc.Store(id='pav_tables_filtered', data=False),
                            
                            html.Br(),
                            # html.Div([
                            #     "Search for clusters in these intervals (copy/paste a BED file with intervals of regions): ",
                            #     dcc.Textarea(
                            #         id='bedfile',
                            #         style={'width': '100%', 'height': 50},
                            #     ),
                            # ], style={'width': '600px', 'display': 'inline-block'}),
                            html.Div(id='textarea-example-output', style={'whiteSpace': 'pre-line'}),

                            html.Br(),
                            dcc.Store(id="selected-cell"),
                            # Statistics (former "Statistics" tab), displayed with the "Display as" radio button
                            html.Div(id='stats_container', style={'display': 'none'}, children=[
                            html.Br(),
                            html.Div(className="row", id='stats2', children=[
                            dcc.Loading(

                                dbc.Row(
                                [
                                    dbc.Col(lg=3, md=6, xs=12, children=dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Graph(id='graph_pie2'),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),   
                                    dbc.Col(lg=3, md=6, xs=12, children=dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Graph(id='graph_gene2'),
                                                    
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),      
                                    dbc.Col(lg=3, md=6, xs=12, children=dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Graph(id='rarefaction2'),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                    dbc.Col(lg=3, md=6, xs=12, children=dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Graph(id='graph_COG2'),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                            style= {"padding":"15px"}
                            ),                                
                            ),
                        ]),

                            html.Div(id='cog_tab_content', children=[
                                html.Br(),

                                dbc.Row(
                                        [
                                            dbc.Col(dbc.Card(
                                                [
                                                    dbc.CardBody(
                                                        [
                                                            # number of singletons (strain-specific clusters) per genome;
                                                            # click on a bar = select the singletons of this genome
                                                            dcc.Loading(dcc.Graph(id='graph_singletons')),
                                                        ],
                                                        style={"textAlign": "center"}
                                                    ),
                                                ],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                            )),                                                                                                      
                                            
                                        ],
                                    style= {"padding":"15px"}
                                ),                                
                                    

                                html.Br(),
                                html.Button('Perform enrichment analysis (core-genes versus accessory genes)', 
                                            id='submit-enrichment', 
                                            style={
                                                "backgroundColor": "#1E90FF",   # bleu
                                                "color": "white",
                                            },
                                            n_clicks=0),
                                html.Br(),
                                html.Br(),
                                dcc.Loading(
                                    #dcc.Graph(id='graph_enrichment',style={'display': 'none'})
                                    dag.AgGrid(
                                                    id="enrichment_table",
                                                    style={'display': 'none'},
                                                    columnDefs=[{"field": i} for i in ["COG term","odds_ratio","p_value","FDR"]],
                                                    rowData=[],
                                                ),
                                    
                                    
                                    ),
                            ], style={"paddingLeft": "15px"}
                            ),
                            ]),
                            dbc.Row(id='pav_upset_card_row', children=
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.Div(id='pav_graph_container', children=[
                                                        dcc.Loading(fullscreen_graph("PAV_graph",height="600px")),
                                                    ]),
                                                    html.Div(id='upset_graph_container', style={"display": "none"}, children=[
                                                        dcc.Loading(dcc.Graph(id='graph_upset')),
                                                    ]),

                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                                                                      
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                                                          
                                ],
                            style= {"padding":"15px"}
                            ),  

                            dbc.Modal([
                                    dbc.ModalHeader(
                                        dbc.ModalTitle(id="detail-title")
                                    ),
                                    dbc.ModalBody([
                                        html.Div(id="clicked-cell-info"),

                                        dcc.Loading(
                                            id="detail-loading",
                                            type="circle",
                                            children=html.Div(
                                                id="detail-table-container"
                                            )
                                        ),
                                        html.Hr(),

                                        html.Div([
                                            dbc.Button(
                                                "Display alignment",
                                                id="open_alignment_options",
                                                color="primary",
                                                className="me-2"
                                            ),
                                            dbc.Button(
                                                "Display gene neighborhood (clinker)",
                                                id="open_clinker_options",
                                                color="primary",
                                                className="me-2"
                                            ),
                                            dbc.Button(
                                                "Display FASTA sequences",
                                                id="open_fasta_options",
                                                color="primary",
                                                className="me-2"
                                            ),
                                            dbc.Button(
                                                "Close and highlight genes sharing the same PAV pattern",
                                                id="activate_pattern",
                                                color="primary",
                                                className="me-2"
                                            ),
                                        ], style={"display": "flex", "alignItems": "center", "flexWrap": "wrap", "gap": "6px"}),
                                        dcc.Store(id="cluster-fasta-store"),
                                        dcc.Download(id="download-cluster-fasta"),
                                        dcc.Loading(children=html.Div(id='default-alignment-viewer-output')) ,
                                        dcc.Loading(children=html.Div(id='fasta-viewer-output')) ,
                                    ])
                                ], id="detail-modal", is_open=False, size="xl", className="cluster-detail-dialog"),

                            # options of the analyses of a cluster (opened by the buttons of the detail window)
                            dbc.Modal([
                                    dbc.ModalHeader(dbc.ModalTitle(id="analysis-options-title")),
                                    dbc.ModalBody([
                                        html.Div([
                                            dbc.Label("Sequence type"),
                                            dbc.RadioItems(
                                                id="alignment_seq_type",
                                                options=[
                                                    {"label": "Protein", "value": "protein"},
                                                    {"label": "DNA (nucleotide)", "value": "nucleotide"},
                                                ],
                                                value="protein",
                                                inline=True,
                                            ),
                                            html.Div(dbc.Button("Display alignment", id="display_alignment", color="primary"),
                                                     style={"textAlign": "right", "marginTop": "12px"}),
                                        ], id="options_alignment", style={"display": "none"}),
                                        html.Div([
                                            dbc.Label("Sequence type(s)"),
                                            dbc.Checklist(
                                                id="fasta_seq_types",
                                                options=[
                                                    {"label": "Protein", "value": "protein"},
                                                    {"label": "DNA (nucleotide)", "value": "nucleotide"},
                                                ],
                                                value=["protein"],
                                                inline=True,
                                                switch=True,
                                            ),
                                            html.Div(dbc.Button("Display FASTA sequences", id="display_fasta", color="primary"),
                                                     style={"textAlign": "right", "marginTop": "12px"}),
                                        ], id="options_fasta", style={"display": "none"}),
                                        html.Div([
                                            dbc.Label("Number of neighbor genes on each side of the cluster"),
                                            dcc.Input(id="clinker_flank", type="number", min=1, max=30, step=1,
                                                      value=5, style={"width": "80px", "display": "block"}),
                                            html.Small("Genes around the cluster on the reference genome, compared with "
                                                       "the corresponding regions of the selected genomes.",
                                                       style={"color": "grey"}),
                                            html.Div(dbc.Button("Display gene neighborhood", id="display_local_synteny",
                                                                color="primary"),
                                                     style={"textAlign": "right", "marginTop": "12px"}),
                                        ], id="options_clinker", style={"display": "none"}),
                                    ]),
                                ], id="analysis-options-modal", is_open=False, centered=True),                        
                            
                            dbc.Row(
                                [
                                    dbc.Col(
                                         dbc.Card(
                                             [
                                                 dbc.CardBody(
                                                     [
                                                        dcc.Loading(
                                                            html.Div(children=[

                                                                html.Small("Click on a row to display the details of the cluster.", style={"color": "grey"}),
                                                                html.H5("All pangenes", id="nb_of_clusters", style={'color': 'green'}),
                                                                html.Div(id="genes_list_summary", style={"marginBottom": "8px"}),
                                                                dag.AgGrid(
                                                                        id="table_pangenes",
                                                                        rowData=[],
                                                                        getRowId="params.data.ClutserID",
                                                                        defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                        style={"height": "250px", "width": "100%"},
                                                                        dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"}
                                                                ),
                                                                html.Button("Download PAV matrix", id="download_table", className="thin-button", n_clicks=0),
                                                                html.Button("Download PAV matrix with GeneID", id="download_table_geneid", className="thin-button", n_clicks=0),
                                                                html.Button("Download table", id="download_table_selected_clusters", className="thin-button", n_clicks=0),
                                                                dcc.Download(id="download-dataframe2"),
                                                                dcc.Download(id="download-dataframe3"),
                                                                dcc.Download(id="download-dataframe4"),
                                                                #html.Button("Display Circos", id="display_circos", className="thin-button", n_clicks=0),
                                                                #html.Button("Download table", id="download_table_selection", className="thin-button", n_clicks=0),
                                                                #dcc.Download(id="download-dataframe7"),


                                                                html.H5("Core-genes", id="nb_of_selected_clusters", style={'color': 'red', "marginTop": "15px"}),
                                                                dag.AgGrid(
                                                                        id="table_coregenes",
                                                                        rowData=[],
                                                                        getRowId="params.data.ClutserID",
                                                                        defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                        style={"height": "250px", "width": "100%"},
                                                                        dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"}
                                                                ),
                                                                
                                                                #html.Button("Display Circos", id="display_circos", className="thin-button", n_clicks=0),
                                                                html.Button("Download table", id="download_table_selection", className="thin-button", n_clicks=0),
                                                                dcc.Download(id="download-dataframe7"),

                                                                

                                                                

                                                                html.H5("Singletons / specific genes", id='nb_of_selected_clusters2', style={'color': 'purple', "marginTop": "15px"}),
                                                                dag.AgGrid(
                                                                        id="table_accessory",
                                                                        rowData=[],
                                                                        getRowId="params.data.ClutserID",
                                                                        defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                        style={"height": "250px", "width": "100%"},
                                                                        dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"}
                                                                ),
                                                                
                                                                html.Button("Download table", id="download_table_selection_opposite", className="thin-button", n_clicks=0),
                                                                dcc.Download(id="download-dataframe8"),

                                                                
                                                                
                                                            ]),
                                                        )                                                       
                                                     ],
                                                     
                                                 )
                                             ],
                                             style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                         ),
                                         width=6
                                     ),                                   
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.Div("Pangenome Gene Projection onto the Reference Genome"),
                                                    html.Div([
                                                                                        html.Div([
                                                                                                html.Span(style={'display': 'inline-block',
                                                                                                    'width': '10px',
                                                                                                    'height': '10px',
                                                                                                    'backgroundColor': "#20A277",
                                                                                                    'borderRadius': '3px',
                                                                                                    'marginRight': '6px'}),
                                                                                                html.Span("Forward genes", style={'marginRight': '20px'}),
                                                                                                html.Span(style={'display': 'inline-block',
                                                                                                    'width': '10px',
                                                                                                    'height': '10px',
                                                                                                    'backgroundColor': "#4be950",
                                                                                                    'borderRadius': '3px',
                                                                                                    'marginRight': '6px'}),
                                                                                                html.Span("Reverse genes", style={'marginRight': '20px'}),
                                                                                                html.Span(style={'display': 'inline-block',
                                                                                                    'width': '10px',
                                                                                                    'height': '10px',
                                                                                                    'backgroundColor': "#e31a1a",
                                                                                                    'borderRadius': '3px',
                                                                                                    'marginRight': '6px'}),
                                                                                                html.Span("Core-genes", id="circos_legend2", style={'marginRight': '20px'}),
                                                                                                html.Span(style={'display': 'inline-block',
                                                                                                    'width': '10px',
                                                                                                    'height': '10px',
                                                                                                    'backgroundColor': '#7e099b',
                                                                                                    'borderRadius': '3px',
                                                                                                    'marginRight': '6px'}),
                                                                                                html.Span("Strain-specific genes", id="circos_legend", style={'marginRight': '20px'}),
                                                                                        ]),
                                                                                        # (the choice of the chromosome is now above the PAV matrix, next to "Order gene clusters by")
                                                                                        html.Small(id='genes_circos_mode', style={"color": "grey"}),
                                                                                        html.Div(
                                                                                                    [
                                                                                                        html.Span(
                                                                                                            "Ref genome",
                                                                                                            id="ref_genome",
                                                                                                            style={
                                                                                                                "fontSize": "14px",
                                                                                                                "fontStyle": "italic",
                                                                                                                "fontWeight": "bold"
                                                                                                            }
                                                                                                        )
                                                                                                    ],
                                                                                                    style={
                                                                                                        "position": "absolute",
                                                                                                        "top": "50%",
                                                                                                        "left": "50%",
                                                                                                        "transform": "translate(-50%, -50%)",
                                                                                                        "textAlign": "center",
                                                                                                        "pointerEvents": "none",
                                                                                                        "zIndex": 10
                                                                                                    }
                                                                                                ),                                                                                       
                                                                                        dcc.Loading(dash_bio.Circos(
                                                                                            id="my-dashbio-default-circos",
                                                                                            layout=[],
                                                                                            config=layout_config,
                                                                                            selectEvent={ "0": "click", "1": "click", "2": "click", "3": "click"},
                                                                                            style={
                                                                                                "height": "800px"
                                                                                            },
                                                                                            tracks=[
                                                                                                    {
                                                                                                        "type": "HIGHLIGHT",
                                                                                                        "data": [],
                                                                                                        "config": highlight_config1
                                                                                                    },
                                                                                                    {
                                                                                                        "type": "HIGHLIGHT",
                                                                                                        "data": [],
                                                                                                        "config": highlight_config2
                                                                                                    },
                                                                                                    {
                                                                                                        "type": "HIGHLIGHT",
                                                                                                        "data": [],
                                                                                                        "config": highlight_config3
                                                                                                    },
                                                                                                {
                                                                                                        "type": "HIGHLIGHT",
                                                                                                        "data": [],
                                                                                                        "config": highlight_config4
                                                                                                    }
                                                                                                ],
                                                                                        )), 
                                                                                    ]),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                        
                                    
                                ],
                            style= {"padding":"15px"}
                            ),                            
                 
                                    
                        ], style={"paddingLeft": "15px"}
                        )]),

                        analysis_level(2, "Downstream analyses", "computed on the rows displayed or selected in the tables above", [html.Div(analysis_bar_genes(), style={'paddingLeft': '30px', 'paddingRight': '30px', 'paddingBottom': '10px'}),
html.Div(id='genes-clustering-results', style={'display': 'none', 'paddingLeft': '15px'}, children=[
    html.H5(id='genes-clustering-header', style={'color': '#1f4e79', 'paddingTop': '10px'}),
    html.Div(id='tree_tab_content', children=[
                            html.Br(),
                            dbc.Row([
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Hierarchical Clustering method",
                                            html_for="clustering-method",
                                            className="fw-bold"
                                        ),
                                        dcc.Dropdown(
                                            id="clustering-method",
                                            options=[
                                                {"label": "Tree height threshold", "value": "distance"},
                                                {"label": "Number of clusters", "value": "maxclust"},
                                            ],
                                            value="maxclust",
                                        ),
                                    ],
                                    width=4,
                                ),

                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Threshold",
                                            id="clustering-parameter-label",
                                            html_for="clustering-parameter",
                                            className="fw-bold"
                                        ),
                                        dbc.Input(
                                            id="clustering-parameter",
                                            type="number",
                                            value=0.20,
                                            min=0,
                                            max=1,
                                            step=0.01,
                                        ),
                                        dbc.FormText(
                                            "Distance threshold used to define clusters.",
                                            id="clustering-parameter-help",
                                        ),
                                    ],
                                    width=4,
                                ),  

                                                                                              
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Color all figures by:",
                                            className="fw-bold"
                                        ),
                                        dcc.Dropdown(
                                                    ['Country','HierarchicalClustering'],
                                                    value='HierarchicalClustering',
                                                    id='colorizing_tree1',
                                                    style={'width': '300px'},
                                                    multi=False
                                                ),                                        
                                        
                                    ],
                                    width=4,                                        
                                ),
                                dbc.Col(
                                    html.Button("Recalculate with these parameters", id="recalculate-clustering", className="thin-button", n_clicks=0),
                                            
                                        ),                                
                                                             
                            ], style={'width': '1250px'}),
                            html.Br(),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(dcc.Graph(id='pcoa',style={'width': '100%', 'height': '700px','padding': '5px'})),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                       
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(html.Iframe(id='iframe-content',style={'width': '100%', 'height': '700px', 'border': 'none'})),
                                                    html.Button("Download tree (Newick)", id="download_tree_newick_genes", className="thin-button", n_clicks=0,
                                                                title="Tree in Newick format (.nwk), readable by iTOL, FigTree, MEGA, R ape…"),
                                                    dcc.Download(id="download-tree-newick-genes"),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),   
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Assignation to clusters", id='clustering_assignation', style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    #html.H5('Selected group of clusters',style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    dcc.Loading(
                                                        html.Div(children=[
                                                            dag.AgGrid(
                                                                id="table_clustering_assignation",
                                                                style={'margin-left': '1px',"paddingRight": "15px", 'height': '620px'},
                                                                rowData=[],
                                                                columnDefs=columnDefs6,
                                                                defaultColDef={"filter": True},
                                                                #defaultColDef={"filter": "agTextColumnFilter"},
                                                                dashGridOptions={"pagination": True, "animateRows": False}
                                                            ),
                                                            html.Button("Download table", id="download_table_assignation", className="thin-button", n_clicks=0),
                                                            dcc.Download(id="download-dataframe5"),
                                                        ], style={"paddingLeft": "15px","paddingRight": "15px",'height': '800px'}),
                                                    ),                                                    
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),      
                                ],
                                style= {"padding":"15px"}
                            ), 

                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Haplotype network", style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    html.Small("Genomes sharing exactly the same presence/absence profile form a haplotype. "
                                                               "Distance between haplotypes = number of genes with a different presence/absence; "
                                                               "network = minimum spanning tree.", style={"color": "grey"}),
                                                    html.Div([
                                                        html.Span("Node labels:", className="fw-bold"),
            dcc.RadioItems(id='haplo-labels-genes', options=[{"label": " Haplotypes", "value": "haplotype"}, {"label": " Genomes", "value": "genomes"}],
                           value='haplotype', inline=True, inputStyle={"marginLeft": "10px"}),
                                                    ], style={"display": "flex", "alignItems": "center", "gap": "10px", "justifyContent": "center", "margin": "10px"}),
                                                    html.Div(id='haplo-network-genes-info', style={"color": "grey"}),
                                                    dcc.Loading(html.Img(id='haplo-network-genes', style={"width": "90%", "height": "auto"})),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                                style= {"padding":"15px"}
                            ),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Geographic distribution of clusters", style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    dcc.Loading(html.Div(id='geo_pie_clusters')),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                                style= {"padding":"15px"}
                            ),

                                                        
                            
                            html.Br(),
                        ], style={"paddingLeft": "15px"}
                        ),
    gg_layout(),
]),
html.Div(id='genes-cog-results', style={'display': 'none'}, children=[
    html.H5(id='genes-cog-header', style={'color': '#1f4e79', 'paddingLeft': '15px', 'paddingTop': '10px'}),
    dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(fullscreen_graph("graph_COG_selected")),
                                                ],
                                                style={"textAlign": "center", "height": "100%"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}
                                    ), style={"height": "100%"}),   
                                    
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(fullscreen_graph("graph_COG_enrichment")),
                                                ],
                                                style={"textAlign": "center", "height": "100%"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}
                                    ), style={"height": "100%"}),                                           
                                                                                                                                            
                                
                                ],
                            style= {"padding":"15px", "height": "800px"}
                            ),
]),
                        html.Div(id='genes-pangwas-results', style={'display': 'none'}, children=[
    html.H5(id='genes-pangwas-header', style={'color': '#1f4e79', 'paddingLeft': '15px', 'paddingTop': '10px'}),
    dbc.Row(
                                [
                                                                                   
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(dag.AgGrid(
                                                        id="table_pangwas",
                                                        rowData=[],
                                                        getRowId="params.data.Gene",
                                                        columnDefs=columnDefs7,
                                                        defaultColDef={"filter": "agTextColumnFilter"},
                                                        style={'width': '80vh',"height": '350px','margin-left': '1px'},
                                                        dashGridOptions={"pagination": True, "animateRows": False}
                                                    )), 
                                                ],
                                                style={"textAlign": "center", "height": "100%"}
                                            ),
                                        ],
                                        style={
                                                    "padding": "0",
                                                    "backgroundColor": "transparent",
                                                    "border": "none",
                                            }

                                        #style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}
                                    ), style={"height": "100%"}),   

                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(dcc.Graph("pangwas_figure")),
                                                ],
                                                style={"textAlign": "center", "height": "100%"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}
                                    ), style={"height": "100%"}),
                                ],
                            style= {"padding":"15px", "height": "800px"}
                            ),
])]),

                    ]),
                    
                    # hidden by trigger_heavy_update when there is no KEGG data to display (2026-12-10)
                    dcc.Tab(label='KEGG pathways', id='tab_kegg', style={'display': 'none'}, selected_style=tab_selected_style, children=[
                        html.Div(id='kegg_tab_content', children=[
                            html.Br(),
                            html.Div(className="row", id='keggs', children=[
                                dcc.Loading(
                                    dbc.Row([
                                        dbc.Col(
                                            dcc.Graph(id='graph_modules',style={'width': '80vh', 'height': '50vh','padding': '5px'},config={"scrollZoom": False}),
                                            
                                        ),
                                        dbc.Col(
                                            dcc.Graph(id='graph_pathways',style={'width': '80vh', 'height': '50vh','padding': '5px'},config={"scrollZoom": False}),
                                        ),
                                        
                                    ]),
                                ),
                            ]),
                            html.Br(),
                            html.H5(id='pathway_info', style={'width': '60vh','margin-left': '1px'}),
                            
                            dcc.Loading(dcc.Graph(id='heatmap_of_pathway')),
                        ], style={"paddingLeft": "15px"}
                        ),
                    ]),  
                                                         
                    dcc.Tab(label='Macro-Synteny', style=tab_style, selected_style=tab_selected_style, children=[
                      # the nested tab contents have a -10px margin inside an overflow:hidden parent: without this
                      # padding the controls were cut on the left (2026-12-10)
                      html.Div(style={'padding': '0 30px 0 30px'}, children=[
                        html.Div(id='macrosynteny_tab_content', children=[
                            html.Br(),
                            html.Div([
                                html.Label('Chromosome of the reference: '),
                                dcc.Dropdown(
                                            options=[],
                                            id='chromosome',
                                            value=None,
                                            placeholder="Click on Display graphes",
                                            clearable=False,
                                            style={'width': '320px'},
                                            multi=False
                                        ),
                            ], style={'display': 'inline-block', 'margin-right': '20px', 'verticalAlign': 'top'}),
                            html.Div([
                                html.Label("Minimum number of genes in a colinear block:"),
                                dcc.Dropdown(
                                            ['3','5','10','15','20','50'],
                                            id='minimal_size_block',
                                            value = '10',
                                            clearable=False,
                                            style={'width': '300px'},
                                            multi=False
                                        ),
                            ], style={'display': 'inline-block', 'margin-right': '20px', 'verticalAlign': 'top'}),
                            html.Div([
                                html.Label("Order of the genomes (the reference stays on top): "),
                                html.Div([
                                    dcc.Dropdown(
                                        options=[
                                            {'label': 'As in the matrix', 'value': 'matrix'},
                                            {'label': 'By similarity (closest genomes side by side)', 'value': 'similarity'},
                                            {'label': 'By similarity to the reference', 'value': 'reference'},
                                            {'label': 'Alphabetical', 'value': 'alpha'},
                                        ],
                                        id='macrosynteny_order_mode', value=None, clearable=True,
                                        placeholder="Sort the genomes…",
                                        style={'width': '330px'}),
                                ], style={'display': 'inline-block', 'verticalAlign': 'top', 'marginRight': '10px'}),
                                html.Div([
                                    dcc.Dropdown(id='macrosynteny_genome_order', options=[], value=[], multi=True,
                                                 placeholder="Genomes displayed, from top to bottom"),
                                ], style={'display': 'inline-block', 'verticalAlign': 'top', 'width': 'calc(100% - 350px)', 'minWidth': '300px'}),
                                html.Div("Remove a genome (×) to hide it, then pick it again in the list to put it at the end: "
                                         "the genomes are drawn in the order of this list.",
                                         style={'fontSize': '0.85em', 'color': '#777', 'marginTop': '3px'}),
                            ], style={'marginTop': '10px'}),
                            html.Div([
                                html.Div([
                                    html.Label("Genes followed: "),
                                    dcc.Dropdown(
                                        options=[
                                            {'label': 'Core genes of the displayed genomes', 'value': 'core'},
                                            {'label': 'All the genes of the reference', 'value': 'reference'},
                                        ],
                                        id='macrosynteny_genes', value='core', clearable=False,
                                        style={'width': '320px'}),
                                ], style={'display': 'inline-block', 'marginRight': '20px', 'verticalAlign': 'top'}),
                                html.Div([
                                    html.Label("Gap between blocks when more than … other genes: "),
                                    dcc.Dropdown(
                                        options=[{'label': str(n), 'value': n} for n in [0, 2, 5, 10, 30, 100]],
                                        id='macrosynteny_hole', value=5, clearable=False,
                                        style={'width': '150px'}),
                                ], style={'display': 'inline-block', 'verticalAlign': 'top'}),
                            ], style={'marginTop': '10px'}),
                            html.Div("The genes of the chosen chromosome of the reference (first row) are followed in the other "
                                     "genomes: each row shows the chromosomes that carry them, ribbons are colinear blocks between "
                                     "two consecutive genomes (crossed ribbons = inversions). Click on the middle of a ribbon to "
                                     "list the genes of the block.",
                                     style={'fontSize': '0.9em', 'color': '#555', 'marginTop': '8px'}),
                        ]),

                        # explicit height (set from the figure by a clientside callback): otherwise the graph
                        # came back with the default 450 px height after leaving and re-opening the tab
                        dcc.Loading(dcc.Graph(id='graph_macrosynteny', config={'responsive': True},
                                              style={'width': '100%', 'height': '450px'})),
                        html.Div(id='macrosynteny_block_container', style={'display': 'none'}, children=[
                            html.H5(id='macrosynteny_block_title', style={'marginTop': '10px'}),
                            html.Div(id='macrosynteny_block_summary', style={'fontSize': '0.9em', 'color': '#555', 'marginBottom': '6px'}),
                            dbc.Button("Download the genes of the block (CSV)", id='macrosynteny_block_download_btn',
                                       size='sm', color='secondary', className='mb-2'),
                            dag.AgGrid(id='macrosynteny_block_table', rowData=[], columnDefs=[],
                                       defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                       csvExportParams={"fileName": "colinear_block_genes.csv"},
                                       dashGridOptions={"animateRows": False},
                                       style={"height": "400px", "width": "100%"}),
                        ]),
                        # Clinker view of the blocks shared by all the genomes removed (2026-12-10); the empty div
                        # is kept because trigger_heavy_update / update_macrosynteny still have it as an output
                        html.Div(id='clinker', style={'display': 'none'}),
                      ]),
                        ]),

                ]),
                ]),
                dcc.Tab(label='Segments (Pangenome graph)', id='tab_segments', style=marker_tab_style,  selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[
                    html.Br(),

                     

                    dbc.Row(
                                [
                                    html.Div(id='nb_of_genomes2', style={"display": "none"}),
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#10B981"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_segments', style={"fontSize": "42px","fontWeight": "bold","color": "#10B981"}),
                                                    # changes at each computation of the segments (Display graphes, chromosome, size):
                                                    # triggers the tables, circos, statistics and controls of the tab Segments
                                                    dcc.Store(id='segments_version'),
                                                    dcc.Store(id='segments_min_length_user'),
                                                    # light copies of the gene tables (cluster ids of the displayed rows + total),
                                                    # filled in the browser: the analyses no longer upload the whole tables
                                                    dcc.Store(id='table_pangenes-light'),
                                                    dcc.Store(id='table_coregenes-light'),
                                                    dcc.Store(id='table_accessory-light'),
                                                    dcc.Store(id='table_pangenes-filtered'),
                                                    dcc.Store(id='table_segments_list-light'),
                                                    dcc.Store(id='table_snps_list-light'),
                                                    dcc.Store(id='table_snps_list-circos'),
                                                    dcc.Store(id='table_snps_pattern-circos'),
                                                    dcc.Store(id='table_snps_opposite-circos'),
                                                    # highlight overlays of the heatmaps (merged into the figure in the browser)
                                                    dcc.Store(id='graph_gfa2-highlight'),
                                                    dcc.Store(id='VCF_graph-highlight'),
                                                    html.Div("Segments/Nodes (Pangenome size)")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),   
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#EF4444"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_edges', style={"fontSize": "42px","fontWeight": "bold","color": "#EF4444"}),
                                                    html.Div("Edges/Links (whole graph)")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),      
                                                                                                                                         
                                    
                                ],
                            style= {"padding":"15px"}
                            ),


                    dcc.Tabs(id='tab2bis', value='PAV matrix segments', style=tabs_styles, children=[
                                        
                                                                
                        dcc.Tab(label='PAV matrix', value='PAV matrix segments', style=tab_style, selected_style=tab_selected_style, children=[  

                            analysis_level(1, "Exploration", "statistics, tables and figures of the selected genomes", [html.Br(),
                            # ── Segment presence/absence : PAV matrix / Upset plot ──────────────
                            html.Div(id='segments_pav_controls_container', style={"display": "flex","alignItems": "center", "gap": "10px", "paddingLeft": "15px"},children=[
                                html.Label("Display as:"),
                                dcc.RadioItems(
                                    options=[
                                        {'label': ' PAV matrix', 'value': 'PAV matrix'},
                                        {'label': ' Upset plot', 'value': 'Upset plot'},
                                        {'label': ' Statistics', 'value': 'Statistics'},
                                    ],
                                    value='PAV matrix',
                                    id='display_type_segments',
                                    inline=True,
                                    className="pe-radio-group"
                                ),
                                # chromosome of the reference (shown only if the reference has several chromosomes):
                                # segments (PAV matrix, upset plot, statistics, tables and circos) computed on it
                                html.Div(id='segments_chromosome_container', style={'display': 'none'}, children=[
                                    html.Label("Chromosome of the reference:", style={"marginLeft": "20px", "marginRight": "8px"}),
                                    dcc.Dropdown(id='segments_chromosome', clearable=False, style={"width": "200px"}),
                                ]),
                                # minimal size of the segments, the same for the whole pangenome (all chromosomes)
                                html.Div(style={"display": "flex", "alignItems": "center"}, children=[
                                    html.Label("Min. segment size (bp):", style={"marginLeft": "20px", "marginRight": "8px"},
                                               title="Segments shorter than this size are ignored, on all the chromosomes. "
                                                     "A smaller size gives more segments (longer computation and display). "
                                                     "By default, the size is adjusted automatically to the number of segments "
                                                     "of the pangenome (larger for large or diverse genomes)."),
                                    html.Div(dcc.Slider(id='segments_min_length', min=0, max=len(SEGMENTS_MIN_LENGTH_STEPS) - 1, step=None,
                                                        value=SEGMENTS_MIN_LENGTH_STEPS.index(SEGMENTS_MIN_LENGTH_DEFAULT), included=False,
                                                        marks={i: (f"{s // 1000}k" if s >= 1000 else str(s))
                                                               for i, s in enumerate(SEGMENTS_MIN_LENGTH_STEPS)}),
                                             style={"width": "360px", "paddingTop": "18px"}),
                                    html.Span(id='segments_min_length_info',
                                              style={"marginLeft": "8px", "fontSize": "12px", "color": "#666", "fontStyle": "italic"}),
                                ]),
                            ]), 
                            

                            dcc.Store(id="selected-cell-segment"),
                            # Statistics of segments (computed only when "Statistics" is selected, then cached)
                            html.Div(id='stats_segments_container', style={'display': 'none'}, children=[
                                dcc.Loading(
                                    dbc.Row(
                                        [
                                            dbc.Col(dbc.Card([dbc.CardBody([dcc.Graph(id='graph_pie_segments')], style={"textAlign": "center"})],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                                            dbc.Col(dbc.Card([dbc.CardBody([dcc.Graph(id='graph_freq_segments')], style={"textAlign": "center"})],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                                            dbc.Col(dbc.Card([dbc.CardBody([dcc.Graph(id='rarefaction_segments')], style={"textAlign": "center"})],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                                        ],
                                        style={"padding": "15px"}
                                    )
                                ),
                            ]),
                            dbc.Row(id='pav_upset_segments_card_row', children=
                                        [
                                            dbc.Col(dbc.Card(
                                                [
                                                    dbc.CardBody(
                                                        [
                                                            html.Div(id='pav_graph_segments_container', children=[
                                                                html.Div(style={"display": "flex", "alignItems": "center", "gap": "10px"}, children=[
                                                                    html.Label("Draw segments:"),
                                                                    dcc.RadioItems(
                                                                        id='segments_heatmap_mode',
                                                                        options=[
                                                                            {'label': ' Physical position, proportional size', 'value': 'physical'},
                                                                            {'label': ' Ordered, colored by size', 'value': 'ordered'},
                                                                        ],
                                                                        value='physical',
                                                                        inline=True,
                                                                        className="pe-radio-group"
                                                                    ),
                                                                ]),
                                                                dcc.Loading(fullscreen_graph("graph_gfa2",height="600px")),
                                                            ]),
                                                            html.Div(id='upset_graph_segments_container', style={"display": "none"}, children=[
                                                                dcc.Loading(dcc.Graph(id='graph_upset_segments')),
                                                            ]),
                                                        ],
                                                        style={"textAlign": "center"}
                                                    ),
                                                ],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                            )),
                                            html.Br(),
                                        ],
                                        style= {"padding":"15px"}
                            ),
                            dbc.Row(
                                [
                                    dbc.Col(
                                            html.Div([
                                                html.Button("Download PAV matrix", id="download_table_pav_segments", className="thin-button", n_clicks=0),
                                                dcc.Download(id="download-dataframe6"),
                                            ]
                                        )
                                    )
                                ],
                                style= {"padding":"15px"}
                            ),

                            # ── Segments split into 3 tables (all / core or selection pattern / strain-specific or opposite pattern)
                            #    + Circos of the segment positions on the reference genome (same as for genes)
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.Small("Click on a row to display the details of the segment.", style={"color": "grey"}),
                                                    dcc.Loading(html.Div(children=[
                                                        html.H5("All segments", id="nb_of_segments_all", style={"color": "green"}),
                                                        html.Div(id="segments_list_summary", style={"marginBottom": "8px"}),
                                                        dag.AgGrid(
                                                                id="table_segments_list",
                                                                rowData=[],
                                                                columnDefs=columnDefs_segments,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.Node",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                        html.Button("Download table", id="download_table_segments_list", className="thin-button", n_clicks=0),
                                                        dcc.Download(id="download-segments-list"),

                                                        html.H5("Core-segments", id="nb_of_segments_core", style={"color": "red", "marginTop": "15px"}),
                                                        dag.AgGrid(
                                                                id="table_segments_core",
                                                                rowData=[],
                                                                columnDefs=columnDefs_segments,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.Node",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                        html.Button("Download table", id="download_table_segments_core", className="thin-button", n_clicks=0),
                                                        dcc.Download(id="download-segments-core"),

                                                        html.H5("Strain-specific segments", id="nb_of_segments_specific", style={"color": "purple", "marginTop": "15px"}),
                                                        dag.AgGrid(
                                                                id="table_segments_specific",
                                                                rowData=[],
                                                                columnDefs=columnDefs_segments,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.Node",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                        html.Button("Download table", id="download_table_segments_specific", className="thin-button", n_clicks=0),
                                                        dcc.Download(id="download-segments-specific"),
                                                    ])),
                                                ],
                                                style={"textAlign": "left"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    ), width=6),
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.Div("Pangenome Segment Projection onto the Reference Genome", id='circos_segments_title'),
                                                    html.Div([
                                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#20A277",'borderRadius': '3px','marginRight': '6px'}),
                                                        html.Span("Forward segments", style={'marginRight': '20px'}),
                                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#4be950",'borderRadius': '3px','marginRight': '6px'}),
                                                        html.Span("Reverse segments", style={'marginRight': '20px'}),
                                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#e31a1a",'borderRadius': '3px','marginRight': '6px'}),
                                                        html.Span("Core-segments", id="circos_segments_legend_core", style={'marginRight': '20px'}),
                                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#7e099b",'borderRadius': '3px','marginRight': '6px'}),
                                                        html.Span("Strain-specific segments", id="circos_segments_legend_specific", style={'marginRight': '20px'}),
                                                    ]),
                                                    html.Small("Only segments traversed by the reference genome path can be positioned.", style={"color": "grey"}),
                                                    html.Div([
                                                        html.Div(
                                                            html.Span("Ref genome", id="ref_genome_segments", style={"fontSize": "14px", "fontStyle": "italic", "fontWeight": "bold"}),
                                                            style={"position": "absolute", "top": "50%", "left": "50%", "transform": "translate(-50%, -50%)",
                                                                   "textAlign": "center", "pointerEvents": "none", "zIndex": 10}
                                                        ),
                                                        dcc.Loading(dash_bio.Circos(
                                                            id="circos-segments",
                                                            layout=[],
                                                            config=layout_config,
                                                            selectEvent={"0": "click", "1": "click", "2": "click", "3": "click"},
                                                            style={"height": "800px"},
                                                            tracks=[
                                                                {"type": "HIGHLIGHT", "data": [], "config": highlight_config1},
                                                                {"type": "HIGHLIGHT", "data": [], "config": highlight_config2},
                                                                {"type": "HIGHLIGHT", "data": [], "config": highlight_config3},
                                                                {"type": "HIGHLIGHT", "data": [], "config": highlight_config4},
                                                            ],
                                                        )),
                                                    ], style={"position": "relative"}),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    ), width=6),
                                ],
                                style= {"padding":"15px"}
                            )]),
analysis_level(2, "Downstream analyses", "computed on the rows displayed or selected in the tables above", [html.Div(analysis_bar_segments(), style={'paddingLeft': '30px', 'paddingRight': '30px', 'paddingBottom': '10px'}),
html.Div(id='segments-pangwas-results', style={'display': 'none', 'paddingLeft': '15px'}, children=[
    html.H5(id='segments-pangwas-header', style={'color': '#1f4e79', 'paddingTop': '10px'}),
    html.Small("Segments sharing exactly the same presence/absence pattern are tested once (Scoary): the corrected "
               "p-values (Bonferroni, Benjamini-Hochberg) are computed on the number of distinct patterns. Only segments "
               "traversed by the reference genome are analysed: if the reference is not in the group, associated segments "
               "are mostly segments absent from the group (odds ratio < 1).", style={"color": "grey"}),
    dbc.Row([
        dbc.Col(dbc.Card([dbc.CardBody([
            dcc.Loading(dag.AgGrid(
                id="table_pangwas_segments",
                rowData=[],
                getRowId="params.data.Node",
                columnDefs=columnDefs_pangwas_segments,
                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                style={"height": "450px", "width": "100%"},
                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False},
            )),
            html.Button("Download results", id="download_pangwas_segments", className="thin-button", n_clicks=0),
            dcc.Download(id="download-pangwas-segments"),
        ], style={"textAlign": "left"})],
            style={"padding": "0", "backgroundColor": "transparent", "border": "none"}), width=6),
        dbc.Col(dbc.Card([dbc.CardBody([dcc.Loading(dcc.Graph(id="pangwas_segments_figure"))],
                                       style={"textAlign": "center"})],
            style={"borderRadius": "16px", "overflow": "hidden", "border": "none",
                   "boxShadow": "0 6px 15px rgba(0,0,0,.15)"}), width=6),
    ], style={"padding": "15px"}),
]),
html.Div(id='segments-clustering-results', style={'display': 'none', 'paddingLeft': '15px'}, children=[
    html.H5(id='segments-clustering-header', style={'color': '#1f4e79', 'paddingTop': '10px'}),
    html.Div(id='tree_tab_content_segments', children=[
                            html.Br(),
                            dbc.Row([
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Hierarchical Clustering method",
                                            html_for="clustering-method-segments",
                                            className="fw-bold"
                                        ),
                                        dcc.Dropdown(
                                            id="clustering-method-segments",
                                            options=[
                                                {"label": "Tree height threshold", "value": "distance"},
                                                {"label": "Number of clusters", "value": "maxclust"},
                                            ],
                                            value="maxclust",
                                        ),
                                    ],
                                    width=4,
                                ),
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Number of clusters",
                                            id="clustering-parameter-label-segments",
                                            html_for="clustering-parameter-segments",
                                            className="fw-bold"
                                        ),
                                        dbc.Input(
                                            id="clustering-parameter-segments",
                                            type="number",
                                            value=2,
                                            min=2,
                                            step=1,
                                        ),
                                        dbc.FormText(
                                            "Number of clusters to generate.",
                                            id="clustering-parameter-help-segments",
                                        ),
                                    ],
                                    width=4,
                                ),
                                dbc.Col(
                                    [
                                        dbc.Label(
                                            "Color all figures by:",
                                            className="fw-bold"
                                        ),
                                        dcc.Dropdown(
                                                    ['Country','HierarchicalClustering'],
                                                    value='HierarchicalClustering',
                                                    id='colorizing_tree1-segments',
                                                    style={'width': '300px'},
                                                    multi=False
                                                ),
                                    ],
                                    width=4,
                                ),
                                dbc.Col(
                                    html.Button("Recalculate with these parameters", id="recalculate-clustering-segments", className="thin-button", n_clicks=0),
                                ),
                            ], style={'width': '1250px'}),
                            html.Br(),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(dcc.Graph(id='pcoa-segments',style={'width': '100%', 'height': '700px','padding': '5px'})),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Loading(html.Iframe(id='iframe-content-segments',style={'width': '100%', 'height': '700px', 'border': 'none'})),
                                                    html.Button("Download tree (Newick)", id="download_tree_newick_segments", className="thin-button", n_clicks=0,
                                                                title="Tree in Newick format (.nwk), readable by iTOL, FigTree, MEGA, R ape…"),
                                                    dcc.Download(id="download-tree-newick-segments"),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Assignation to clusters", id='clustering_assignation-segments', style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    dcc.Loading(
                                                        html.Div(children=[
                                                            dag.AgGrid(
                                                                id="table_clustering_assignation-segments",
                                                                style={'margin-left': '1px',"paddingRight": "15px", 'height': '620px'},
                                                                rowData=[],
                                                                columnDefs=columnDefs6,
                                                                defaultColDef={"filter": True},
                                                                dashGridOptions={"pagination": True, "animateRows": False}
                                                            ),
                                                            html.Button("Download table", id="download_table_assignation-segments", className="thin-button", n_clicks=0),
                                                            dcc.Download(id="download-dataframe5-segments"),
                                                        ], style={"paddingLeft": "15px","paddingRight": "15px",'height': '800px'}),
                                                    ),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                                style= {"padding":"15px"}
                            ),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Haplotype network", style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    html.Small("Genomes sharing exactly the same presence/absence profile form a haplotype. "
                                                               "Distance between haplotypes = number of segments with a different presence/absence; "
                                                               "network = minimum spanning tree.", style={"color": "grey"}),
                                                    html.Div([
                                                        html.Span("Node labels:", className="fw-bold"),
            dcc.RadioItems(id='haplo-labels-segments', options=[{"label": " Haplotypes", "value": "haplotype"}, {"label": " Genomes", "value": "genomes"}],
                           value='haplotype', inline=True, inputStyle={"marginLeft": "10px"}),
                                                    ], style={"display": "flex", "alignItems": "center", "gap": "10px", "justifyContent": "center", "margin": "10px"}),
                                                    html.Div(id='haplo-network-segments-info', style={"color": "grey"}),
                                                    dcc.Loading(html.Img(id='haplo-network-segments', style={"width": "90%", "height": "auto"})),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                                style= {"padding":"15px"}
                            ),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.H5("Geographic distribution of clusters", style={"paddingLeft": "15px","paddingRight": "15px"}),
                                                    dcc.Loading(html.Div(id='geo_pie_clusters-segments')),
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                ],
                                style= {"padding":"15px"}
                            ),
                            html.Br(),
                        ], style={"paddingLeft": "15px"}
                        ),
])]),

                            dbc.Modal([
                                    dbc.ModalHeader(
                                        dbc.ModalTitle(id="detail-title-segment")
                                    ),
                                    dbc.ModalBody([
                                        html.Div(id="clicked-cell-info-segment"),

                                        dcc.Loading(
                                            id="detail-loading-segment",
                                            type="circle",
                                            children=html.Div(
                                                id="detail-table-container-segment"
                                            )
                                        ),
                                        html.Hr(),
                                        dbc.Row([
                                            # input 1: node steps
                                            dbc.Col([
                                                html.Label("Context (Node Steps):"),
                                                dcc.Input(id="subgraph-steps", type="number", value=2, placeholder="e.g. 3", min=0),
                                                html.Small("Ex: 3 nodes away", style={"color": "grey"})
                                            ], width=3),
                                            
                                            # input 2: base pairs
                                            dbc.Col([
                                                html.Label("Context (Base Pairs):"),
                                                dcc.Input(id="subgraph-bp", type="number", value=200, placeholder="e.g. 1000", min=0, step=100),
                                                html.Small("Ex: 1000 bp away", style={"color": "grey"})
                                            ], width=3),
                                            
                                            # input 3: visualizer
                                            dbc.Col([
                                                html.Label("Visualizer:"),
                                                dcc.Dropdown(
                                                    id="subgraph-viz-type",
                                                    options=[
                                                        {'label': 'ODGI (PNG Image)', 'value': '--odgi'},
                                                        {'label': 'Bandage (SVG Image)', 'value': '--bandage'},
                                                        {'label': 'VG (Dot Plot)', 'value': '--vg'}
                                                    ],
                                                    value='--odgi'
                                                )
                                            ], width=3),
                                        ]),                                        

                                        dbc.Button(
                                            "Display subgraph around this segment",
                                            id="display_subgraph_segment",
                                            color="primary",
                                            className="me-2"
                                        ),

                                        dbc.Button(
                                            "Close and highlight segments sharing the same PAV pattern",
                                            id="activate_pattern_segment",
                                            color="primary",
                                            className="me-2"
                                        ),

                                        dcc.Loading(html.Div(id="subgraph-result-area"))
                                        
                                    ])
                                ], id="detail-modal-segment", is_open=False, size="xl"),  

                            # dbc.Row(
                            #     [
                            #         dbc.Col(
                            #              dbc.Card(
                            #                  [
                            #                      dbc.CardBody(
                            #                          [
                            #                             dcc.Loading(
                            #                                 html.Div(children=[

                            #                                     html.H5("Segments", id="nb_of_nodes", style={'color': 'green'}),
                            #                                     dag.AgGrid(
                            #                                             id="table_segments",
                            #                                             rowData=[],
                            #                                             defaultColDef={"filter": "agTextColumnFilter"},
                            #                                             style={'width': '80vh',"height": '250px','margin-left': '1px'},
                            #                                             #getRowId="params.data.State",
                            #                                             dashGridOptions={"pagination": True, "animateRows": False}
                            #                                     ),
                            #                                 ]),
                            #                             )                                                       
                            #                          ],
                                                     
                            #                      )
                            #                  ],
                            #                  style={
                            #                          "padding": "0",
                            #                          "backgroundColor": "transparent",
                            #                          "border": "none",
                            #                  }
                            #              ),
                            #              width=6
                            #          ),  


                                    # dbc.Col(dbc.Card(
                                    #     [
                                    #         dbc.CardBody(
                                    #             [
                                    #                 html.Div("Pangenome Segment Projection onto the Reference Genome"),
                                    #                 html.Div([
                                    #                                                     html.Div([
                                    #                                                             html.Span(style={'display': 'inline-block',
                                    #                                                                 'width': '10px',
                                    #                                                                 'height': '10px',
                                    #                                                                 'backgroundColor': "#20A277",
                                    #                                                                 'borderRadius': '3px',
                                    #                                                                 'marginRight': '6px'}),
                                    #                                                             html.Span("Forward genes", style={'marginRight': '20px'}),
                                    #                                                             html.Span(style={'display': 'inline-block',
                                    #                                                                 'width': '10px',
                                    #                                                                 'height': '10px',
                                    #                                                                 'backgroundColor': "#4be950",
                                    #                                                                 'borderRadius': '3px',
                                    #                                                                 'marginRight': '6px'}),
                                    #                                                             html.Span("Reverse genes", style={'marginRight': '20px'}),
                                    #                                                             html.Span(style={'display': 'inline-block',
                                    #                                                                 'width': '10px',
                                    #                                                                 'height': '10px',
                                    #                                                                 'backgroundColor': "#e31a1a",
                                    #                                                                 'borderRadius': '3px',
                                    #                                                                 'marginRight': '6px'}),
                                    #                                                             html.Span("Core-genes", id="circos_legend2", style={'marginRight': '20px'}),
                                    #                                                             html.Span(style={'display': 'inline-block',
                                    #                                                                 'width': '10px',
                                    #                                                                 'height': '10px',
                                    #                                                                 'backgroundColor': '#7e099b',
                                    #                                                                 'borderRadius': '3px',
                                    #                                                                 'marginRight': '6px'}),
                                    #                                                             html.Span("Strain-specific genes", id="circos_legend", style={'marginRight': '20px'}),
                                    #                                                     ]),
                                    #                                                     html.Div(
                                    #                                                                 [
                                    #                                                                     html.Span(
                                    #                                                                         "Ref genome",
                                    #                                                                         id="ref_genome",
                                    #                                                                         style={
                                    #                                                                             "fontSize": "14px",
                                    #                                                                             "fontStyle": "italic",
                                    #                                                                             "fontWeight": "bold"
                                    #                                                                         }
                                    #                                                                     )
                                    #                                                                 ],
                                    #                                                                 style={
                                    #                                                                     "position": "absolute",
                                    #                                                                     "top": "50%",
                                    #                                                                     "left": "50%",
                                    #                                                                     "transform": "translate(-50%, -50%)",
                                    #                                                                     "textAlign": "center",
                                    #                                                                     "pointerEvents": "none",
                                    #                                                                     "zIndex": 10
                                    #                                                                 }
                                    #                                                             ),                                                                                       
                                    #                                                     dcc.Loading(dash_bio.Circos(
                                    #                                                         id="my-dashbio-default-circos-segments",
                                    #                                                         layout=[],
                                    #                                                         config=layout_config,
                                    #                                                         selectEvent={ "0": "click", "1": "click", "2": "click", "3": "click"},
                                    #                                                         style={
                                    #                                                             "height": "800px"
                                    #                                                         },
                                    #                                                         tracks=[
                                    #                                                                 {
                                    #                                                                     "type": "HIGHLIGHT",
                                    #                                                                     "data": [],
                                    #                                                                     "config": highlight_config1
                                    #                                                                 },
                                    #                                                                 {
                                    #                                                                     "type": "HIGHLIGHT",
                                    #                                                                     "data": [],
                                    #                                                                     "config": highlight_config2
                                    #                                                                 },
                                    #                                                                 {
                                    #                                                                     "type": "HIGHLIGHT",
                                    #                                                                     "data": [],
                                    #                                                                     "config": highlight_config3
                                    #                                                                 },
                                    #                                                             {
                                    #                                                                     "type": "HIGHLIGHT",
                                    #                                                                     "data": [],
                                    #                                                                     "config": highlight_config4
                                    #                                                                 }
                                    #                                                             ],
                                    #                                                     )), 
                                    #                                                 ]),
                                    #             ],
                                    #             style={"textAlign": "center"}
                                    #         ),
                                    #     ],
                                    #     style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    # )
                                    #),                                                                                                        



                            #     ],
                            # style= {"padding":"15px"}
                            # ),                            
                 
                                    
                                                                               

                            

                            # ── Search & Highlight panel ─────────────────────────────────────────
                            # html.Div(style={'padding':'16px','backgroundColor':'#f7faff','border':'1px solid #ccd6f6','borderRadius':'6px','margin':'0 15px'}, children=[
                            #     html.H5("Search & Highlight in PAV Matrix", style={'marginBottom':'4px'}),
                            #     html.Small(
                            #         "Enter node IDs (e.g. 42,85,120) or a gene name/keyword. "
                            #         "Auto-detected: all-numeric tokens → node search, text → gene search (matches gene ID and product).",
                            #         style={'color':'#666'}
                            #     ),
                            #     html.Br(), html.Br(),
                            #     dbc.Row([
                            #         dbc.Col([
                            #             dcc.Input(
                            #                 id='segment-search-input', type='text',
                            #                 placeholder='Node IDs (e.g. 42,85) or gene keyword…',
                            #                 debounce=False, className='form-control'
                            #             ),
                            #         ], width=8),
                            #         dbc.Col([
                            #             html.Button('Search', id='btn-segment-search', n_clicks=0,
                            #                         className='btn btn-primary', style={'width':'100%'}),
                            #         ], width=2),
                            #         dbc.Col([
                            #             html.Button('Clear', id='btn-segment-clear', n_clicks=0,
                            #                         className='btn btn-outline-secondary', style={'width':'100%'}),
                            #         ], width=2),
                            #     ]),
                            #     html.Br(),
                            #     dcc.Loading(html.Div(id='segment-search-results')),
                            #     html.Br(),
                            #     dag.AgGrid(
                            #         id='segment-search-table',
                            #         rowData=[],
                            #         columnDefs=[
                            #             {'field': 'Node',     'headerName': 'Node',       'width': 100, 'checkboxSelection': True, 'headerCheckboxSelection': True},
                            #             {'field': 'Start',    'headerName': 'Start (bp)', 'width': 130},
                            #             {'field': 'End',      'headerName': 'End (bp)',   'width': 130},
                            #             {'field': 'Genes',    'headerName': 'Genes',      'flex': 1},
                            #             {'field': 'Products', 'headerName': 'Products',   'flex': 2},
                            #         ],
                            #         defaultColDef={'filter': 'agTextColumnFilter', 'resizable': True, 'sortable': True},
                            #         dashGridOptions={
                            #             'pagination': True, 'paginationPageSize': 20,
                            #             'animateRows': False,
                            #             'rowSelection': 'multiple',
                            #         },
                            #         style={'height': '320px', 'display': 'none'}
                            #     ),
                            #     html.Br(),
                            #     dbc.Row([
                            #         dbc.Col([
                            #             html.Button(
                            #                 '⬇ Send to Subgraph Extraction',
                            #                 id='btn-send-to-subgraph', n_clicks=0,
                            #                 className='btn btn-outline-primary btn-sm',
                            #                 style={'display': 'none'}
                            #             ),
                            #         ], width='auto'),
                            #         dbc.Col([
                            #             html.Button(
                            #                 '⬆ Show on PAV',
                            #                 id='btn-show-on-pav', n_clicks=0,
                            #                 className='btn btn-warning btn-sm',
                            #                 style={'display': 'none'}
                            #             ),
                            #         ], width='auto'),
                            #         dbc.Col([
                            #             html.Button(
                            #                 '✕ Clear PAV highlights',
                            #                 id='btn-clear-pav-highlight', n_clicks=0,
                            #                 className='btn btn-outline-secondary btn-sm',
                            #                 style={'display': 'none'}
                            #             ),
                            #         ], width='auto'),
                            #     ], className='g-2', style={'marginTop': '6px'}),
                            #     html.Div(id='send-to-subgraph-feedback', style={'color':'green','marginTop':'4px','fontSize':'0.85em'}),
                            #     html.Div(id='show-on-pav-feedback', style={'color':'#b8860b','marginTop':'4px','fontSize':'0.85em'}),
                            # ]),
                            dcc.Store(id='pav-node-names-store', data=[]),

                            html.Br(),
                            dcc.Loading(
                                                html.Div(children=[
                                                    html.Div(id='selected_node', style={"fontFamily": "Courier",'width': '60vh','margin-left': '20px'}),
                                                    
                                                ]),
                                            ),
                            html.Hr(),

                            dcc.Store(id='stored-node-id'),

                            html.Hr(),

                        #     html.Div(style={'padding': '20px', 'backgroundColor': '#f9f9f9', 'border': '1px solid #ddd'}, children=[
                        #                     html.H4("Align Sequence to Pangenome"),
                        #                     html.Small("Paste a FASTA sequence to find and extract matching subgraphs."),
                        #                     html.Br(), html.Br(),
                                            
                        #                     dbc.Row([
                        #                         dbc.Col([
                        #                             html.Label("Sequence (FASTA):"),
                        #                             dcc.Textarea(
                        #                                 id="seq-input-fasta",
                        #                                 placeholder=">seq1\nATGC...",
                        #                                 style={'width': '100%', 'height': 150},
                        #                             ),
                        #                         ], width=6),
                        #                         dbc.Col([
                        #                             html.Label("Alignment Method:"),
                        #                             dcc.RadioItems(
                        #                                 id="align-method",
                        #                                 options=[
                        #                                     {'label': 'Vg Giraffe', 'value': 'giraffe'},
                        #                                     {'label': 'Bandage (BLAST)', 'value': 'bandage'}
                        #                                 ],
                        #                                 value='giraffe',
                        #                                 inline=True,
                        #                                 labelStyle={'marginRight': '10px'}
                        #                             ),
                        #                             html.Br(),
                                                    
                        #                             html.Div(id="giraffe-options", children=[
                        #                                 html.Label("Read Type:"),
                        #                                 dcc.Dropdown(
                        #                                     id="seq-read-type",
                        #                                     options=[{'label': 'Long Reads', 'value': 'long'}, {'label': 'Short Reads', 'value': 'short'}],
                        #                                     value='long'
                        #                                 ),
                        #                             ]),
                                                    
                        #                             html.Div(id="bandage-options", style={'display': 'none'}, children=[
                        #                                 dbc.Button("Blast Settings", id="btn-collapse-blast", size="sm", color="info", className="mb-2", outline=True),
                        #                                 dbc.Collapse(
                        #                                     dbc.Card(dbc.CardBody([
                        #                                         html.Small("Blast Params (--blastp value)"),
                        #                                         dcc.Input(id="bandage-blastp", type="text", placeholder='e.g. "-word_size 11"', className="form-control mb-1", style={'fontSize': '0.8em'}),
                                                                
                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Ident %"), dcc.Input(id="bandage-ifilter", type="number", value=0, min=0, max=100, placeholder="0-100", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Cov %"), dcc.Input(id="bandage-qcfilter", type="number", value=0, min=0, max=100, placeholder="0-100", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),

                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("E-value"), dcc.Input(id="bandage-evfilter", type="text", value="1e1", placeholder="1e1", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Min Len"), dcc.Input(id="bandage-alfilter", type="number", value=0, placeholder="bp", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),
                                                                
                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("BitScore"), dcc.Input(id="bandage-bsfilter", type="number", value=0, placeholder="min score", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ]),

                        #                                     ], style={'padding': '10px'})),
                        #                                     id="collapse-blast",
                        #                                     is_open=False,
                        #                                 ),
                        #                                 html.Br(),
                        #                                 dbc.Button("Query Path Settings", id="btn-collapse-qpaths", size="sm", color="info", className="mb-2", outline=True),
                        #                                 dbc.Collapse(
                        #                                     dbc.Card(dbc.CardBody([
                        #                                         html.Small("BLAST query paths"),
                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Path nodes"), dcc.Input(id="bandage-pathnodes", type="number", value=6, min=1, max=50, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Min path cov"), dcc.Input(id="bandage-minpatcov", type="number", value=0.9, min=0.3, max=1, step=0.01, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),

                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Min hit cov"), dcc.Input(id="bandage-minhitcov", type="number", value=0.9, min=0.3, max=1, step=0.01, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Min mean id"), dcc.Input(id="bandage-minmeanid", type="number", value=0.5, min=0, max=1, step=0.01, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),

                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Max e-value product"), dcc.Input(id="bandage-maxevprod", type="text", value="1e-10", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Min path len"), dcc.Input(id="bandage-minpatlen", type="number", value=0.95, min=0, step=0.01, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),

                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Max path len"), dcc.Input(id="bandage-maxpatlen", type="number", value=1.05, min=0, step=0.01, className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                             dbc.Col([html.Small("Min len discrepancy"), dcc.Input(id="bandage-minlendis", type="number", placeholder="off", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ], className="mb-1"),

                        #                                         dbc.Row([
                        #                                             dbc.Col([html.Small("Max len discrepancy"), dcc.Input(id="bandage-maxlendis", type="number", placeholder="off", className="form-control", style={'fontSize': '0.8em'})], width=6),
                        #                                         ]),
                        #                                     ], style={'padding': '10px'})),
                        #                                     id="collapse-qpaths",
                        #                                     is_open=False,
                        #                                 ),
                        #                                 html.Br(),
                        #                                 html.Small("Top hits to extract"),
                        #                                 dcc.Input(
                        #                                     id="bandage-topn",
                        #                                     type="number",
                        #                                     min=1,
                        #                                     placeholder="e.g. 5",
                        #                                     className="form-control",
                        #                                     style={'fontSize': '0.8em', 'width': '140px'}
                        #                                 )
                        #                             ]),
                        #                     html.Hr(),
                        #         html.Label("Context Settings (Choose one):"),
                        #         dbc.Row([
                        #             dbc.Col([
                        #                 html.Small("Steps (Nodes)"),
                        #                 dcc.Input(id="seq-context", type="number", value=1, min=0, className="form-control"),
                        #             ], width=6),
                        #             dbc.Col([
                        #                 html.Small("Distance (bp)"),
                        #                 dcc.Input(id="seq-context-bp", type="number", placeholder="e.g 1000", min=0, step=100, className="form-control"),
                        #             ], width=6),
                        #         ]),
                        #         html.Br(),
                        #         html.Button("Align & Extract Hits", id="btn-align-sequence", className="btn btn-success", style={"marginTop": "10px", "width": "100%"}),
                        #     ], width=5)
                        # ]),
                                            
                        #                     html.Hr(),
                                            
                        #                     dcc.Loading(
                        #                         id="loading-alignment",
                        #                         type="default",
                        #                         children=[
                        #                             html.Div(id="alignment-results-container", style={'display': 'none'}, children=[
                        #                                 html.Div(id="alignment-error"),
                        #                                 html.H5("Alignment Hits"),
                        #                                 dbc.Row([
                        #                                     dbc.Col([
                        #                                         html.Label("Select Hit to Visualize:"),
                        #                                         dcc.Dropdown(id="hit-selector", options=[], placeholder="Select a hit...")
                        #                                     ], width=6),
                        #                                     dbc.Col([
                        #                                         html.Label("Visualizer:"),
                        #                                         dcc.Dropdown(
                        #                                             id="hit-viz-type",
                        #                                             options=[
                        #                                                 {'label': 'ODGI (PNG)', 'value': 'odgi'},
                        #                                                 {'label': 'Bandage (SVG)', 'value': 'bandage'}
                        #                                             ],
                        #                                             value='odgi'
                        #                                         )
                        #                                     ], width=4)
                        #                                 ]),
                        #                                 html.Br(),
                        #                                 html.Div(id="hit-metrics-area"),
                        #                                 html.Br(),
                        #                                 dcc.Loading(html.Div(id="hit-visualization-area"))
                        #                             ]),
                        #                         ]
                        #                     ),
                        #                     dcc.Store(id='store-alignment-hits'),
                        #                     dcc.Store(id='store-alignment-path')
                        #                 ])
                                 ]), 
                            
                        # ── Hierarchical clustering of genomes based on the segment PAV ──────────
                        # Same procedure as for the gene PAV (Manhattan + hclust "ward.D" tree, PCA)
                        
                        ]),
                        ]), 
                dcc.Tab(label='Core-SNPs', id='tab_snps', style=marker_tab_style, selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[


                    dbc.Row(
                                [
                                    html.Div(id='nb_of_genomes3', style={"display": "none"}),
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#10B981"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_snps', style={"fontSize": "42px","fontWeight": "bold","color": "#10B981"}),
                                                    html.Div("SNPs")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={"height": "8px", "backgroundColor": "#8B5CF6"}),
                                            dbc.CardBody(
                                                [
                                                    html.H2("0", id='nb_of_indels', style={"fontSize": "42px","fontWeight": "bold","color": "#8B5CF6"}),
                                                    html.Div("Insertions / deletions")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                                                         
                                ],
                            style= {"padding":"15px"}
                            ),

                    dcc.Tabs(id='tab3', style=tabs_styles, children=[
                        
                        dcc.Tab(label='Genotyping matrix', style=tab_style, selected_style=tab_selected_style, children=[
                            html.Div(id='genotypingmatrix_tab_content', children=[
                                analysis_level(1, "Exploration", "statistics, tables and figures of the selected genomes", [html.Br(),

                                dbc.Row(
                                        [
                                            dbc.Col(dbc.Card(
                                                [
                                                    dbc.CardBody(
                                                        [
                                                            fullscreen_graph("VCF_graph",height="600px")
                                                        ],
                                                        style={"textAlign": "center"}
                                                    ),
                                                ],
                                                style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                            )),                                                                                                      
                                                        
                                        ],
                                        style= {"padding":"15px"}
                                ),

                                # ── List of SNPs (variation, MAF) in 3 tables + popup, same principle as genes/segments ──
                                dcc.Store(id="selected-cell-snp"),
                                dbc.Row(
                                    [
                                        dbc.Col(dbc.Card(
                                            [
                                                dbc.CardBody(
                                                    [
                                                        html.Small("Click on a row (or on a cell of the genotyping matrix) to display the details of the SNP.", style={"color": "grey"}),
                                                        dcc.Loading(html.Div(children=[
                                                            html.H5("All variants", id="nb_of_snps_all", style={"color": "green"}),
                                                            html.Div(id="snps_list_summary", style={"marginBottom": "8px"}),
                                                            dag.AgGrid(
                                                                id="table_snps_list",
                                                                rowData=[],
                                                                columnDefs=columnDefs_snps,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.SNP",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                            html.Button("Download table", id="download_table_snps_list", className="thin-button", n_clicks=0),
                                                            dcc.Download(id="download-snps-list"),


                                                            html.H5("Strain-specific SNPs", id="nb_of_snps_pattern", style={"color": "red", "marginTop": "15px"}),
                                                            dag.AgGrid(
                                                                id="table_snps_pattern",
                                                                rowData=[],
                                                                columnDefs=columnDefs_snps,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.SNP",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                            html.Button("Download table", id="download_table_snps_pattern", className="thin-button", n_clicks=0),
                                                            dcc.Download(id="download-snps-pattern"),

                                                            html.H5("SNPs respecting opposite pattern", id="nb_of_snps_opposite", style={"color": "purple", "marginTop": "15px"}),
                                                            dag.AgGrid(
                                                                id="table_snps_opposite",
                                                                rowData=[],
                                                                columnDefs=columnDefs_snps,
                                                                defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                                                getRowId="params.data.SNP",
                                                                dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False, "rowSelection": "single"},
                                                                style={"height": "250px", "width": "100%"},
                                                            ),
                                                            html.Button("Download table", id="download_table_snps_opposite", className="thin-button", n_clicks=0),
                                                            dcc.Download(id="download-snps-opposite"),
                                                        ])),
                                                    ],
                                                    style={"textAlign": "left"}
                                                ),
                                            ],
                                            style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                        ), width=6),
                                        dbc.Col(dbc.Card([dbc.CardBody([
                                            html.Div("Variants positioned on the reference sequence(s) of the VCF"),
                                            html.Div([
                                                html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#10B981",'borderRadius': '3px','marginRight': '6px'}),
                                                html.Span("SNP density", style={'marginRight': '20px'}),
                                                html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "#8B5CF6",'borderRadius': '3px','marginRight': '6px'}),
                                                html.Span("Indel density", style={'marginRight': '20px'}),
                                                html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "red",'borderRadius': '3px','marginRight': '6px'}),
                                                html.Span("Strain-specific / pattern", id="circos_snps_legend_pattern", style={'marginRight': '20px'}),
                                                html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': "purple",'borderRadius': '3px','marginRight': '6px'}),
                                                html.Span("Opposite pattern", style={'marginRight': '20px'}),
                                            ]),
                                            dcc.Loading(dash_bio.Circos(
                                                id="circos-snps",
                                                layout=[],
                                                config=layout_config,
                                                tracks=[],
                                                style={"height": "800px"},
                                            )),
                                        ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}), width=6),
                                    ],
                                    style= {"padding":"15px"}
                                )]),
analysis_level(2, "Downstream analyses", "computed on the rows displayed or selected in the tables above", [html.Div(analysis_bar_snps(), style={'paddingLeft': '30px', 'paddingRight': '30px', 'paddingBottom': '10px'}),
html.Div(id='snps-snmf-results', style={'display': 'none', 'paddingLeft': '15px'}, children=[
    html.H5(id='snps-snmf-header', style={'color': '#1f4e79', 'paddingTop': '10px'}),
    html.H5("Population structure (sNMF)", style={'paddingTop': '10px'}),
    dbc.Row([
        dbc.Col(dbc.Card([dbc.CardBody([dcc.Graph(id='sNMF')], style={"textAlign": "center"})],
                         style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
        dbc.Col(dbc.Card([dbc.CardBody([dcc.Graph(id='sNMF_cross_entropy', style={'height': '370px'}),
                                         dcc.Graph(id='sNMF_assignment', style={'height': '400px'})], style={"textAlign": "center"})],
                         style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
    ], style={"padding": "15px"}),
    html.Div([
        html.Span("Color all figures by:", className="fw-bold"),
        dcc.Dropdown(['Country', 'Population as defined by sNMF'], value='Population as defined by sNMF', id='colorizing_pca',
                     clearable=False, style={'width': '300px'}),
        html.Small("(PCA, SNP-based tree, haplotype network)", style={"color": "grey"}),
    ], style={"display": "flex", "alignItems": "center", "gap": "10px", "paddingLeft": "15px"}),
    dbc.Row([
        dbc.Col(dbc.Card([dbc.CardBody([
            html.H5("PCA"),
            html.Div([
                html.Span("Axes:", className="fw-bold"),
                dcc.Dropdown(['2D', '3D'], value='2D', id='dimension_pca', clearable=False, style={'width': '80px', 'textAlign': 'left'}),
            ], id='pca_tab_content', style={"display": "flex", "alignItems": "center", "gap": "8px", "justifyContent": "center"}),
            dcc.Loading(dcc.Graph(id='PCA', style={'height': '650px'})),
        ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}), width=5),
        dbc.Col(dbc.Card([dbc.CardBody([
            html.H5("SNP-based distance tree"),
            html.Div(dcc.Dropdown(['Country', 'Population as defined by sNMF'], value='Population as defined by sNMF', id='colorizing_tree'),
                     id='snptree_tab_content', style={"display": "none"}),
            dcc.Loading(html.Iframe(id='iframe-snptree', style={'width': '100%', 'height': '650px', 'border': 'none'})),
            html.Button("Download tree (Newick)", id="download_tree_newick_snps", className="thin-button", n_clicks=0,
                        title="Neighbour-joining tree in Newick format (.nwk), readable by iTOL, FigTree, MEGA, R ape…"),
            dcc.Download(id="download-tree-newick-snps"),
        ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}), width=4),
        dbc.Col(dbc.Card([dbc.CardBody([
            html.H5("Assignation to populations"),
            html.Small("sNMF population (highest K) of each genome", style={"color": "grey"}),
            dcc.Loading(dag.AgGrid(
                id="table_snmf_assignation",
                rowData=[],
                columnDefs=[{"field": "strain", "flex": 2, "minWidth": 120},
                            {"field": "population", "headerName": "Population", "flex": 1, "minWidth": 90},
                            {"field": "ancestry", "headerName": "Ancestry", "flex": 1, "minWidth": 80}],
                defaultColDef={"filter": True, "sortable": True, "resizable": True},
                dashGridOptions={"pagination": True, "animateRows": False},
                style={"height": "600px"},
            )),
            html.Button("Download table", id="download_table_snmf_assignation", className="thin-button", n_clicks=0),
            dcc.Download(id="download-snmf-assignation"),
        ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)", "height": "100%"}), width=3),
    ], style={"padding": "15px"}),
    dbc.Row([dbc.Col(dbc.Card([dbc.CardBody([
        html.H5("Haplotype network"),
        html.Small("Genomes sharing exactly the same alleles at the analysed SNPs form a haplotype. "
                   "Distance between haplotypes = number of allelic differences (SNPs with missing data are ignored); "
                   "network = minimum spanning tree.", style={"color": "grey"}),
        html.Div([
            html.Span("Node labels:", className="fw-bold"),
            dcc.RadioItems(id='haplo-labels-snps', options=[{"label": " Haplotypes", "value": "haplotype"}, {"label": " Genomes", "value": "genomes"}],
                           value='haplotype', inline=True, inputStyle={"marginLeft": "10px"}),
        ], style={"display": "flex", "alignItems": "center", "gap": "10px", "justifyContent": "center", "margin": "10px"}),
        html.Div(id='haplo-network-snps-info', style={"color": "grey"}),
        dcc.Loading(html.Img(id='haplo-network-snps', style={"width": "90%", "height": "auto"})),
    ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}))],
        style={"padding": "15px"}),
    dbc.Row([dbc.Col(dbc.Card([dbc.CardBody([
        html.H5("Geographic distribution of sNMF populations"),
        html.Small("Each pie chart = the genomes of one location (GPS coordinates, or country); "
                   "slices = sNMF population (highest K) of these genomes.", style={"color": "grey"}),
        dcc.Loading(html.Div(id='geo_pie_snmf')),
    ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}))],
        style={"padding": "15px"}),
    analysis_level(3, "Population genetics", "per group: diversity statistics, FST and group-specific variants", [popgen_bar(), popgen_results_layout()]),

])]),

                                dbc.Modal([
                                    dbc.ModalHeader(dbc.ModalTitle(id="detail-title-snp")),
                                    dbc.ModalBody([
                                        dcc.Loading(html.Div(id="detail-table-container-snp")),
                                        html.Hr(),
                                        dbc.Button(
                                            "Close and highlight SNPs sharing the same genotype pattern",
                                            id="activate_pattern_snp",
                                            color="primary",
                                            className="me-2"
                                        ),
                                    ])
                                ], id="detail-modal-snp", is_open=False, size="xl"),

                            ], style={"paddingLeft": "15px"}
                            ),
                            
                        ]),
                        
                    ]),
                    
                ]),
                dcc.Tab(label='Repeats (MLVA)', id='tab_repeats', style=marker_tab_style, selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[
                    html.Div(id='mlva_tab_content', children=[
                        analysis_level(1, "Exploration", "statistics, tables and figures of the selected genomes", [html.Br(),
                        
                        dbc.Row(
                                [
                                    html.Div(id='nb_of_genomes4', style={"display": "none"}),
                                    dbc.Col(dbc.Card(
                                        [
                                            html.Div(style={
                                                "height": "8px",
                                                "backgroundColor": "#10B981"
                                            }),
                                            dbc.CardBody(
                                                [
                                                    html.H2("158", id='nb_of_vntr', style={"fontSize": "42px","fontWeight": "bold","color": "#10B981"}),
                                                    html.Div("VNTR loci")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                                                         
                                ],
                            style= {"padding":"15px"}
                            ),
                            dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    fullscreen_graph("graph_mlva",height="600px")
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                      
                                                
                                ],
                                style= {"padding":"15px"}
                            ),
                            dbc.Row([
                                dbc.Col(dbc.Card([dbc.CardBody([
                                    html.Small("Click on rows (or use the checkboxes) to select the loci of interest; 'Select all' selects the loci displayed after filtering. "
                                               "or simply filter the columns: the heatmap and the analyses below use the ticked loci, "
                                               "or all the loci displayed in the table when none is ticked.", style={"color": "grey"}),
                                    html.H5("VNTR loci", id="nb_of_vntr_table", style={"color": "green"}),
                                    dcc.Loading(dag.AgGrid(
                                        id="mlva_table",
                                        columnDefs=columnDefs2,
                                        rowData=[],
                                        getRowId="params.data.ID",
                                        defaultColDef={"sortable": True, "resizable": True, "filter": True},
                                        selectedRows=[],
                                        dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False,
                                                         "rowSelection": "multiple", "rowMultiSelectWithClick": True},
                                        style={"height": "700px", "width": "100%"},
                                    )),
                                    html.Button("Select all", id="select-all-vntr", className="thin-button", n_clicks=0),
                                    html.Button("Deselect all", id="deselect-all-vntr", className="thin-button", n_clicks=0),
                                    html.Button("Download matrix", id="btn-download", className="thin-button", n_clicks=0),
                                    dcc.Download(id="download-dataframe"),
                                    html.Button("Update heatmap with the loci displayed in the table", id='submit-vntr', className="thin-button", n_clicks=0),
                                    # search of a sequence in the flanking sequences of the VNTR loci
                                    html.Div([
                                        html.Span("Search a sequence in the flanking regions:", className="fw-bold", style={"marginRight": "8px"}),
                                        dcc.Input(id="vntr_seq_search", type="text", placeholder="e.g. ACGTTGCAGGCT (min 8 nt, both strands)",
                                                  debounce=True, style={"width": "340px", "fontFamily": "monospace", "marginRight": "6px"}),
                                        html.Button("Search", id="vntr_seq_search_btn", className="thin-button", n_clicks=0),
                                    ], style={"marginTop": "15px", "display": "flex", "alignItems": "center", "flexWrap": "wrap"}),
                                    html.Div(id="vntr_seq_search_results", style={"marginTop": "8px", "fontSize": "0.9em"}),
                                    dcc.Store(id="vntr_search_hits", data=[]),
                                ], style={"textAlign": "left"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}), width=5),
                                # circos: VNTR loci positioned on the reference genome (flanking sequences searched in
                                # the GenBank sequence of the reference); click on a locus -> detail below
                                dbc.Col(dbc.Card([dbc.CardBody([
                                    html.Div("VNTR loci positioned on the reference genome", style={"fontWeight": "bold"}),
                                    html.Div(id="circos_vntr_info", style={"color": "grey", "fontSize": "0.85em"}),
                                    html.Div([
                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': VNTR_CIRCOS_COLORS["all"],'borderRadius': '50%','marginRight': '5px'}),
                                        html.Span("VNTR loci (radius = HGDI, 0 inside / 1 outside)", style={'marginRight': '12px'}),
                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': VNTR_CIRCOS_COLORS["selected"],'borderRadius': '50%','marginRight': '5px'}),
                                        html.Span("Ticked / filtered loci", style={'marginRight': '12px'}),
                                        html.Span(style={'display': 'inline-block','width': '10px','height': '10px','backgroundColor': VNTR_CIRCOS_COLORS["search"],'borderRadius': '50%','marginRight': '5px'}),
                                        html.Span("Sequence search hits"),
                                    ], style={"fontSize": "0.85em"}),
                                    dcc.Loading(dash_bio.Circos(
                                        id="circos-vntr",
                                        layout=[],
                                        config=layout_config,
                                        selectEvent={"0": "click", "1": "click", "2": "click"},
                                        tracks=[],
                                        style={"height": "800px"},
                                    ), style={"overflowX": "auto"}),
                                    html.Small("Click on a locus to display its details and flanking sequences.", style={"color": "grey"}),
                                    html.Div(id="vntr_detail", style={"textAlign": "left", "marginTop": "8px"}),
                                ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}), width=7),
                            ], style= {"padding":"15px"})]),
                        analysis_level(2, "Downstream analyses", "computed on the rows displayed or selected in the tables above", [html.Div(analysis_bar("repeats", [
                            html.Button("Hierarchical clustering", id="run-clustering-repeats", className="pe-btn-cta", n_clicks=0),
                        ]), style={'paddingRight': '30px', 'paddingBottom': '10px'}),
                        html.Div(id='repeats-clustering-results', style={'display': 'none'}, children=[
                            html.H5(id='repeats-clustering-header', style={'color': '#1f4e79', 'paddingTop': '10px'}),
                            dbc.Row([
                                dbc.Col([dbc.Label("Hierarchical Clustering method", className="fw-bold"),
                                         dcc.Dropdown(id="clustering-method-repeats",
                                                      options=[{"label": "Tree height threshold", "value": "distance"},
                                                               {"label": "Number of clusters", "value": "maxclust"}],
                                                      value="maxclust", clearable=False)], width=3),
                                dbc.Col([dbc.Label("Number of clusters", id="clustering-parameter-label-repeats", className="fw-bold"),
                                         dbc.Input(id="clustering-parameter-repeats", type="number", value=2, min=2, step=1),
                                         dbc.FormText("Number of clusters to generate.", id="clustering-parameter-help-repeats")], width=2),
                                dbc.Col([dbc.Label("Distance between genomes", className="fw-bold"),
                                         dcc.Dropdown(id="repeats-distance",
                                                      options=[{"label": "Categorical (proportion of loci with a different number of repeats)", "value": "hamming"},
                                                               {"label": "Manhattan (sum of the differences in number of repeats)", "value": "cityblock"}],
                                                      value="hamming", clearable=False)], width=3),
                                dbc.Col([dbc.Label("Color all figures by:", className="fw-bold"),
                                         dcc.Dropdown(['HierarchicalClustering', 'Country'], value='HierarchicalClustering',
                                                      id='colorizing-repeats', clearable=False)], width=2),
                                dbc.Col(html.Button("Recalculate with these parameters", id="recalculate-clustering-repeats",
                                                    className="thin-button", n_clicks=0), width=2, style={"alignSelf": "end"}),
                            ], style={"paddingRight": "15px"}),
                            dbc.Row([
                                dbc.Col(dbc.Card([dbc.CardBody([dcc.Loading(dcc.Graph(id='pcoa-repeats', style={'width': '100%', 'height': '700px'}))],
                                                               style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                                dbc.Col(dbc.Card([dbc.CardBody([dcc.Loading(html.Iframe(id='iframe-content-repeats', style={'width': '100%', 'height': '700px', 'border': 'none'})),
                                                                html.Button("Download tree (Newick)", id="download_tree_newick_repeats", className="thin-button", n_clicks=0,
                                                                            title="Tree in Newick format (.nwk), readable by iTOL, FigTree, MEGA, R ape…"),
                                                                dcc.Download(id="download-tree-newick-repeats")],
                                                               style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                                dbc.Col(dbc.Card([dbc.CardBody([
                                    html.H5("Assignation to clusters"),
                                    dcc.Loading(dag.AgGrid(id="table_clustering_assignation-repeats", rowData=[], columnDefs=columnDefs6,
                                                           defaultColDef={"filter": True, "sortable": True},
                                                           dashGridOptions={"pagination": True, "animateRows": False},
                                                           style={'height': '620px'})),
                                    html.Button("Download table", id="download_table_assignation-repeats", className="thin-button", n_clicks=0),
                                    dcc.Download(id="download-assignation-repeats"),
                                ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"})),
                            ], style={"padding": "15px"}),
                            dbc.Row([dbc.Col(dbc.Card([dbc.CardBody([
                                html.H5("Haplotype network"),
                                html.Small("Genomes sharing exactly the same number of repeats at all the selected loci form a haplotype. "
                                           "Distance between haplotypes = sum of the differences in number of repeats (Manhattan); "
                                           "network = minimum spanning tree.", style={"color": "grey"}),
                                html.Div([
                                    html.Span("Node labels:", className="fw-bold"),
                                    dcc.RadioItems(id='haplo-labels-repeats', options=[{"label": " Haplotypes", "value": "haplotype"}, {"label": " Genomes", "value": "genomes"}],
                                                   value='haplotype', inline=True, inputStyle={"marginLeft": "10px"}),
                                ], style={"display": "flex", "alignItems": "center", "gap": "10px", "justifyContent": "center", "margin": "10px"}),
                                html.Div(id='haplo-network-repeats-info', style={"color": "grey"}),
                                dcc.Loading(html.Img(id='haplo-network-repeats', style={"width": "90%", "height": "auto"})),
                            ], style={"textAlign": "center"})], style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}))], style={"padding": "15px"}),
                        ])]),
                    ], style={"paddingLeft": "15px"}
                     ), 
                ]),
                
                dcc.Tab(label='ANI', id='tab_ani', style=marker_tab_style, selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[
                    html.Br(),
                    dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    html.Div([
                                                        html.Button("Download ANI matrix (text)", id="download_ani_matrix_btn", className="thin-button", n_clicks=0),
                                                        html.Button("Download ANI pairwise values (text)", id="download_ani_pairwise_btn", className="thin-button", n_clicks=0, style={"marginLeft": "10px"}),
                                                        dcc.Download(id="download-ani-matrix"),
                                                        dcc.Download(id="download-ani-pairwise"),
                                                    ], style={"textAlign": "right", "marginBottom": "10px"}),
                                                    dcc.Graph(id='graph_ANI')
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                      
                                                
                                ],
                                style= {"padding":"15px"}
                    ),                
                    ]),
                dcc.Tab(label='Defense systems', id='tab_defense', style=marker_tab_style, selected_style=marker_tab_selected_style, className='marker-tab', selected_className='marker-tab--selected', children=[
                    html.Br(),
                    dbc.Row(
                                [
                                    dbc.Col(dbc.Card(
                                        [
                                            dbc.CardBody(
                                                [
                                                    dcc.Graph(id='graph_defense',style={"height": "800px"})
                                                ],
                                                style={"textAlign": "center"}
                                            ),
                                        ],
                                        style={"borderRadius": "16px","overflow": "hidden","border": "none","boxShadow": "0 6px 15px rgba(0,0,0,.15)"}
                                    )),                                                                                                      
                                                
                                ],
                                style= {"padding":"15px"}
                    ),                
                    ]),                
            ]),

        ]),

        html.Div(id="update-status", style={"marginTop": "0.5rem"}),
        html.Hr(),
        # --- conteneur pour les onglets (vide au départ) ---
        dcc.Loading(
            id="loading-tabs",
            type="circle",
            children=html.Div(id="tabs-container")
        )
    ]


    return html.Div(children)


# Bascule entre la heatmap PAV et l'Upset plot, sur la meme page (meme onglet).
@app.callback(
    Output('pav_graph_container', 'style'),
    Output('upset_graph_container', 'style'),
    Output('pav_controls_container', 'style'),
    Output('stats_container', 'style'),
    Output('pav_upset_card_row', 'style'),
    Output('pav_search_container', 'style'),
    Output('pav_search_status', 'style'),
    Input('display_type', 'value'),
)
def toggle_pav_upset_display(display_type):
    hidden = {'display': 'none'}
    card_row = {"padding": "15px"}
    search_style = {"display": "flex", "alignItems": "flex-end", "gap": "10px", "flexWrap": "wrap", "marginTop": "8px"}
    status_style = {'marginTop': '4px', 'fontSize': '13px', 'color': '#555'}
    if display_type == 'Upset plot':
        return hidden, {'display': 'block'}, hidden, hidden, card_row, hidden, hidden
    if display_type == 'Statistics':
        return hidden, hidden, hidden, {'display': 'block'}, hidden, hidden, hidden
    return {'display': 'block'}, hidden, {"display": "flex","alignItems": "center", "gap": "10px"}, hidden, card_row, search_style, status_style


# Meme bascule PAV matrix / Upset plot, appliquee cette fois aux segments
# (noeuds du graphe pangenomique) plutot qu'aux genes.
@app.callback(
    Output('pav_graph_segments_container', 'style'),
    Output('upset_graph_segments_container', 'style'),
    Output('stats_segments_container', 'style'),
    Output('pav_upset_segments_card_row', 'style'),
    Input('display_type_segments', 'value'),
)
def toggle_pav_upset_display_segments(display_type):
    hidden = {'display': 'none'}
    card_row = {"padding": "15px"}
    if display_type == 'Upset plot':
        return hidden, {'display': 'block'}, hidden, card_row
    if display_type == 'Statistics':
        return hidden, hidden, {'display': 'block'}, hidden
    return {'display': 'block'}, hidden, hidden, card_row





# Boutons "Tout sélectionner" / "Tout désélectionner" pour la table des souches/génomes.
# rowMultiSelectWithClick=True (ci-dessus) permet deja de cocher/decocher une ligne
# d'un simple clic (sans Ctrl) ; ces deux boutons couvrent le cas "tout d'un coup".
app.clientside_callback(
    """
    function(n_select, n_deselect, rows) {
        const dc = window.dash_clientside;
        const trig = (((dc.callback_context.triggered || [])[0] || {}).prop_id || "").split(".")[0];
        const select = (trig === "select-all-strains");
        if (trig !== "select-all-strains" && trig !== "deselect-all-strains") { throw dc.PreventUpdate; }
        // selectedRows set explicitly so that the dependent callbacks (map, analyses) are triggered
        return select ? (rows || []) : [];
    }
    """,
    Output('metadata_table', 'selectedRows'),
    Input('select-all-strains', 'n_clicks'),
    Input('deselect-all-strains', 'n_clicks'),
    State('metadata_table', 'rowData'),
    prevent_initial_call=True
)


# Compared group (secondary selection) <-> specific_to (value used by the analyses).
# Sources: "Compared group" checkboxes, manual list, "Clear group", or specific_to set by other
# callbacks (heatmap / upset patterns), which updates the checkboxes. Only selected genomes can
# be in the group: deselecting a genome removes it from the group.
@app.callback(
    Output("specific_to", "value", allow_duplicate=True),
    Output("metadata_table", "rowTransaction"),
    Output("group_summary", "children"),
    Output("group_manual_list", "value"),
    Input("metadata_table", "cellValueChanged"),
    Input("metadata_table", "selectedRows"),
    Input("group_apply_list", "n_clicks"),
    Input("group_clear", "n_clicks"),
    Input("specific_to", "value"),
    State("metadata_table", "rowData"),
    State("group_manual_list", "value"),
    prevent_initial_call=True
)
def sync_compared_group(cell_changed, selected_rows, n_apply, n_clear, specific_to, row_data, manual_list):
    trig = ctx.triggered_id
    row_data = row_data or []
    selected = {str(r.get("Strain name")) for r in (selected_rows or [])}
    names_in_order = [str(r.get("Strain name")) for r in row_data]
    current = {str(r.get("Strain name")) for r in row_data if r.get("Group")}
    messages = []

    if trig == "group_clear":
        group = set()
    elif trig == "group_apply_list":
        items = [x.strip() for x in re.split(r"[\n,;\t]+", manual_list or "") if x.strip()]
        lower = {n.lower(): n for n in names_in_order}
        group, unknown, not_selected = set(), [], []
        for item in items:
            name = item if item in names_in_order else lower.get(item.lower())
            if name is None:
                unknown.append(item)
            elif name not in selected:
                not_selected.append(name)
            else:
                group.add(name)
        if unknown:
            messages.append(html.Div("Unknown genomes (ignored): " + ", ".join(unknown), style={"color": "red"}))
        if not_selected:
            messages.append(html.Div("Genomes not selected in the table (ignored): " + ", ".join(not_selected), style={"color": "#b8860b"}))
    elif trig == "specific_to":
        group = {str(x) for x in (specific_to or [])}
    else:
        # checkbox edited, or selection changed
        group = set(current)
        if trig == "metadata_table" and ctx.triggered and "cellValueChanged" in ctx.triggered[0]["prop_id"]:
            # the event carries the edited row (list of events in recent dash-ag-grid, dict before)
            events = cell_changed if isinstance(cell_changed, list) else [cell_changed or {}]
            for ev in events:
                if ev.get("colId") != "Group":
                    continue
                name = str((ev.get("data") or {}).get("Strain name"))
                if ev.get("value"):
                    group.add(name)
                else:
                    group.discard(name)
    group &= selected

    # checkboxes to update
    updates = []
    for r in row_data:
        flag = str(r.get("Strain name")) in group
        if bool(r.get("Group")) != flag:
            updates.append(dict(r, Group=flag))
    transaction = {"update": updates} if updates else no_update

    ordered = [n for n in names_in_order if n in group]
    if trig == "specific_to" or sorted(ordered) == sorted(str(x) for x in (specific_to or [])):
        new_specific_to = no_update
    else:
        new_specific_to = ordered

    if ordered:
        summary = [html.Div(f"Compared group: {len(ordered)} genome(s) vs {len(selected) - len(ordered)} other selected genome(s)",
                            style={"color": "red", "fontWeight": "600"})]
    else:
        summary = [html.Div("No compared group: core-genes and strain-specific genes are computed.", style={"color": "grey"})]

    # the text area always shows the current group (one genome per line), so it can be edited
    # by hand and re-applied with "Apply list"
    text = "\n".join(ordered)
    new_text = no_update if text == (manual_list or "").strip() else text
    return new_specific_to, transaction, summary + messages, new_text


# Header of the metadata panel: number of selected genomes / total
app.clientside_callback(
    """
    function(selected, rows) {
        const n = (selected || []).length;
        const total = (rows || []).length;
        return "Genomes: " + n + " / " + total + " selected";
    }
    """,
    Output('nb_genomes_metadata', 'children'),
    Input('metadata_table', 'selectedRows'),
    State('metadata_table', 'rowData'),
)


# Carte geographique : camemberts par pays montrant la proportion des
# clusters (HierarchicalClustering) parmi les souches de ce pays.
@app.callback(
    Output('geo_pie_clusters', 'children'),
    Input('table_clustering_assignation', 'rowData'),
    Input('tab2', 'value'),
    Input('map_location_mode', 'value'),
    State('current_session', 'value'),
)
def update_geo_pie_clusters(rowData, tab_value, location_mode, session):
    dprint("recalculate map...")
    dprint(tab_value)
    dprint(rowData)

    if not rowData:
        return html.Div("Clustering not computed yet.", style={"padding": "20px"})
    return build_geo_pie_clusters(session, location_mode=location_mode)



############################################################
# Gene neighborhood of a cluster (clinker viewer)
############################################################
CLINKER_TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "template_clinker.html")
# extract_subgraphs.sh is called from the folder of this file (whatever the launch folder)
APP_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CLINKER_DEFAULT_FLANK = 5          # neighbor genes drawn on each side of the gene of the reference
CLINKER_MAX_FLANK = 30
CLINKER_MAX_GENOMES = 50           # genomes drawn at most
CLINKER_MAX_LOCI_PER_GENOME = 3    # copies of the cluster drawn per genome (duplications)
CLINKER_MAX_LINKS = 30000


def _clinker_norm_id(gene_id):
    return str(gene_id).strip().replace("|", "_").replace(":", "_")


def _clinker_cluster_key(cluster):
    """'CLUSTER0012' -> '12' (same rule as ClinkerPlotFromMatrix.pl)."""
    c = str(cluster).strip()
    if c.upper().startswith("CLUSTER"):
        c = c[7:].lstrip("0") or "0"
    return c


def _clinker_read_matrix(matrix_file, strains):
    """Read 1.Orthologs_Cluster.txt for the given strains (all if empty).
    Returns (strains kept in the matrix order, {cluster: {strain: [genes]}}, {norm gene id: cluster})."""
    clusters, gene2cluster = {}, {}
    with open(matrix_file, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        wanted = set(strains or [])
        cols = [(j, s) for j, s in enumerate(header) if j > 0 and (not wanted or s in wanted)]
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if not parts or not parts[0]:
                continue
            cl = parts[0]
            row = {}
            for j, s in cols:
                if j >= len(parts):
                    continue
                cell = parts[j].strip()
                if not cell or cell == "-":
                    continue
                genes = [g.strip() for g in cell.split(",") if g.strip() and g.strip() != "-"]
                if genes:
                    row[s] = genes
                    for g in genes:
                        gene2cluster[(s, _clinker_norm_id(g))] = cl
            if row:
                clusters[cl] = row
    return [s for _, s in cols], clusters, gene2cluster


def _clinker_gene_file(genomes_dir, strain):
    for suffix in (".ptt", ".gb.ptt", ".2.ptt", ".gff"):
        f = os.path.join(genomes_dir, strain + suffix)
        if os.path.exists(f) and os.path.getsize(f) > 0:
            return f
    return None


def _clinker_read_genes(gene_file):
    """Genes of a genome from its .ptt (or .gff, mRNA features).
    Returns {locus: [gene dicts sorted by start]} and {norm id: (locus, index)}."""
    by_locus = {}
    if gene_file.endswith(".gff"):
        with open(gene_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 9 or p[2] != "mRNA":
                    continue
                m = re.search(r"(?:^|;)ID=([^;]+)", p[8])
                if not m:
                    continue
                prod = re.search(r"(?:^|;)(?:product|Note)=([^;]+)", p[8])
                by_locus.setdefault(p[0], []).append({
                    "id": m.group(1), "ids": [m.group(1)], "gene": "", "start": int(p[3]), "end": int(p[4]),
                    "strand": -1 if p[6] == "-" else 1, "product": prod.group(1) if prod else ""})
    else:
        header, record = None, 0
        with open(gene_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                p = line.rstrip("\r\n").split("\t")
                if p[0] == "Location":
                    header = {h.strip(): i for i, h in enumerate(p)}
                    for h, i in list(header.items()):
                        if h.startswith("Synonym"):
                            header["Synonym"] = i
                    record += 1
                    continue
                m = re.match(r"^<?(\d+)\.\.>?(\d+)$", p[0].strip())
                if not header or not m or "Strand" not in header or header["Strand"] >= len(p):
                    continue
                def col(name):
                    i = header.get(name)
                    v = p[i].strip() if i is not None and i < len(p) else ""
                    return "" if v == "-" else v
                ids = [v for v in (col("PID"), col("Synonym"), col("Gene")) if v]
                if not ids:
                    continue
                if "|" in ids[0]:
                    ids.append(ids[0].split("|")[-1])
                locus = col("block_id") or ("record %d" % record)
                by_locus.setdefault(locus, []).append({
                    "id": col("Synonym") or ids[0], "ids": ids, "gene": col("Gene"),
                    "start": int(m.group(1)), "end": int(m.group(2)),
                    # read the strand directly: col() turns "-" into "" (empty Gene/COG fields)
                    "strand": -1 if p[header["Strand"]].strip() == "-" else 1, "product": col("Product")})
    index = {}
    for locus, genes in by_locus.items():
        genes.sort(key=lambda g: (g["start"], g["end"]))
        for i, g in enumerate(genes):
            for gid in g["ids"]:
                index.setdefault(_clinker_norm_id(gid), (locus, i))
    return by_locus, index


def _clinker_neighborhood(directory, cluster, strains=None, reference=None, flank=CLINKER_DEFAULT_FLANK):
    """Neighborhood of a gene cluster on a reference genome and the corresponding regions in the other
    genomes, as clinker data ({clusters, links, groups}).
    Returns (data or None, info dict: reference, nb_neighbor_clusters, not_drawn, missing, message)."""
    info = {"reference": None, "not_drawn": [], "missing": [], "message": "", "nb_neighbor_clusters": 0}
    flank = max(1, min(int(flank or CLINKER_DEFAULT_FLANK), CLINKER_MAX_FLANK))
    matrix_file = os.path.join(directory, "1.Orthologs_Cluster.txt")
    genomes_dir = os.path.join(directory, "genomes", "genomes")
    if not os.path.exists(matrix_file):
        info["message"] = "Gene cluster matrix (1.Orthologs_Cluster.txt) not found."
        return None, info
    order, clusters, gene2cluster = _clinker_read_matrix(matrix_file, strains)
    cl = str(cluster)
    if cl not in clusters:
        alt = _clinker_cluster_key(cl)
        cl = alt if alt in clusters else None
    if cl is None:
        info["message"] = f"Cluster {cluster} not found in the selected genomes."
        return None, info

    # genes positions of every genome (genomes without gene positions are reported)
    genomes = {}
    for s in order:
        f = _clinker_gene_file(genomes_dir, s)
        if not f:
            info["not_drawn"].append(s)
            continue
        by_locus, index = _clinker_read_genes(f)
        if index:
            genomes[s] = (by_locus, index)
        else:
            info["not_drawn"].append(s)

    def located(s, genes):
        idx = genomes[s][1]
        return [idx[_clinker_norm_id(g)] for g in genes if _clinker_norm_id(g) in idx]

    def cluster_of(s, gene):
        for gid in gene["ids"]:
            c = gene2cluster.get((s, _clinker_norm_id(gid)))
            if c:
                return c
        return None

    # reference: the chosen one if it carries the cluster, otherwise the first genome with a single copy
    carriers = [s for s in order if s in genomes and located(s, clusters[cl].get(s, []))]
    if not carriers:
        info["message"] = f"No gene position found for cluster {cl} in the selected genomes."
        return None, info
    single = [s for s in carriers if len(clusters[cl][s]) == 1]
    ref = reference if reference in carriers else (single[0] if single else carriers[0])
    info["reference"] = ref
    ref_loc, ref_idx = located(ref, clusters[cl][ref])[0]
    ref_genes = genomes[ref][0][ref_loc]
    window = ref_genes[max(0, ref_idx - flank): ref_idx + flank + 1]
    neighbor_clusters = []
    ref_strand = {}
    for g in window:
        c = cluster_of(ref, g)
        if c and c not in ref_strand:
            neighbor_clusters.append(c)
            ref_strand[c] = g["strand"]
    ref_strand[cl] = ref_genes[ref_idx]["strand"]
    nset = set(neighbor_clusters) | {cl}
    info["nb_neighbor_clusters"] = len(nset)

    # regions of each genome
    drawn = [ref] + [s for s in order if s != ref and s in genomes]
    if len(drawn) > CLINKER_MAX_GENOMES:
        info["message"] = f"Only the first {CLINKER_MAX_GENOMES} genomes are drawn."
        drawn = drawn[:CLINKER_MAX_GENOMES]
    regions = {}
    for s in drawn:
        by_locus, index = genomes[s]
        anchors = located(s, clusters[cl].get(s, []))
        focal = bool(anchors)
        if s == ref:
            anchors = [(ref_loc, ref_idx)] + [a for a in anchors if a != (ref_loc, ref_idx)]
        if not anchors:   # cluster absent: region sharing the most neighbor clusters
            anchors = []
            for c in nset:
                anchors += located(s, clusters.get(c, {}).get(s, []))
        cands = []
        for k, (locus, i) in enumerate(anchors):
            genes = by_locus[locus]
            lo_w, hi_w = max(0, i - 2 * flank), min(len(genes) - 1, i + 2 * flank)
            members = [j for j in range(lo_w, hi_w + 1) if cluster_of(s, genes[j]) in nset]
            lo = max(lo_w, min(members + [i - flank]))
            hi = min(hi_w, max(members + [i + flank]))
            anchor_cluster = cluster_of(s, genes[i])
            cands.append((0 if (s == ref and k == 0) else 1, -len(members), locus, i, lo, hi, anchor_cluster))
        cands.sort()
        chosen = []
        for c in cands:
            if any(c[2] == o[2] and not (c[5] < o[4] or c[4] > o[5]) for o in chosen):
                continue
            if not focal and len(chosen) == 1:
                break
            if not focal and -c[1] < 1:
                break
            chosen.append(c)
            if len(chosen) >= CLINKER_MAX_LOCI_PER_GENOME:
                break
        if chosen:
            regions[s] = chosen
        else:
            info["missing"].append(s)

    # clinker data
    data_clusters, uid_by_cluster, nb, nb_loci = [], {}, 0, 0
    for s in drawn:
        if s not in regions:
            continue
        loci = []
        for (_, _, locus, i, lo, hi, anchor_cluster) in regions[s]:
            genes = genomes[s][0][locus][lo: hi + 1]
            start, end = min(g["start"] for g in genes), max(g["end"] for g in genes)
            flip = genes[i - lo]["strand"] != ref_strand.get(anchor_cluster, genes[i - lo]["strand"])
            jgenes = []
            for g in genes:
                nb += 1
                uid = f"g{nb}"
                c = cluster_of(s, g)
                if flip:
                    gs, ge, st = end - g["end"], end - g["start"], -g["strand"]
                else:
                    gs, ge, st = g["start"] - start, g["end"] - start, g["strand"]
                label = g["gene"] if g["gene"] and g["gene"] != g["id"] else g["id"]
                jgenes.append({"uid": uid, "label": label, "start": gs, "end": ge, "strand": st,
                               "names": {"locus_tag": g["id"], "gene": g["gene"] or g["id"],
                                         "cluster": c or "", "product": g["product"] or ""}})
                if c:
                    uid_by_cluster.setdefault(c, []).append((s, uid, g["product"]))
            name = f"{locus}:{start:,}-{end:,}" + (" (reverse)" if flip else "")
            nb_loci += 1   # simple uids: clinker uses them in CSS selectors
            loci.append({"uid": f"locus{nb_loci}", "name": name, "start": 0, "end": end - start,
                         "genes": jgenes})
        data_clusters.append({"uid": f"genome{len(data_clusters) + 1}", "name": s + (" (reference)" if s == ref else ""), "loci": loci})

    groups, links = [], []
    for c, members in uid_by_cluster.items():
        if c != cl and (c not in nset or len(members) < 2):
            continue
        product = next((p for _, _, p in members if p), "")
        label = f"Cluster {c}" + (f" ({product})" if product else "") + (" [selected]" if c == cl else "")
        groups.append({"uid": f"cl_{c}", "label": label, "genes": [u for _, u, _ in members]})
        for a in range(len(members)):
            for b in range(a + 1, len(members)):
                if members[a][0] != members[b][0] and len(links) < CLINKER_MAX_LINKS:
                    links.append({"uid": f"l{len(links) + 1}",
                                  "query": {"uid": members[a][1], "label": members[a][1]},
                                  "target": {"uid": members[b][1], "label": members[b][1]},
                                  "identity": 0.5, "similarity": 0.5})
    return {"clusters": data_clusters, "links": links, "groups": groups}, info


def _clinker_html(data):
    """Clinker page (template_clinker.html with the data)."""
    with open(CLINKER_TEMPLATE, encoding="utf-8", errors="replace") as fh:
        template = fh.read()
    payload = json.dumps(data).replace("</", "<\\/")
    page = template.replace("JSONDATA", payload, 1)
    # real coordinates are in the locus names: hide the relative ones added by clinker
    page = page.replace("alignLabels: true,", "alignLabels: true,\n        hideLocusCoordinates: true,", 1)
    page = page.replace('id="input-cluster-hide-coords" type="checkbox">',
                        'id="input-cluster-hide-coords" type="checkbox" checked>', 1)
    # the genome names are drawn left of x=0: shift the figure once drawn (pan/zoom still work)
    fit = ("<script>setTimeout(function(){try{var s=document.querySelector('svg.clusterMap');"
           "var g=s.querySelector('g.clusterMapG');var b=g.getBBox();var k=1.2;"
           "var t=d3.zoomIdentity.translate(20-b.x*k,50-Math.min(0,b.y)*k).scale(k);"
           "s.__zoom=t;g.setAttribute('transform',t.toString());}catch(e){console.log(e);}},400);</script>")
    i = page.rfind("</body>")
    return page[:i] + fit + page[i:] if i >= 0 else page + fit


@app.callback(
    Output('default-alignment-viewer-output', 'children', allow_duplicate=True),
    Input('display_local_synteny', 'n_clicks'),
    State("selected-cell", "data"),
    State('metadata_table', 'selectedRows'),
    State('projets', 'value'),
    State('reference', 'value'),
    State('clinker_flank', 'value'),
    prevent_initial_call=True
)
def display_local_synteny(n_clicks, cell, metadata_table, projets, reference=None, flank=None):
    """Gene neighborhood of the selected cluster on the reference, compared with the other genomes (clinker)."""
    if not n_clicks or not cell or not cell.get("value"):
        raise PreventUpdate
    t0 = time_module.time()
    cluster = cell.get("value")
    strains = [r.get('Strain name') for r in (metadata_table or []) if r.get('Strain name')]
    directory = _ani_project_directory(projets)
    if not directory:
        raise PreventUpdate
    try:
        data, info = _clinker_neighborhood(directory, cluster, strains, reference, flank or CLINKER_DEFAULT_FLANK)
    except Exception as e:
        logger.warning("Clinker neighborhood of cluster %s failed: %s", cluster, e, exc_info=True)
        return dbc.Alert(f"Gene neighborhood could not be computed: {e}", color="danger")
    if data is None:
        return dbc.Alert(info["message"], color="warning")
    nb_loci = sum(len(c["loci"]) for c in data["clusters"])
    logger.warning("Clinker neighborhood of cluster %s: %d genomes, %d regions, %d neighbor clusters (%.1f s)",
                   cluster, len(data["clusters"]), nb_loci, info["nb_neighbor_clusters"], time_module.time() - t0)
    notes = []
    if reference and info["reference"] != reference:
        notes.append(f"The reference ({reference}) does not carry this cluster: "
                     f"{info['reference']} is used instead.")
    if info["missing"]:
        notes.append("No gene of this neighborhood in: " + ", ".join(info["missing"]) + ".")
    if info["not_drawn"]:
        notes.append("Not drawn (no gene positions): " + ", ".join(info["not_drawn"]) + ".")
    if info["message"]:
        notes.append(info["message"])
    height = min(1600, max(450, 230 + 75 * nb_loci))
    return html.Div([
        html.Small(f"Neighborhood of cluster {cluster} on {info['reference']} "
                   f"({info['nb_neighbor_clusters']} clusters around it). Genes of the same cluster share a colour "
                   "and are linked; grey genes have no counterpart in this neighborhood. "
                   "Several regions in a genome = several copies of the cluster.", style={"color": "grey"}),
        html.Div([html.Small(n, style={"color": "#b35900", "display": "block"}) for n in notes]),
        html.Iframe(srcDoc=_clinker_html(data),
                    style={'width': '100%', 'height': f'{height}px', 'border': 'none'}),
    ])



#############################################################
# Callback for node selection from heatmap
#############################################################
@app.callback(
# 1. The visible text area
    Output('selected_segment', 'children'),
    # 2. The hidden memory store
    Output('stored-node-id', 'data'),
    # 3. The visibility of the subgraph panel
    Output('subgraph-control-panel', 'style'),
    # 4. Reset context Inputs
    Output('subgraph-steps', 'value'),
    Output('subgraph-bp', 'value'),
    # 5. Reset Visualization Area
    Output('subgraph-result-area', 'children'),
    # 6. Append clicked node to the node-list input
    Output('subgraph-node-list', 'value'),

    Input('graph_gfa2', 'clickData'),
    State('metadata_table','selectedRows'),
    State('projets', 'value'),
    State('url','hash'),
    State('reference', 'value'),
    State('current_session', 'value'),
    State('subgraph-node-list', 'value'),
)

def display_click_data_GFA(clickData, metadata_table, projets, url, reference, session, current_node_list):
    node = 1
    if clickData:
        node = _segment_from_gfa2_click(clickData, session, reference)
        if not node:
            raise PreventUpdate   # gap of the physical view

    selected_node = "Selected node: " + str(node)
    infos = get_node_details(node, projets, reference, session)
    node_data = get_node_genes_metadata(node, projets, reference, session)

    panel_style = {
        'display': 'block',
        'padding': '20px',
        'backgroundColor': '#f9f9f9',
        'border': '1px solid #ddd',
        'marginTop': '20px'
    }

    # Append node to the node-list input (avoid duplicates).
    # The heatmap x-value has the format "prefix_NODEID" (e.g. "1610_180654");
    # extract only the numeric part after the last underscore.
    raw = str(node)
    parts = raw.split('_')
    node_str = parts[-1] if len(parts) > 1 and parts[-1].isdigit() else raw

    if current_node_list:
        existing = [n.strip() for n in current_node_list.split(',') if n.strip()]
        if node_str not in existing:
            existing.append(node_str)
        new_node_list = ', '.join(existing)
    else:
        new_node_list = node_str

    return infos, node_data, panel_style, 2, 200, "Select parameters and click extract.", new_node_list


#############################################################
# Search callback — node IDs or gene keyword
#############################################################
@app.callback(
    Output('segment-search-results', 'children'),
    Output('segment-search-table', 'rowData'),
    Output('segment-search-table', 'columnDefs'),
    Output('segment-search-table', 'style'),
    Output('btn-send-to-subgraph', 'style'),
    Output('btn-show-on-pav', 'style'),
    Output('btn-clear-pav-highlight', 'style'),
    Input('btn-segment-search', 'n_clicks'),
    Input('btn-segment-clear', 'n_clicks'),
    State('segment-search-input', 'value'),
    State('projets', 'value'),
    State('reference', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def search_and_highlight_segments(n_search, n_clear, search_value, projets, reference, session):
    ctx = callback_context
    hidden_table = {'height': '320px', 'display': 'none'}
    hidden_btn   = {'display': 'none'}
    col_defs = [
        {'field': 'Node',     'headerName': 'Node',       'width': 100, 'checkboxSelection': True, 'headerCheckboxSelection': True},
        {'field': 'Start',    'headerName': 'Start (bp)', 'width': 130},
        {'field': 'End',      'headerName': 'End (bp)',   'width': 130},
        {'field': 'Genes',    'headerName': 'Genes',      'flex': 1},
        {'field': 'Products', 'headerName': 'Products',   'flex': 2},
    ]
    if not ctx.triggered:
        return "", [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn
    trigger_id = ctx.triggered[0]['prop_id'].split('.')[0]

    if trigger_id == 'btn-segment-clear' or not search_value or not session or not reference:
        return "", [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn

    # Resolve project directory
    row = query_db("SELECT path FROM projects WHERE title = ?", (projets,), one=True)
    proj_directory = row[0] if row else conf["session_dir"] + "/" + str(projets)

    # Load node positions
    node_pos_file = f"{tmp_dir}/{session}.{reference}.segments.node_positions.tsv"
    if not os.path.exists(node_pos_file):
        return html.Div(
            "Node positions file not found — please run the analysis first.",
            style={'color': 'red'}
        ), [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn
    df_node_pos = pd.read_csv(node_pos_file, sep='\t')

    # Load gene annotation (.2.ptt)
    ptt_file = f"{proj_directory}/genomes/genomes/{reference}.2.ptt"
    df_genes = pd.DataFrame()
    if os.path.exists(ptt_file):
        df_genes = pd.read_csv(ptt_file, sep='\t')
        if 'start' not in df_genes.columns:
            try:
                df_genes[['start', 'end']] = df_genes['Location'].str.split(r'\.\.', expand=True).astype(int)
            except Exception:
                df_genes['start'] = pd.to_numeric(df_genes.get('start'), errors='coerce')
                df_genes['end'] = pd.to_numeric(df_genes.get('end'), errors='coerce')
        else:
            df_genes['start'] = pd.to_numeric(df_genes['start'], errors='coerce')
            df_genes['end'] = pd.to_numeric(df_genes['end'], errors='coerce')

    # Auto-detect search mode: all numeric tokens → node IDs, otherwise gene keyword
    tokens = [t.strip() for t in search_value.split(',') if t.strip()]
    is_node_search = all(t.isdigit() for t in tokens)

    matched_node_ids = []   # list of str node IDs matching node_names format
    table_rows = []

    if is_node_search:
        node_ids = [int(t) for t in tokens]
        for nid in node_ids:
            row_match = df_node_pos[df_node_pos['Node'] == nid]
            if row_match.empty:
                continue
            start = int(row_match.iloc[0]['Start'])
            end = int(row_match.iloc[0]['End'])
            matched_node_ids.append(str(nid))
            genes_str, products_str = "", ""
            if not df_genes.empty:
                genes_chrom = _genes_on_chromosome(df_genes, row_match.iloc[0].get('Chrom'))
                ov = genes_chrom[(genes_chrom['start'] < end) & (genes_chrom['end'] > start)]
                genes_str = ", ".join(ov['PID'].astype(str).tolist())
                products_str = ", ".join(ov['Product'].astype(str).tolist()) if 'Product' in ov.columns else ""
            table_rows.append({'Node': nid, 'Start': start, 'End': end,
                                'Genes': genes_str, 'Products': products_str})
    else:
        # Gene keyword search
        if df_genes.empty:
            return html.Div("Gene annotation file (.2.ptt) not found.", style={'color': 'red'}), [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn
        kw = search_value.strip().lower()
        mask = df_genes['PID'].astype(str).str.lower().str.contains(kw, na=False)
        if 'Product' in df_genes.columns:
            mask = mask | df_genes['Product'].astype(str).str.lower().str.contains(kw, na=False)
        matched_genes = df_genes[mask]
        if matched_genes.empty:
            return html.Div(f"No genes found matching '{search_value}'.", style={'color': 'orange'}), [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn

        found_node_ids = set()
        for _, gr in matched_genes.iterrows():
            g_start, g_end = int(gr['start']), int(gr['end'])
            ov_nodes = df_node_pos[
                (df_node_pos['Start'] < g_end) & (df_node_pos['End'] > g_start)
            ]
            if 'Chrom' in ov_nodes.columns and 'block_id' in gr.index:
                # positions of the segments are given per chromosome
                ov_nodes = ov_nodes[ov_nodes['Chrom'].astype(str).map(_chrom_key) == _chrom_key(gr['block_id'])]
            for _, nr in ov_nodes.iterrows():
                nid = int(nr['Node'])
                if nid in found_node_ids:
                    continue
                found_node_ids.add(nid)
                n_start, n_end = int(nr['Start']), int(nr['End'])
                genes_chrom = _genes_on_chromosome(df_genes, nr.get('Chrom'))
                ov_all = genes_chrom[(genes_chrom['start'] < n_end) & (genes_chrom['end'] > n_start)]
                genes_str = ", ".join(ov_all['PID'].astype(str).tolist())
                products_str = ", ".join(ov_all['Product'].astype(str).tolist()) if 'Product' in ov_all.columns else ""
                matched_node_ids.append(str(nid))
                table_rows.append({'Node': nid, 'Start': n_start, 'End': n_end,
                                   'Genes': genes_str, 'Products': products_str})

    if not table_rows:
        return html.Div("No matching nodes found.", style={'color': 'orange'}), [], col_defs, hidden_table, hidden_btn, hidden_btn, hidden_btn

    df_result = pd.DataFrame(table_rows).sort_values('Start').reset_index(drop=True)

    summary = html.Div([
        html.Strong(f"Found {len(matched_node_ids)} node(s) "),
        html.Span(
            f"matching '{search_value}'. Select rows then click Show on PAV to highlight, "
            "or Send to Subgraph Extraction.",
            style={'color': '#555'}
        ),
    ])
    visible_table = {'height': '320px', 'display': 'block'}
    visible_btn   = {'display': 'inline-block'}
    return summary, df_result.to_dict('records'), col_defs, visible_table, visible_btn, visible_btn, visible_btn


#############################################################
# Send selected rows from search table → subgraph node-list
#############################################################
@app.callback(
    Output('subgraph-node-list', 'value', allow_duplicate=True),
    Output('send-to-subgraph-feedback', 'children'),
    Input('btn-send-to-subgraph', 'n_clicks'),
    State('segment-search-table', 'selectedRows'),
    State('subgraph-node-list', 'value'),
    prevent_initial_call=True
)
def send_selected_to_subgraph(n_clicks, selected_rows, current_list):
    if not selected_rows:
        return current_list or "", "No rows selected in the table."
    new_ids = [str(r['Node']) for r in selected_rows]
    # Merge with existing IDs, keeping order and avoiding duplicates
    existing = [n.strip() for n in (current_list or "").split(',') if n.strip()]
    for nid in new_ids:
        if nid not in existing:
            existing.append(nid)
    merged = ', '.join(existing)
    feedback = f"Added {len(new_ids)} node(s): {', '.join(new_ids)}"
    return merged, feedback


#############################################################
# Show on PAV / Clear PAV highlights callbacks
# Draws yellow rectangle shapes over selected node columns
# in graph_gfa2 using Plotly Patch (no figure rebuild)
#############################################################
@app.callback(
    Output('graph_gfa2', 'figure', allow_duplicate=True),
    Output('show-on-pav-feedback', 'children'),
    Input('btn-show-on-pav', 'n_clicks'),
    Input('btn-clear-pav-highlight', 'n_clicks'),
    State('segment-search-table', 'selectedRows'),
    State('pav-node-names-store', 'data'),
    State('current_session', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def show_nodes_on_pav(n_show, n_clear, selected_rows, node_names, session=None, reference=None):
    ctx = callback_context
    patched = Patch()

    if not ctx.triggered:
        raise PreventUpdate

    trigger_id = ctx.triggered[0]['prop_id'].split('.')[0]

    # ── Clear ──────────────────────────────────────────────────────────────
    if trigger_id == 'btn-clear-pav-highlight':
        patched['layout']['shapes'] = []
        return patched, ""

    # ── Show ──────────────────────────────────────────────────────────────
    if not selected_rows:
        raise PreventUpdate
    if not node_names:
        return patched, html.Span("PAV not loaded yet — run the analysis first.", style={'color':'red'})

    # node_names are in "count_nodeid" format, e.g. ["1_180654", "2_180700", ...]
    # Build a lookup: plain GFA node ID (str) → 0-based index position on the x-axis
    node_id_to_index = {}
    for i, label in enumerate(node_names):
        parts = str(label).split('_')
        gfa_id = parts[-1] if len(parts) > 1 else label
        node_id_to_index[gfa_id] = i

    # Selected rows carry plain integer Node IDs from the search table
    selected_ids = [str(r['Node']) for r in selected_rows]

    # physical view of the segments: x = positions (bp) of the columns
    physical_cols, physical_edges = None, None
    cols = _segments_heatmap_columns(session, reference) if session and reference else None
    if cols and cols.get("nodes"):
        physical_cols = {str(n): c for c, n in enumerate(cols["nodes"]) if n is not None}
        physical_edges = cols["edges"]

    shapes = []
    matched = []
    for nid in selected_ids:
        idx = node_id_to_index.get(nid)
        if idx is None:
            continue
        x0, x1 = idx - 0.5, idx + 0.5
        if physical_cols is not None:
            col = physical_cols.get(str(node_names[idx]))
            if col is None:
                continue
            x0, x1 = physical_edges[col], physical_edges[col + 1]
        matched.append(nid)
        shapes.append(dict(
            type='rect',
            xref='x',
            yref='paper',
            x0=x0,
            x1=x1,
            y0=0,
            y1=1,
            fillcolor='#39FF14',
            opacity=0.6,
            line=dict(width=0),
            layer='above',
        ))

    if not shapes:
        return patched, html.Span(f"None of the selected nodes were found on the PAV x-axis.", style={'color':'orange'})

    patched['layout']['shapes'] = shapes
    feedback = html.Span(
        f"🟢 {len(matched)} node(s) highlighted on PAV: {', '.join(matched)}",
        style={'color': '#1a7a00', 'fontWeight': 'bold'}
    )
    return patched, feedback


@app.callback(
    Output("detail-modal", "is_open"),
    Output("PAV_graph", "figure"),
    Output("current_cluster",'options'),
    Output("specific_to",'value'),
    Output("table_coregenes",'rowData'),
    Output("nb_of_selected_clusters",'children'),
    Output("table_accessory",'rowData'),
    Output("nb_of_selected_clusters2",'children'),
    Output('default-alignment-viewer-output', 'children'),
    Output("my-dashbio-default-circos", "layout"),
    Output("my-dashbio-default-circos", "tracks"),
    Output("circos_legend", 'children'),
    Output("circos_legend2", 'children'),
    Output("ref_genome", 'children'),
    Output('PAV_graph', 'figure'),
    Output('graph_COG_selected','figure'),
    Output('graph_COG_enrichment', 'figure'),    
    Input("activate_pattern", "n_clicks"),
    State("selected-cell", "data"),
    State("PAV_graph", "id"),   # was State("PAV_graph", "figure"): never used, but the whole heatmap was uploaded at each call
    Input('metadata_table','selectedRows'),
    State('projets', 'value'),
    State('url','hash'),
    State("current_session", 'value'),
    State("my-dashbio-default-circos", "layout"),
    State("my-dashbio-default-circos", "id"),
    State("reference",'value'),
    State('projets', 'value'),
    Input('ordering', 'value'),
    #State('sample_ordering', 'value'),
    Input('colorizing', 'value'),
    Input('colorizing_labels', 'value'),
    State('cluster_search','value'),
    State('bedfile','value'),    
    State('pav_search_type','value'),
    State('pav_search_mode','value'),
    State('pav_search_combine','value'),
    prevent_initial_call=True
)
def apply_selection_in_PAV(n_clicks, selected_cell, current_figure, metadata_table,projets,url,session,current_layout,current_tracks,reference,proj_title,ordering,colorizing,colorizing_labels,cluster_search,bedfile,search_type='keyword',search_mode='highlight',search_combine='or'):
    current_tracks = _genes_circos_tracks_from_server(session)

    if not n_clicks or not selected_cell:
        raise PreventUpdate

    pathname = projets
    if url:
        pathname=url
    list_of_strains = []
    if metadata_table:
        wjdata1 = json.loads(json.dumps(metadata_table, indent=2))
        for strain in wjdata1:
            strain_name = strain['Strain name']
            list_of_strains.append(strain_name)    

    cluster = selected_cell.get('value')

    ##########################################
    # get clusters respecting combination
    ##########################################
    list_strains,combination,combination_opposite = get_combination(cluster,pathname,list_of_strains)
    dprint(combination)
    dprint(combination_opposite)
    df_upset = pd.read_csv(tmp_dir + "/" + str(session) + ".df_upset.csv", index_col=0)
    df2 = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)
    
    mask = pd.Series(
        list(map(int, combination)),
        index=df_upset.columns
    )
    selected1 = (df_upset == mask).all(axis=1)
    
    df_selected = df_upset.loc[selected1]
    df_selected = df2[selected1]

    df_selected.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters.csv")
    _set_default_gene_selection(session, False)
    dictionary_selected = gene_table_records(df_selected)

    ##########################################
    # get clusters respecting opposite combination
    ##########################################
    mask_opposite = pd.Series(
        list(map(int, combination_opposite)),
        index=df_upset.columns
    )
    selected2 = (df_upset == mask_opposite).all(axis=1)
    df_selected_opposite = df_upset.loc[selected2]
    dprint(df_upset)
    df_selected_opposite = df2[selected2]
    df_selected_opposite.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv")
    dictionary_selected_opposite = gene_table_records(df_selected_opposite)

    ##########################################
    # update circos
    ##########################################
    df_merged_with_positions = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv", index_col=0)
    merged_with_positions = pd.merge(df_selected, df_merged_with_positions, left_on='ClutserID', right_on='name')
    merged_with_positions = merged_with_positions[['name','block_id','start', 'end','color','Strand']]
    dict_list_genes = merged_with_positions.to_dict('records')
    current_tracks[2].update(data=dict_list_genes,type="HIGHLIGHT",config=highlight_config3)

    merged_with_positions = pd.merge(df_selected_opposite, df_merged_with_positions, left_on='ClutserID', right_on='name')
    merged_with_positions = merged_with_positions[['name','block_id','start', 'end','color','Strand']]
    dict_list_genes = merged_with_positions.to_dict('records')
    current_tracks[3].update(data=dict_list_genes,type="HIGHLIGHT",config=highlight_config4)

    list_clusters1 = df_selected["ClutserID"].tolist()
    list_clusters2 = df_selected_opposite["ClutserID"].tolist()

    fig = heatmap_PAV(proj_title,session,ordering,metadata_table,reference,colorizing_labels,cluster_search,bedfile,colorizing,1,
                      search_type=search_type, search_mode=search_mode, search_combine=search_combine)


    return False, fig, [{'label': str(cluster), 'value': str(cluster)}],list_strains,dictionary_selected,"Clusters respecting PAV pattern: "+str(len(dictionary_selected))+ " clusters", dictionary_selected_opposite, "Clusters respecting opposite PAV pattern: "+str(len(dictionary_selected_opposite))+ " clusters", None, *_genes_circos_display(session, current_layout, current_tracks), ["Clusters respecting opposite PAV pattern"],["Clusters respecting PAV pattern"],[reference],fig,empty_figure(), empty_figure()

##########################################
# when clicking in the table of pangenes
##########################################

@app.callback(
    Output("detail-table-container", "children"),
    Input('table_pangenes', 'cellClicked'),
    Input('table_coregenes', 'cellClicked'),
    Input('table_accessory', 'cellClicked'),
    Input('table_pangwas', 'cellClicked'),
    Input("my-dashbio-default-circos", "eventDatum"),
    Input('PAV_graph', 'clickData'),
    State("projets", "value"),
    State('metadata_table','selectedRows'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def update_detail_table(cell1,cell2,cell3,cell4,event_circos,event_pav,projets,metadata_table,reference=None):
    cluster = get_cluster_from_trigger(ctx.triggered_id, cell1, cell2, cell3, cell4, event_circos, event_pav)
    if not cluster:
        raise PreventUpdate

    list_of_strains = []
    if metadata_table:
        wjdata1 = json.loads(json.dumps(metadata_table, indent=2))
        for strain in wjdata1:
            strain_name = strain['Strain name']
            list_of_strains.append(strain_name) 

    nb_presence,dictionary,data = get_cluster_details(cluster,projets,list_of_strains)

    # the gene of the reference genome is pinned on top of the table
    ref_rows = [r for r in dictionary if reference and r.get("Species") == reference]
    other_rows = [r for r in dictionary if not (reference and r.get("Species") == reference)]
    if not reference:
        summary = html.Small("No reference genome selected.", style={"color": "grey"})
    elif not ref_rows:
        summary = html.Div(["Reference genome ", html.B(reference), ": cluster absent from this genome."],
                           style={"marginBottom": "6px"})
    elif ref_rows[0].get("Contig") == "":
        summary = html.Div(["Reference genome ", html.B(reference), ": ", ref_rows[0]["Genes"],
                            " (position not available)"], style={"marginBottom": "6px"})
    else:
        r = ref_rows[0]
        summary = html.Div(["Position on the reference genome ", html.B(reference), ": ",
                            html.B(f"{r['Contig']} : {r['Start']} - {r['End']} ({r['Strand']})"),
                            f"  –  {r['Genes']}"], style={"marginBottom": "6px"})

    return html.Div([
        summary,
        dag.AgGrid(
            id="detail-grid",
            columnDefs=[
                {"field": "Species", "pinned": "left"},
                {"field": "Genes"},
                {"field": "Product"},
                {"field": "Contig"},
                {"field": "Start", "filter": "agNumberColumnFilter"},
                {"field": "End", "filter": "agNumberColumnFilter"},
                {"field": "Strand", "width": 90},
                {"field": "Length", "headerName": "Length (bp)", "filter": "agNumberColumnFilter"},
            ],
            rowData=other_rows,
            dashGridOptions={"pinnedTopRowData": ref_rows},
            getRowStyle={"styleConditions": [
                {"condition": "params.node.rowPinned", "style": {"backgroundColor": "#fff3cd", "fontWeight": "bold"}},
            ]},
            defaultColDef={
                "sortable": True,
                "filter": True,
                "resizable": True
            },
            style={"height": "400px"}
        ),
    ])


@app.callback(
    Output("detail-table-container-segment", "children"),
    Input('graph_gfa2', 'clickData'),
    State("projets", "value"),
    State('metadata_table','selectedRows'),
    State('reference','value'),
    State('current_session','value'),
    Input('table_segments_list', 'cellClicked'),
    Input('table_segments_core', 'cellClicked'),
    Input('table_segments_specific', 'cellClicked'),
    Input('circos-segments', 'eventDatum'),
    prevent_initial_call=True
)
def update_detail_segment(event_pav,projets,metadata_table,reference,session,cell_segment=None,cell_core=None,cell_specific=None,event_circos=None):
    triggered_table = ctx.triggered_id

    # row = ""
    segment = ""
    infos = ""
    if triggered_table == "graph_gfa2":
        segment = _segment_from_gfa2_click(event_pav, session, reference)
        if not segment:
            raise PreventUpdate
    elif triggered_table in ("table_segments_list", "table_segments_core", "table_segments_specific", "circos-segments"):
        segment = get_segment_from_trigger(triggered_table, cell_segment, cell_core, cell_specific, event_circos)
        if not segment:
            raise PreventUpdate
    
    
    list_of_strains = []
    if metadata_table:
        wjdata1 = json.loads(json.dumps(metadata_table, indent=2))
        for strain in wjdata1:
            strain_name = strain['Strain name']
            list_of_strains.append(strain_name) 

    if segment:
        infos = get_node_details(segment, projets, reference, session)
        node_data = get_node_genes_metadata(segment, projets, reference, session)

    return infos

@app.callback(
    Output("default-alignment-viewer-output","children"),
    Input("display_alignment", "n_clicks"),
    State("selected-cell", "data"),
    State('metadata_table','selectedRows'),
    State('projets', 'value'),
    State('current_session', 'value'),
    State('alignment_seq_type', 'value'),
    prevent_initial_call=True
)
def show_alignment(n_clicks, cell,metadata_table,projets,session,seq_types=None):
    if not n_clicks or not cell:
        return ""

    list_of_strains = []
    if metadata_table:
        wjdata1 = json.loads(json.dumps(metadata_table, indent=2))
        for strain in wjdata1:
            strain_name = strain['Strain name']
            list_of_strains.append(strain_name)

    current_cluster = cell.get('value')

    # protein alignment, unless only "Nucleotide" is selected
    if isinstance(seq_types, str):
        seq_type = "nucleotide" if seq_types == "nucleotide" else "protein"
    else:
        seq_type = "nucleotide" if seq_types and "protein" not in seq_types and "nucleotide" in seq_types else "protein"

    # create fasta file from the genes of the cluster (paralogs included)
    data, nb_seq, missing = build_cluster_fasta(current_cluster, projets, list_of_strains, seq_type)
    if nb_seq < 2:
        return dbc.Alert(f"Not enough {seq_type} sequences to build an alignment ({nb_seq} found).", color="warning")
    if not validate_session_id(session):
        raise PreventUpdate

    # write data to a temporary fasta file
    with open(f"{tmp_dir}/{session}.temp.fasta", "w") as text_file:
        text_file.write(data)

    if os.path.exists(f"{tmp_dir}/{session}.muscle.log"):
        os.remove(tmp_dir+"/"+str(session)+".muscle.log")
    
    # run muscle to generate alignment
    if os.path.exists(f"{tmp_dir}/{session}.temp.fasta") and validate_session_id(session):

        cmd_args = ["muscle", "-align", f"{tmp_dir}/{session}.temp.fasta", "-output", f"{tmp_dir}/{session}.temp.aln.fasta"]
        try:
            with open(f"{tmp_dir}/{session}.muscle.log", "a") as log_file:
                subprocess.run(cmd_args, stdout=log_file, stderr=subprocess.STDOUT, check=True)
        except (subprocess.CalledProcessError, OSError) as e:
            return dbc.Alert(f"Alignment failed: {e}", color="danger")

    # read alignment file
    with open(f"{tmp_dir}/{session}.temp.aln.fasta", "r") as file:
        data = file.read()
    
    # create alignment viewer 
    fig = dash_bio.AlignmentChart(
        id='alignment',
        data=data,
        height=400,
        tilewidth=30,
        #width=1800
    ),    
    return fig

@app.callback(
    Output("fasta-viewer-output", "children"),
    Output("cluster-fasta-store", "data"),
    Input("display_fasta", "n_clicks"),
    State("selected-cell", "data"),
    State('metadata_table', 'selectedRows'),
    State('projets', 'value'),
    State('fasta_seq_types', 'value'),
    prevent_initial_call=True
)
def show_cluster_fasta(n_clicks, cell, metadata_table, projets, seq_types):
    """Protein and/or nucleotide FASTA sequences of the genes of the selected cluster."""
    if not n_clicks or not cell:
        raise PreventUpdate
    if not seq_types:
        return dbc.Alert("Select at least one sequence type (Protein / Nucleotide).", color="warning"), no_update

    list_of_strains = [s['Strain name'] for s in (metadata_table or [])]
    cluster = cell.get('value')
    labels = {"protein": "Protein sequences", "nucleotide": "Nucleotide sequences"}

    blocks, store = [], {}
    for seq_type in ("protein", "nucleotide"):
        if seq_type not in seq_types:
            continue
        text, nb_seq, missing = build_cluster_fasta(cluster, projets, list_of_strains, seq_type)
        store[seq_type] = text
        pre_id = f"fasta-pre-{seq_type}"
        blocks.append(html.Div([
            html.Div([
                html.B(f"{labels[seq_type]} ({nb_seq})"),
                dcc.Clipboard(target_id=pre_id, title="Copy", style={"display": "inline-block", "fontSize": 18, "marginLeft": "10px"}),
                dbc.Button("Download FASTA", id={"type": "download-fasta-btn", "index": seq_type},
                           size="sm", color="secondary", outline=True, className="ms-2", disabled=not text),
            ], style={"display": "flex", "alignItems": "center", "marginBottom": "4px"}),
            html.Small(f"No {seq_type} sequence found for: " + ", ".join(missing[:20]) + (" ..." if len(missing) > 20 else ""),
                       style={"color": "#b35c00"}) if missing else None,
            html.Pre(text or "No sequence found.", id=pre_id,
                     style={"maxHeight": "300px", "overflowY": "auto", "backgroundColor": "#f8f9fa",
                            "border": "1px solid #dee2e6", "borderRadius": "6px", "padding": "8px",
                            "fontSize": "12px", "whiteSpace": "pre"}),
        ], style={"marginTop": "10px"}))
    return html.Div(blocks), store


@app.callback(
    Output("fasta-viewer-output", "children", allow_duplicate=True),
    Input("selected-cell", "data"),
    prevent_initial_call=True
)
def reset_cluster_fasta(cell):
    return None


@app.callback(
    Output("download-cluster-fasta", "data"),
    Input({"type": "download-fasta-btn", "index": ALL}, "n_clicks"),
    State("cluster-fasta-store", "data"),
    State("selected-cell", "data"),
    prevent_initial_call=True
)
def download_cluster_fasta(n_clicks, store, cell):
    if not ctx.triggered_id or not any(n_clicks or []):
        raise PreventUpdate
    seq_type = ctx.triggered_id["index"]
    text = (store or {}).get(seq_type)
    if not text:
        raise PreventUpdate
    cluster = (cell or {}).get("value", "cluster")
    suffix = "faa" if seq_type == "protein" else "fna"
    return dict(content=text, filename=f"cluster_{cluster}.{suffix}")


# Options popup of the analyses of a cluster: opened by the buttons of the detail window,
# closed when the analysis is launched.
app.clientside_callback(
    """
    function(a, c, f, runA, runC, runF) {
        const dc = window.dash_clientside;
        const id = (((dc.callback_context.triggered || [])[0] || {}).prop_id || "").split(".")[0];
        const hide = {display: "none"}, show = {display: "block"};
        if (id === "open_alignment_options") { return [true, "Alignment options", show, hide, hide]; }
        if (id === "open_fasta_options") { return [true, "FASTA sequences options", hide, show, hide]; }
        if (id === "open_clinker_options") { return [true, "Gene neighborhood options", hide, hide, show]; }
        if (id) { return [false, dc.no_update, dc.no_update, dc.no_update, dc.no_update]; }
        throw dc.PreventUpdate;
    }
    """,
    Output("analysis-options-modal", "is_open"),
    Output("analysis-options-title", "children"),
    Output("options_alignment", "style"),
    Output("options_fasta", "style"),
    Output("options_clinker", "style"),
    Input("open_alignment_options", "n_clicks"),
    Input("open_clinker_options", "n_clicks"),
    Input("open_fasta_options", "n_clicks"),
    Input("display_alignment", "n_clicks"),
    Input("display_local_synteny", "n_clicks"),
    Input("display_fasta", "n_clicks"),
    prevent_initial_call=True
)


# Popup of a gene cluster: opened in the browser (clientside) so that it is displayed immediately,
# with its title; the table of details is filled afterwards by update_detail_table (spinner).
app.clientside_callback(
    """
    function(c1, c2, c3, c4, circ, pav) {
        const dc = window.dash_clientside;
        const trig = ((dc.callback_context.triggered || [])[0] || {}).prop_id || "";
        const id = trig.split(".")[0];
        const cells = {table_pangenes: c1, table_coregenes: c2, table_accessory: c3, table_pangwas: c4};
        let cluster = "";
        if (id in cells) {
            const c = cells[id];
            if (c) {
                if (c.rowId !== undefined && c.rowId !== null) { cluster = String(c.rowId); }
                else if (c.colId === "ClutserID" || c.colId === "Gene") { cluster = String(c.value || ""); }
            }
        } else if (id === "PAV_graph" && pav && pav.points && pav.points.length) {
            const pt = pav.points[0];   // blocks of identical patterns: customdata = first cluster of the block
            cluster = String(pt.customdata !== undefined && pt.customdata !== null ? pt.customdata : pt.x);
            if (cluster.indexOf(":") >= 0) { cluster = cluster.split(":").pop(); }   // physical order label
        } else if (id === "my-dashbio-default-circos" && circ) {
            cluster = String(circ.name || "");
        }
        if (!cluster) { throw dc.PreventUpdate; }
        return [true, "Cluster details for cluster : " + cluster, "", {value: cluster}, null];
    }
    """,
    Output("detail-modal", "is_open"),
    Output("detail-title", "children"),
    Output("clicked-cell-info", "children"),
    Output("selected-cell", "data"),
    Output("default-alignment-viewer-output", "children"),
    Input('table_pangenes', 'cellClicked'),
    Input('table_coregenes', 'cellClicked'),
    Input('table_accessory', 'cellClicked'),
    Input('table_pangwas', 'cellClicked'),
    Input("my-dashbio-default-circos", "eventDatum"),
    Input('PAV_graph', 'clickData'),
    prevent_initial_call=True
)

# Popup of a segment: opened in the browser (clientside), details filled by update_detail_segment.
app.clientside_callback(
    """
    function(pav, c1, c2, c3, circ, fig) {
        const dc = window.dash_clientside;
        const trig = ((dc.callback_context.triggered || [])[0] || {}).prop_id || "";
        const id = trig.split(".")[0];
        const cells = {table_segments_list: c1, table_segments_core: c2, table_segments_specific: c3};
        let segment = "";
        if (id === "graph_gfa2" && pav && pav.points && pav.points.length) {
            const p = pav.points[0];
            const meta = (fig && fig.layout && fig.layout.meta) || {};
            const cols = meta.segment_columns;
            if (typeof p.x === "string" || !cols) {
                segment = String(p.x);
            } else {
                // physical view: column of the click -> segment (null = gap)
                let c = Array.isArray(p.pointNumber) ? p.pointNumber[1] : -1;
                if (!(c >= 0 && c < cols.length)) {
                    const e = meta.segment_edges || [];
                    c = -1;
                    for (let i = 0; i + 1 < e.length; i++) { if (p.x >= e[i] && p.x <= e[i + 1]) { c = i; break; } }
                }
                segment = (c >= 0 && cols[c]) ? String(cols[c]) : "";
            }
        } else if (id in cells) {
            const c = cells[id];
            if (c) {
                if (c.rowId !== undefined && c.rowId !== null && c.rowId !== "") { segment = String(c.rowId); }
                else if (c.colId === "Node") { segment = String(c.value || ""); }
            }
        } else if (id === "circos-segments" && circ) {
            segment = String(circ.name || "");
        }
        if (!segment) { throw dc.PreventUpdate; }
        return [true, "Details for segment : " + segment, "", {value: segment}, null];
    }
    """,
    Output("detail-modal-segment", "is_open"),
    Output("detail-title-segment", "children"),
    Output("clicked-cell-info-segment", "children"),
    Output("selected-cell-segment", "data"),
    Output("subgraph-result-area", "children"),
    Input('graph_gfa2', 'clickData'),
    Input('table_segments_list', 'cellClicked'),
    Input('table_segments_core', 'cellClicked'),
    Input('table_segments_specific', 'cellClicked'),
    Input('circos-segments', 'eventDatum'),
    State('graph_gfa2', 'figure'),
    prevent_initial_call=True
)

@app.callback(
    Output('current_cluster', 'value'),
    
    Input('current_cluster', 'options')
)
def set_current_cluster(available_options):
    if available_options:
        return available_options[0]['value']
    else:
        return ''
    


def get_node_details(node,pathname,reference,session):
    global directory

    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path

    list_of_infos = node.split("_")
    num_node = list_of_infos[1]

    df_node_details = pd.read_csv(tmp_dir +"/"+str(session) + "." + reference+".segments.node_positions.tsv" ,sep='\t')
    
    mini_df = df_node_details[df_node_details["Node"] == node]
    start_node = mini_df['Start'].tolist()[0]
    end_node = mini_df['End'].tolist()[0]

    cmd = "grep -P '^S\s"+num_node+"\s' "+directory+"/pangenome.gfa"
    result = os.popen(cmd).read()
    list_of_infos = result.split("\t")
    node_sequence = list_of_infos[2]
    node_sequence2 = re.sub("(.{80})", "\\1\n", node_sequence, 0, re.DOTALL)

    df_gene_positons = pd.read_csv(directory+'/genomes/genomes/'+reference+'.2.ptt',sep='\t')
    df_gene_positons[['start', 'end']] = df_gene_positons['Location'].str.split('\.\.', expand=True)
    df_gene_positons['start'] = pd.to_numeric(df_gene_positons['start'], downcast='integer', errors='coerce')
    df_gene_positons['end'] = pd.to_numeric(df_gene_positons['end'], downcast='integer', errors='coerce')
    if 'Chrom' in mini_df.columns:
        df_gene_positons = _genes_on_chromosome(df_gene_positons, mini_df['Chrom'].tolist()[0])

    query = 'start < ' + str(start_node) + ' and end > ' + str(start_node) + ' or start < ' + str(end_node) + ' and end > ' + str(end_node) + ' or start >= ' + str(start_node) + ' and end <= ' + str(end_node)
    filtered_df_gene_positions = df_gene_positons.query(query)
    genes = filtered_df_gene_positions['PID'].tolist()
    product = filtered_df_gene_positions['Product'].tolist()

    return html.Div([
        html.Div("Segment: " + str(num_node)),
        html.Div("Positions in reference genome: " + str(start_node) + "-" + str(end_node)),
        html.Div("Genes in this segment: "),
        html.Ul([html.Li(genes[i] + ": " + product[i]) for i in range(len(genes))]),

        html.Div("Sequence:"),
        html.Pre(node_sequence2)
    ])
        
#"Node: " + str(num_node) + "</div>Positions in reference genome: " + str(start_node) + "-" + str(end_node)+ "\n\n" + str(node_sequence2) 

def get_node_genes_metadata(node, pathname, reference, session):
    """
    Extracts the node ID and a list of overlapping genes with:
    - reference genome
    - start
    - end
    - gene_name
    """
    if not pathname:
        return None

    # 1. Resolve Project Path
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    directory = row[0] if row else conf["session_dir"] + "/" + pathname

    # 2. Parse clean Node ID
    # Handles "Node_123" or just "123"
    num_node = str(node).replace("Node_", "").split("_")[1] if "_" in str(node) else str(node)

    # 3. Get Node Coordinates
    # Reads the node position file generated during the heavy update
    node_pos_file = f"{tmp_dir}/{session}.{reference}.segments.node_positions.tsv"
    
    if not os.path.exists(node_pos_file):
        return {"node_id": num_node, "genes": [], "error": "Node positions file not found"}

    try:
        df_node_details = pd.read_csv(node_pos_file, sep='\t')
        mini_df = df_node_details[df_node_details["Node"] == int(num_node)]
        
        if mini_df.empty:
            return {"node_id": num_node, "genes": [], "error": "Node not found in positions"}

        start_node = int(mini_df['Start'].iloc[0])
        end_node = int(mini_df['End'].iloc[0])

        # 4. Find Overlapping Genes in PTT
        ptt_file = f"{directory}/genomes/genomes/{reference}.2.ptt"
        genes_list = []
        
        if os.path.exists(ptt_file):
            df_genes = pd.read_csv(ptt_file, sep='\t')
            
            # Ensure start/end columns exist (parse 'Location' if needed)
            if 'start' not in df_genes.columns:
                df_genes[['start', 'end']] = df_genes['Location'].str.split(r'\.\.', expand=True).astype(int)
            else:
                df_genes['start'] = pd.to_numeric(df_genes['start'], errors='coerce')
                df_genes['end'] = pd.to_numeric(df_genes['end'], errors='coerce')

            if 'Chrom' in mini_df.columns:
                df_genes = _genes_on_chromosome(df_genes, mini_df['Chrom'].iloc[0])

            # Filter logic: Overlap
            # (Gene Start < Node End) AND (Gene End > Node Start)
            query = f"(start < {end_node}) & (end > {start_node})"
            overlapping_genes = df_genes.query(query)

            for _, row in overlapping_genes.iterrows():
                genes_list.append({
                    "reference_genome": reference,
                    "start": int(row['start']),
                    "end": int(row['end']),
                    "gene_name": row['PID']
                })

        return {
            "node_id": num_node,
            "genes": genes_list
        }

    except Exception as e:
        print(f"Error in get_node_genes_metadata: {e}")
        return {"node_id": num_node, "genes": [], "error": str(e)}
        
@lru_cache(maxsize=4)
def _load_ortholog_rows(matrix_file, mtime):
    """{cluster_id: list of cells} + header of 1.Orthologs_Cluster.txt, read once per file version."""
    rows = {}
    with open(matrix_file, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            tab = line.find("\t")
            if tab > 0:
                rows[line[:tab]] = line
    return header, rows


@lru_cache(maxsize=1024)
def _load_ptt_products(ptt_file, mtime):
    """{gene identifier: product} for a .ptt file (PID, Gene and Synonym columns)."""
    products = {}
    try:
        with open(ptt_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) > 8:
                    for idx in (5, 4, 3):  # PID has priority
                        if cols[idx] and cols[idx] != "-":
                            products[cols[idx]] = cols[8]
    except OSError:
        pass
    return products


def _mtime(path):
    try:
        return os.path.getmtime(path)
    except OSError:
        return 0


def _project_dir(pathname):
    """Directory of a project (registered project or user session)."""
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    return row[0] if row else conf["session_dir"] + "/" + pathname


@lru_cache(maxsize=1024)
def _load_contigs(contigs_file, mtime):
    """{locus_tag: contig} from a <strain>.contigs.tsv file."""
    contigs = {}
    try:
        with open(contigs_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 2 and cols[0] not in contigs:
                    contigs[cols[0]] = cols[1]
    except OSError:
        pass
    return contigs


@lru_cache(maxsize=1024)
def _load_ptt_positions(ptt_file, mtime, contigs_file, contigs_mtime):
    """{gene identifier (PID, Gene, Synonym): position dict} for a .ptt file.

    Coordinates of the .ptt are relative to the contig (block_id column when present,
    otherwise the contig given by <strain>.contigs.tsv)."""
    contigs = _load_contigs(contigs_file, contigs_mtime)
    positions = {}
    try:
        with open(ptt_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9 or ".." not in cols[0]:
                    continue
                try:
                    start, end = (int(x) for x in cols[0].split("..", 1))
                except ValueError:
                    continue
                synonym = cols[5] if cols[5] and cols[5] != "-" else cols[3].split("|")[-1]
                contig = cols[9] if len(cols) > 9 and cols[9] else contigs.get(synonym, "")
                info = {"Synonym": synonym, "Contig": contig, "Start": start, "End": end,
                        "Strand": cols[1], "Length": int(cols[2]) if cols[2].isdigit() else abs(end - start) + 1}
                for idx in (3, 5, 4):  # PID has priority
                    if cols[idx] and cols[idx] != "-":
                        positions.setdefault(cols[idx], info)
    except OSError:
        pass
    return positions


def get_gene_positions(project_dir, strain):
    gdir = project_dir + "/genomes/genomes/"
    ptt_file = gdir + strain + ".ptt"
    contigs_file = gdir + strain + ".contigs.tsv"
    return _load_ptt_positions(ptt_file, _mtime(ptt_file), contigs_file, _mtime(contigs_file))


_FASTA_ATTR_RE = re.compile(r"\[(?:protein_id|locus_tag|gene|ID)=([^\]\s]+)\]")


@lru_cache(maxsize=256)
def _load_fasta_index(fasta_file, mtime):
    """{identifier: sequence} for a .faa / .fna file (first word of the header + [protein_id=], [locus_tag=]...)."""
    seqs = {}
    keys, chunks = None, []

    def flush():
        if keys:
            seq = "".join(chunks)
            for k in keys:
                seqs.setdefault(k, seq)

    try:
        with open(fasta_file, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    flush()
                    header = line[1:]
                    first = header.split()[0] if header.split() else ""
                    keys = [first] + _FASTA_ATTR_RE.findall(header)
                    chunks = []
                else:
                    chunks.append(line)
            flush()
    except OSError:
        pass
    return seqs


def get_gene_sequences(project_dir, strain, genes, seq_type="protein"):
    """[(gene, header, sequence)] for the comma-separated genes of one strain."""
    ext = ".faa" if seq_type == "protein" else ".fna"
    fasta_file = project_dir + "/genomes/genomes/" + strain + ext
    index = _load_fasta_index(fasta_file, _mtime(fasta_file))
    positions = get_gene_positions(project_dir, strain)
    result = []
    for gene in str(genes).split(","):
        gene = gene.strip()
        if not gene or gene == "-":
            continue
        pos = positions.get(gene)
        candidates = [gene, gene.split("|")[-1]] + ([pos["Synonym"]] if pos else [])
        seq = next((index[c] for c in candidates if c in index), "")
        header = f"{gene} [strain={strain}]"
        if pos:
            header += f" [location={pos['Contig']}:{pos['Start']}-{pos['End']}({pos['Strand']})]"
        result.append((gene, header, seq))
    return result


def format_fasta(header, seq, width=60):
    return ">" + header + "\n" + "\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + "\n"


def build_cluster_fasta(cluster, projets, list_of_strains, seq_type="protein"):
    """(fasta text, number of sequences, list of genes without sequence) for a cluster."""
    nb_presence, rows, _ = get_cluster_details(cluster, projets, list_of_strains)
    project_dir = _project_dir(projets)
    parts, missing = [], []
    for row in rows:
        for gene, header, seq in get_gene_sequences(project_dir, row["Species"], row["Genes"], seq_type):
            if seq:
                if row.get("Product"):
                    header += f" {row['Product']}"
                parts.append(format_fasta(header, seq))
            else:
                missing.append(f"{gene} ({row['Species']})")
    return "".join(parts), len(parts), missing


def get_cluster_details(cluster,pathname,list_of_strains):

    global directory

    if not pathname:
        return 0, [], ""
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path

    matrix_file = directory + '/1.Orthologs_Cluster.txt'
    header, rows = _load_ortholog_rows(matrix_file, _mtime(matrix_file))
    line = rows.get(str(cluster).strip())
    if line is None:
        try:
            line = rows.get(str(int(float(cluster))))
        except (TypeError, ValueError):
            line = None
    if line is None:
        return 0, [], ""
    cells = line.rstrip("\n").split("\t")

    selected = set(list_of_strains)
    list_of_list = []
    nb_presence = 0
    for item, genes in zip(header, cells):
        if item == 'ClutserID' or item not in selected or genes == "-":
            continue
        ptt_file = directory + "/genomes/genomes/" + item + ".ptt"
        products = _load_ptt_products(ptt_file, _mtime(ptt_file))
        product = ""
        for gene in genes.split(","):
            product = products.get(gene.strip(), product)
        positions = get_gene_positions(directory, item)
        pos_list = [positions[g.strip()] for g in genes.split(",") if g.strip() in positions]

        def _join(key):
            values = [p[key] for p in pos_list]
            return values[0] if len(values) == 1 else ", ".join(str(v) for v in values)

        list_of_list.append({'Cluster': int(cells[0]) if cells[0].isdigit() else cells[0],
                             'Species': item, 'Genes': genes, 'Product': product,
                             'Contig': _join("Contig") if pos_list else "",
                             'Start': _join("Start") if pos_list else "",
                             'End': _join("End") if pos_list else "",
                             'Strand': _join("Strand") if pos_list else "",
                             'Length': _join("Length") if pos_list else ""})
        nb_presence += 1

    return nb_presence, list_of_list, ""



#################################################
# callback for changing list of strains for pivot
#################################################
@app.callback(
    Output('reference', 'options'),
    Output('specific_to','options'),
    Input('metadata_table','selectedRows'),
    Input('projets', 'value'),
    Input('url','hash')
     )
def update_pivot(metadata_table,projets,url):
    pathname = projets
    if url:
        pathname=url

    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path
        
    reference_list = []
    if metadata_table:
        wjdata = json.loads(json.dumps(metadata_table, indent=2))
        val = wjdata
        for strain in wjdata:
            strain_name = strain['Strain name']
            reference_list.append(strain_name)
            #cmd = "grep -c LOCUS "+directory+"/genomes/genomes/"+strain_name+".gb"
            #result = os.popen(cmd).read()

    return [{'label': i, 'value': i} for i in reference_list] , [{'label': i, 'value': i} for i in reference_list]


def _filter_vcf_python(vcf_file, samples, out_vcf):
    """Fallback of plink2 (same filters): selected genomes only, bi-allelic variants, no missing
    genotype, alternative allele present (maf > 0)."""
    keep_idx = None
    nb = 0
    with open(vcf_file, encoding="utf-8", errors="replace") as fh, open(out_vcf, "w") as out:
        for line in fh:
            if line.startswith("##"):
                out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                keep_idx = [i for i, name in enumerate(parts) if i >= 9 and name in samples]
                out.write("\t".join(parts[:9] + [parts[i] for i in keep_idx]) + "\n")
                continue
            if keep_idx is None or len(parts) < 10 or "," in parts[4] or parts[4] in (".", "*"):
                continue
            gts = [parts[i].split(":", 1)[0] for i in keep_idx]
            if any("." in g for g in gts):
                continue
            alleles = "".join(gts).replace("/", "").replace("|", "")
            if "1" not in alleles or "0" not in alleles:
                continue   # monomorphic in the selected genomes
            out.write("\t".join(parts[:8] + ["GT"] + gts) + "\n")
            nb += 1
    return nb


###############################################################################
# Cache shared between sessions. Each click on "Display graphes" creates a new session id, so the
# results of the slow steps (plink2 on the VCF, parsing of the SNPs, generateNodePAVfromGFA.pl,
# GetSyntenicBlocks.pl) were recomputed at every click although their inputs had not changed.
# They are now stored once in <tmp>/shared_cache, keyed by their inputs (files: path + size +
# modification time; selected genomes; parameters; version of the script), and hard-linked (copied
# if hard links are not possible) to the files of the new session.
# Files restored from the cache must never be rewritten in place (they are hard links): the code
# that (re)creates them removes them first (_unlink_quiet).
###############################################################################
SHARED_CACHE_DIR = os.path.join(tmp_dir, "shared_cache")
SHARED_CACHE_MAX_GB = 10   # oldest entries removed beyond this size


def _file_signature(path):
    try:
        st = os.stat(path)
        return [os.path.abspath(path), st.st_size, st.st_mtime]
    except OSError:
        return None


def _shared_cache_key(*parts):
    import hashlib
    return hashlib.sha1(json.dumps(parts, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def _unlink_quiet(path):
    try:
        os.remove(path)
    except OSError:
        pass


def _link_or_copy(src_file, dst_file):
    _unlink_quiet(dst_file)
    try:
        os.link(src_file, dst_file)
    except OSError:
        shutil.copyfile(src_file, dst_file)


def _shared_cache_touch(key):
    try:
        with open(os.path.join(SHARED_CACHE_DIR, key + ".used"), "w") as fh:
            fh.write(str(time_module.time()))
    except OSError:
        pass


def _shared_cache_restore(key, prefix):
    """Files of the cache entry <key> linked to <prefix><suffix>. True if the entry exists."""
    manifest = os.path.join(SHARED_CACHE_DIR, key + ".manifest.json")
    try:
        with open(manifest) as fh:
            suffixes = json.load(fh)
        cached = [os.path.join(SHARED_CACHE_DIR, f"{key}.{i}") for i in range(len(suffixes))]
        if not all(os.path.exists(f) for f in cached):
            return False
        for f, suffix in zip(cached, suffixes):
            _link_or_copy(f, prefix + suffix)
        _shared_cache_touch(key)
        return True
    except Exception:
        return False


def _shared_cache_store(key, prefix, suffixes):
    """<prefix><suffix> files stored in the cache entry <key> (missing files are skipped)."""
    try:
        os.makedirs(SHARED_CACHE_DIR, exist_ok=True)
        stored = []
        for suffix in suffixes:
            f = prefix + suffix
            if not os.path.exists(f):
                continue
            dst = os.path.join(SHARED_CACHE_DIR, f"{key}.{len(stored)}")
            _link_or_copy(f, dst + ".tmp")
            os.replace(dst + ".tmp", dst)
            stored.append(suffix)
        if not stored:
            return
        with open(os.path.join(SHARED_CACHE_DIR, key + ".manifest.json.tmp"), "w") as fh:
            json.dump(stored, fh)
        os.replace(os.path.join(SHARED_CACHE_DIR, key + ".manifest.json.tmp"),
                   os.path.join(SHARED_CACHE_DIR, key + ".manifest.json"))
        _shared_cache_touch(key)
        _shared_cache_prune()
    except Exception as e:
        logger.warning("Could not store results in the shared cache: %s", e)


def _shared_cache_get_json(key):
    try:
        with open(os.path.join(SHARED_CACHE_DIR, key + ".json")) as fh:
            value = json.load(fh)
        _shared_cache_touch(key)
        return value
    except Exception:
        return None


def _shared_cache_put_json(key, value):
    try:
        os.makedirs(SHARED_CACHE_DIR, exist_ok=True)
        f = os.path.join(SHARED_CACHE_DIR, key + ".json")
        with open(f + ".tmp", "w") as fh:
            json.dump(value, fh)
        os.replace(f + ".tmp", f)
        _shared_cache_touch(key)
    except Exception as e:
        logger.warning("Could not store a value in the shared cache: %s", e)


def _shared_cache_prune():
    """Removes the least recently used entries when the cache exceeds SHARED_CACHE_MAX_GB."""
    try:
        sizes, used = {}, {}
        for name in os.listdir(SHARED_CACHE_DIR):
            f = os.path.join(SHARED_CACHE_DIR, name)
            key = name.split(".", 1)[0]
            try:
                st = os.stat(f)
            except OSError:
                continue
            sizes[key] = sizes.get(key, 0) + st.st_size
            if name.endswith(".used"):
                used[key] = st.st_mtime
        total = sum(sizes.values())
        limit = SHARED_CACHE_MAX_GB * 1024 ** 3
        for key in sorted(sizes, key=lambda k: used.get(k, 0)):
            if total <= limit:
                break
            for name in os.listdir(SHARED_CACHE_DIR):
                if name.split(".", 1)[0] == key:
                    _unlink_quiet(os.path.join(SHARED_CACHE_DIR, name))
            total -= sizes[key]
    except Exception as e:
        logger.warning("Could not prune the shared cache: %s", e)


def _vcf_cache_key(vcf_file, what):
    """Cache key of a result computed from the VCF of the selected genomes (<session>.selected_genomes.vcf):
    based on its .key file (source VCF + selected genomes), None if there is no .key file."""
    try:
        with open(vcf_file + ".key") as fh:
            return _shared_cache_key(what, fh.read())
    except OSError:
        return None


class _StepTimer:
    """Durations of the steps of a long callback, written in one line of the logs."""
    def __init__(self, label):
        self.label = label
        self.t0 = self.t = time_module.time()
        self.steps = []

    def step(self, name):
        now = time_module.time()
        self.steps.append(f"{name} {now - self.t:.1f}s")
        self.t = now

    def done(self):
        logger.warning("%s: %.1f s (%s)", self.label, time_module.time() - self.t0, ", ".join(self.steps))


def _filter_vcf_of_selected_genomes(vcf_file, samples_file, out_prefix):
    """<out_prefix>.vcf = variants of the selected genomes used by the tab SNPs (bi-allelic, no missing data).
    Computed with plink2, reused when neither the VCF nor the selection of genomes have changed
    (several minutes for the VCF of large eukaryotic pangenomes), Python fallback if plink2 fails."""
    out_vcf = out_prefix + ".vcf"
    key_file = out_vcf + ".key"
    with open(samples_file) as fh:
        samples = [l.strip() for l in fh if l.strip()]
    st = os.stat(vcf_file)
    key = json.dumps({"vcf": os.path.abspath(vcf_file), "size": st.st_size, "mtime": st.st_mtime, "samples": sorted(samples)})
    try:
        if os.path.exists(out_vcf) and open(key_file).read() == key:
            return out_vcf
    except Exception:
        pass
    for f in (out_vcf, key_file):
        if os.path.exists(f):
            os.remove(f)
    cache_key = _shared_cache_key("vcf_selected_genomes_v1", key)
    if _shared_cache_restore(cache_key, out_prefix):
        with open(key_file, "w") as fh:
            fh.write(key)
        logger.warning("VCF of the selected genomes reused (shared cache): plink2 not run")
        return out_vcf
    cmd_args = [
        plink2_exe, "--vcf", vcf_file,
        "--keep", samples_file,
        "--maf", "0.0001",
        "--export", "vcf",
        "--max-alleles", "2",
        "--min-alleles", "2",
        "--geno", "0.001",
        "--out", out_prefix
    ]
    t0 = time_module.time()
    try:
        res = subprocess.run(cmd_args, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out_vcf):
            logger.warning("plink2 failed on %s (code %s): %s", vcf_file, res.returncode,
                           ((res.stdout or "") + (res.stderr or ""))[-3000:])
    except Exception as e:
        logger.warning("plink2 could not be run (%s): %s", plink2_exe, e)
    if not os.path.exists(out_vcf):
        try:
            nb = _filter_vcf_python(vcf_file, set(samples), out_vcf)
            logger.warning("VCF filtered without plink2: %d variants kept", nb)
        except Exception as e:
            logger.warning("Could not filter %s: %s", vcf_file, e)
            if os.path.exists(out_vcf):
                os.remove(out_vcf)
            return None
    logger.warning("Filtering of the VCF for the selected genomes: %.1f s", time_module.time() - t0)
    with open(key_file, "w") as fh:
        fh.write(key)
    _shared_cache_store(cache_key, out_prefix, [".vcf"])
    return out_vcf


def _chrom_key(name):
    """Chromosome name compared without "chr"/"Chr"/"chromosome" prefix, leading zeros and ":start-end"
    suffix, so that "1", "chr1" and "Chr01" designate the same chromosome (same rule as generateNodePAVfromGFA.pl)."""
    c = str(name if name is not None else "").strip().lower()
    c = re.sub(r":\d+-\d+$", "", c)
    c = re.sub(r"^(chromosome|chrom|chr)[_\-]?", "", c)
    c = re.sub(r"^0+(?=\d)", "", c)
    return c


def _chrom_sort_key(name):
    k = _chrom_key(name)
    return (0, int(k), "") if k.isdigit() else (1, 0, k)


def _gfa_chromosomes(gfa_file):
    """{genome: [chromosome names in the order of the GFA]} from the path names (P lines genome#hap#chrom,
    W lines). Cached in tmp_dir (one small json per GFA, recomputed when the GFA changes)."""
    st = os.stat(gfa_file)
    cache = os.path.join(tmp_dir, re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.abspath(gfa_file))[-150:] + ".chromosomes.json")
    try:
        with open(cache) as fh:
            cached = json.load(fh)
        if cached.get("size") == st.st_size and cached.get("mtime") == st.st_mtime:
            return cached["chromosomes"]
    except Exception:
        pass
    chromosomes = {}
    with open(gfa_file, "rb") as fh:
        for line in fh:
            if line[:2] == b"P\t":
                end = line.find(b"\t", 2)
                name = line[2:end if end > 0 else None].decode("utf-8", "replace").strip()
                parts = name.split("#", 2)
                genome, chrom = parts[0], (parts[2] if len(parts) == 3 else "")
            elif line[:2] == b"W\t":
                parts = line[:4096].decode("utf-8", "replace").split("\t")
                if len(parts) < 4:
                    continue
                genome, chrom = parts[1], parts[3]
            else:
                continue
            lst = chromosomes.setdefault(genome, [])
            if chrom not in lst:
                lst.append(chrom)
    try:
        os.makedirs(tmp_dir, exist_ok=True)
        with open(cache, "w") as fh:
            json.dump({"size": st.st_size, "mtime": st.st_mtime, "chromosomes": chromosomes}, fh)
    except Exception as e:
        logger.warning("Could not write %s: %s", cache, e)
    return chromosomes


# Circos of the tab Genes: the complete tracks (all genes) are kept on the server
# (<tmp>/<session>.genes_circos.json) and only the requested view is sent to the browser:
#   - one chromosome of the reference: genes of this chromosome;
#   - all chromosomes: genes, or densities of genes per window for large genomes with several chromosomes
#     (tens of thousands of genes of a few kb on chromosomes of tens of Mb cannot be drawn individually).
GENES_CIRCOS_DENSITY_MIN_LENGTH = 20_000_000   # bp, total length of the reference
# one chromosome selected: densities too beyond this length (genes of ~1 kb are much less than a pixel)
GENES_CIRCOS_SINGLE_DENSITY_MIN_LENGTH = 10_000_000
GENES_CIRCOS_DENSITY_MIN_ITEMS = 20000         # genes in a track
GENES_CIRCOS_NB_WINDOWS = 300                  # windows over the whole genome in density mode


def _genes_circos_file(session):
    return tmp_dir + "/" + str(session) + ".genes_circos.json"


def _load_genes_circos_state(session):
    try:
        with open(_genes_circos_file(session)) as fh:
            return json.load(fh)
    except Exception:
        return {}


def _is_display(items):
    return bool(items) and isinstance(items[0], dict) and bool(items[0].get("_display"))


def _genes_circos_tracks_from_server(session):
    """Tracks of the Circos of genes as displayed in the browser, rebuilt from the copy kept on the
    server (data marked "_display": _genes_circos_display replaces them by the complete version).
    The callbacks no longer receive the tracks from the browser (up to several MB per click).
    [] when no Circos was built for this session."""
    state = _load_genes_circos_state(session) if session else {}
    full = (state or {}).get("tracks") or []
    if not full:
        return []
    out = []
    for t in full:
        t = t or {}
        out.append({"type": t.get("type", "HIGHLIGHT"), "config": dict(t.get("config") or {}),
                    "data": [{"_display": True}]})
    while len(out) < 4:
        out.append({"type": "HIGHLIGHT", "config": {}, "data": [{"_display": True}]})
    return out


def _genes_circos_display(session, layout, tracks, chromosome=None):
    """(layout, tracks) to send to the Circos of genes. layout / tracks are those built by a callback:
    tracks (or layout) already transformed for the display (marked with "_display") are replaced by
    the complete version kept on the server, the others become the new complete version.
    layout=None: layout unchanged. chromosome=None: chromosome previously chosen."""
    if not session or tracks is None:
        return layout, tracks
    state = _load_genes_circos_state(session)
    full_layout = state.get("layout") or []
    if layout is not None and not _is_display(layout):
        full_layout = [{k: v for k, v in b.items() if k != "_display"} for b in layout]
    full_tracks = state.get("tracks") or []
    full_tracks = (full_tracks + [None] * len(tracks))[:len(tracks)]
    for i, t in enumerate(tracks):
        data = t.get("data") or []
        if _is_display(data) and full_tracks[i] is not None:
            continue
        full_tracks[i] = {"type": t.get("type", "HIGHLIGHT"), "config": t.get("config"),
                          "data": [] if _is_display(data) else data}
    if chromosome is None:
        chromosome = state.get("chromosome", "all")
    ids = [str(b.get("id")) for b in full_layout]
    if chromosome != "all" and chromosome not in ids:
        chromosome = "all"
    blocks = sorted(full_layout, key=lambda b: _chrom_sort_key(b.get("id")))

    def mark(items):
        return [dict(item, _display=True) for item in items]

    shown_blocks = blocks if chromosome == "all" else [b for b in blocks if str(b.get("id")) == chromosome]
    shown_ids = {str(b.get("id")) for b in shown_blocks}
    total = sum(int(float(b.get("len") or 0)) for b in shown_blocks)
    n_items = max([sum(1 for i in t["data"] if str(i.get("block_id")) in shown_ids) for t in full_tracks if t] + [0])
    if chromosome == "all":
        density = (len(blocks) > 1
                   and (total > GENES_CIRCOS_DENSITY_MIN_LENGTH or n_items > GENES_CIRCOS_DENSITY_MIN_ITEMS))
    else:
        density = total > GENES_CIRCOS_SINGLE_DENSITY_MIN_LENGTH or n_items > GENES_CIRCOS_DENSITY_MIN_ITEMS
    window = max(1000, int(total / GENES_CIRCOS_NB_WINDOWS)) if density else None

    if chromosome == "all":
        disp_layout = mark(blocks)
    else:
        disp_layout = mark([b for b in blocks if str(b.get("id")) == chromosome])
    disp_tracks = []
    for t in full_tracks:
        if t is None:
            disp_tracks.append({"type": "HIGHLIGHT", "data": [], "config": {}})
            continue
        cfg = dict(t.get("config") or {})
        if density:
            counts = {}
            for item in t["data"]:
                try:
                    key = (str(item.get("block_id")), int(float(item.get("start"))) // window)
                except (TypeError, ValueError):
                    continue
                counts[key] = counts.get(key, 0) + 1
            data = []
            for b in shown_blocks:
                length = int(float(b.get("len") or 0))
                for w in range((length + window - 1) // window):
                    data.append({"block_id": str(b.get("id")), "start": w * window,
                                 "end": min((w + 1) * window, length), "value": counts.get((str(b.get("id")), w), 0)})
            cfg = {"innerRadius": cfg.get("innerRadius"), "outerRadius": cfg.get("outerRadius"),
                   "color": cfg.get("color"), "tooltipContent": {"name": "value"}}
            disp_tracks.append({"type": "HISTOGRAM", "data": mark(data), "config": cfg})
        else:
            items = t["data"] if chromosome == "all" else [i for i in t["data"] if str(i.get("block_id")) == chromosome]
            if not items and disp_layout:
                # invisible element: keeps the mark of a displayed track
                items = [{"block_id": str(disp_layout[0]["id"]), "start": 0, "end": 0, "name": ""}]
            disp_tracks.append({"type": t.get("type", "HIGHLIGHT"), "data": mark(items), "config": cfg})
    try:
        with open(_genes_circos_file(session), "w") as fh:
            json.dump({"layout": full_layout, "tracks": full_tracks, "chromosome": chromosome,
                       "show": len(blocks) > 1, "density": density, "window": window,
                       "chromosomes": [str(b.get("id")) for b in blocks]}, fh)
    except Exception as e:
        logger.warning("Could not save the circos of genes: %s", e)
    return disp_layout, disp_tracks


# above this size, only one chromosome is analysed by default in the tab "Segments" (computing time)
SEGMENTS_ALL_CHROMOSOMES_MAX_GFA_MB = 300


def _segments_chromosome_choice(gfa_file, reference, requested=None):
    """(dropdown options, chromosome to analyse, show the dropdown) for the tab "Segments".
    The dropdown is only shown if the reference has several chromosomes; "all" = all chromosomes,
    proposed by default for small graphs only."""
    try:
        chroms = _gfa_chromosomes(gfa_file).get(str(reference), [])
    except Exception as e:
        logger.warning("Could not list the chromosomes of %s in %s: %s", reference, gfa_file, e)
        chroms = []
    chroms = sorted([c for c in chroms if c], key=_chrom_sort_key)
    if len(chroms) < 2:
        return [], "all", False
    options = [{"label": "All chromosomes", "value": "all"}] + [{"label": c, "value": c} for c in chroms]
    if requested == "all" or requested in chroms:
        return options, requested, True
    # default: first chromosome (whatever the size of the graph), unless the chromosome names are
    # specific to each genome (contigs of bacteria: "genomeA1", "genomeA2"...): all chromosomes then
    if not _segments_chromosome_names_shared(gfa_file, reference, chroms[0]):
        return options, "all", True
    return options, chroms[0], True


def _segments_chromosome_names_shared(gfa_file, reference, chromosome):
    """True if every other genome of the GFA has a chromosome of the same name (after _chrom_key) as this
    chromosome of the reference (e.g. chr1 / Chr01 / 1 in plant genomes). Otherwise (genome-specific contig
    names of bacteria), the segments of this chromosome of the reference are searched in the whole
    sequence of the other genomes (7th argument "reference" of generateNodePAVfromGFA.pl)."""
    if not chromosome or chromosome == "all":
        return True
    try:
        chroms_by_genome = _gfa_chromosomes(gfa_file)
    except Exception:
        return True
    key = _chrom_key(chromosome)
    for genome, chroms in chroms_by_genome.items():
        if str(genome) == str(reference):
            continue
        if key not in {_chrom_key(c) for c in chroms}:
            return False
    return True


def _segments_choice_file(session, reference):
    return tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.chromosome.json"


def _save_segments_chromosome_choice(session, reference, options, chromosome, show, genomes, extra=None):
    try:
        with open(_segments_choice_file(session, reference), "w") as fh:
            json.dump(dict({"options": options, "value": chromosome, "show": bool(show), "genomes": list(genomes)}, **(extra or {})), fh)
    except Exception as e:
        logger.warning("Could not save the chromosome choice of the segments: %s", e)


def _load_segments_chromosome_choice(session, reference):
    try:
        with open(_segments_choice_file(session, reference)) as fh:
            return json.load(fh)
    except Exception:
        return None


def _genes_on_chromosome(df_genes, chrom):
    """Genes of a .ptt table located on the chromosome of a segment (positions of segments are given
    per chromosome). Unchanged if the chromosome is unknown or if the .ptt has a single block_id."""
    if df_genes is None or df_genes.empty or not chrom or str(chrom) == "nan" or "block_id" not in df_genes.columns:
        return df_genes
    keys = df_genes["block_id"].astype(str).map(_chrom_key)
    selected = df_genes[keys == _chrom_key(chrom)]
    if selected.empty and keys.nunique() <= 1:
        return df_genes
    return selected


PANGENOME_SOFTWARE_FILE = "pangenome_software.json"
PANGENOME_SOFTWARE_LABELS = {"panacota": "PanACoTA", "orthofinder": "OrthoFinder", "pggb": "PGGB (PanGenome Graph Builder)"}


def read_pangenome_software(project_dir):
    """Name of the pan-genome software used for the project, read from <project_dir>/pangenome_software.json
    (written by submit_genomes.py at submission). Returns None if the file is absent or unreadable,
    so that nothing is displayed for the older projects."""
    try:
        info_file = os.path.join(str(project_dir), PANGENOME_SOFTWARE_FILE)
        if not os.path.isfile(info_file):
            return None
        with open(info_file, encoding="utf-8") as fh:
            info = json.load(fh)
        code = str(info.get("software", "")).strip().lower()
        if not code:
            return None
        return PANGENOME_SOFTWARE_LABELS.get(code, str(info.get("software_name") or code))
    except Exception as e:
        logger.warning("Could not read the pan-genome software of %s: %s", project_dir, e)
        return None


def _genbank_record_lengths(path):
    """[(LOCUS name, length in bp)] of the records of a GenBank file (.gb, or gzipped .gbff.gz).
    The length is that of the ORIGIN sequence when there is one, else the LOCUS size: the LOCUS lines of some
    uploaded files were corrupted at submission ("72SCIR234gbff20253 bp"), which made the size unreadable."""
    import gzip
    opener = gzip.open if str(path).endswith(".gz") else open
    records = []
    name, locus_len, seq_len, in_seq = None, 0, 0, False
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if in_seq:
                if line.startswith("//"):
                    in_seq = False
                else:
                    seq_len += sum(1 for c in line if c.isalpha())
                continue
            if line.startswith("LOCUS"):
                if name is not None:
                    records.append((name, seq_len if seq_len > 0 else locus_len))
                parts = line.split()
                name = parts[1] if len(parts) > 1 else ""
                m = re.match(r"^LOCUS\s+\S+\s+(\d+)\s+bp", line)
                locus_len, seq_len = (int(m.group(1)) if m else 0), 0
            elif line.startswith("ORIGIN"):
                in_seq = True
    if name is not None:
        records.append((name, seq_len if seq_len > 0 else locus_len))
    return records


def genome_assembly_stats(project_dir, strains):
    """{strain: (number of sequences, total length in bp)} read from the GenBank files of the project
    (original .gbff.gz if available, else .gb, else .gff sequence-region lines / max coordinates).
    Cached in the project directory (or in tmp_dir if it is not writable)."""
    cache_name = "genome_assembly_stats.tsv"
    cache_files = [os.path.join(project_dir, cache_name),
                   os.path.join(tmp_dir, re.sub(r"[^A-Za-z0-9_.-]", "_", str(project_dir)) + "." + cache_name)]
    stats = {}
    for f in cache_files:
        if os.path.exists(f):
            try:
                df = pd.read_csv(f, sep="\t", dtype={"strain": str})
                # rows with a null length (unreadable LOCUS size) are considered as missing and computed again
                stats = {r.strain: (int(r.nb_sequences), int(r.length)) for r in df.itertuples()
                         if r.nb_sequences > 0 and r.length > 0}
            except Exception:
                stats = {}
            break
    missing = [s for s in strains if s not in stats]
    if not missing:
        return stats
    gdir = os.path.join(project_dir, "genomes", "genomes")
    import gzip
    for strain in missing:
        nb, total = 0, 0
        candidates = [(os.path.join(gdir, strain + ".gbff.gz"), "gbff.gz"), (os.path.join(gdir, strain + ".gb"), "gb"),
                      (os.path.join(gdir, strain + ".gff"), "gff")]
        for f, kind in candidates:
            if not os.path.exists(f):
                continue
            try:
                if kind in ("gbff.gz", "gb"):
                    lengths = _genbank_record_lengths(f)
                    nb, total = len(lengths), sum(l for _, l in lengths)
                else:
                    regions, maxpos = {}, {}
                    with open(f, errors="replace") as fh:
                        for line in fh:
                            if line.startswith("##sequence-region"):
                                parts = line.split()
                                if len(parts) >= 4:
                                    regions[parts[1]] = int(parts[3])
                            elif line and not line.startswith("#"):
                                parts = line.split("\t")
                                if len(parts) > 4 and parts[4].isdigit():
                                    maxpos[parts[0]] = max(maxpos.get(parts[0], 0), int(parts[4]))
                    sizes = regions or maxpos
                    nb, total = len(sizes), sum(sizes.values())
            except Exception as e:
                print("Could not read genome statistics of", strain, ":", e)
                nb, total = 0, 0
            if nb and total:
                break
        if nb and total:
            stats[strain] = (nb, total)
    rows = [{"strain": k, "nb_sequences": v[0], "length": v[1]} for k, v in stats.items()]
    for f in cache_files:
        try:
            pd.DataFrame(rows, columns=["strain", "nb_sequences", "length"]).to_csv(f, sep="\t", index=False)
            break
        except Exception:
            continue
    return stats


def best_reference_genome(rows):
    """Default reference: the genome with the fewest sequences (chromosomes/contigs), then the largest."""
    best, best_key = None, None
    for r in rows or []:
        nb = r.get("Nb_sequences")
        size = r.get("Genome_size_Mb") or 0
        key = (nb if nb is not None else float("inf"), -size)
        if best_key is None or key < best_key:
            best, best_key = str(r.get("Strain name")), key
    return best


# Reference genome: chosen with the radio buttons of the "Reference" column of the metadata table;
# by default (or when the reference is deselected) the selected genome with the fewest chromosomes/contigs
@app.callback(
    Output('reference', 'value'),
    Output('metadata_table', 'rowTransaction', allow_duplicate=True),
    Output('reference_label', 'children'),
    Input('reference', 'options'),
    Input('metadata_table', 'cellValueChanged'),
    State('metadata_table', 'selectedRows'),
    State('metadata_table', 'rowData'),
    State('reference', 'value'),
    prevent_initial_call='initial_duplicate'
)
def choose_reference_genome(options, cell_changed, selected_rows, row_data, current):
    selected = {str(r.get("Strain name")) for r in (selected_rows or [])}
    row_data = row_data or []
    choice = None
    if ctx.triggered_id == "metadata_table":
        events = cell_changed if isinstance(cell_changed, list) else [cell_changed or {}]
        for ev in events:
            if ev.get("colId") == "Reference" and ev.get("value"):
                name = str((ev.get("data") or {}).get("Strain name"))
                if name in selected:
                    choice = name
        if choice is None:
            raise PreventUpdate
    if choice is None:
        if current in selected:
            choice = current
        else:
            choice = best_reference_genome([r for r in row_data if str(r.get("Strain name")) in selected])
    updates = [dict(r, Reference=(str(r.get("Strain name")) == choice))
               for r in row_data if bool(r.get("Reference")) != (str(r.get("Strain name")) == choice)]
    label = "Change the reference genome used for projection with the 'Reference' column."
    return (choice or ""), ({"update": updates} if updates else no_update), label
    


# Placeholder callback to trigger (heavy) graph update — you can replace body with original update_graph function
# minimal size of the segments: automatic threshold = smallest size (among those of generateNodePAVfromGFA.pl)
# keeping at most SEGMENTS_AUTO_MAX_SEGMENTS segments and SEGMENTS_AUTO_MAX_CELLS cells (segments x genomes)
SEGMENTS_AUTO_MAX_SEGMENTS = 30000
SEGMENTS_AUTO_MAX_CELLS = 300000
# Default: automatic threshold (the slider is then moved to the size chosen). A size chosen with the slider
# is kept (store segments_min_length_user) as long as the project and the reference do not change.
SEGMENTS_MIN_LENGTH_RANGE = (10, 10000)


def _segments_min_length_request(value):
    """'auto' or a size in bp (bounded to SEGMENTS_MIN_LENGTH_RANGE) from the field of the tab Segments."""
    text = str(value if value is not None else "").strip().lower().replace("bp", "").replace(" ", "")
    if text == "":
        return str(SEGMENTS_MIN_LENGTH_DEFAULT)
    if text == "auto":
        return "auto"
    try:
        size = int(float(text))
    except ValueError:
        return "auto"
    return str(min(max(size, SEGMENTS_MIN_LENGTH_RANGE[0]), SEGMENTS_MIN_LENGTH_RANGE[1]))


def _segments_min_length_for_project(user_choice, project, reference):
    """Minimal size for a new computation of the segments: the size chosen with the slider for this project
    and this reference, else 'auto' (threshold adapted to the number of segments of the pangenome)."""
    if (isinstance(user_choice, dict) and user_choice.get("project") == project
            and user_choice.get("reference") == reference and user_choice.get("size") in SEGMENTS_MIN_LENGTH_STEPS):
        return str(user_choice["size"])
    return "auto"


def _segments_min_length_from_controls(slider_index):
    """Size (bp) chosen with the slider of the tab Segments (SEGMENTS_MIN_LENGTH_DEFAULT if unknown)."""
    try:
        return str(SEGMENTS_MIN_LENGTH_STEPS[int(slider_index)])
    except (ValueError, IndexError, TypeError):
        return str(SEGMENTS_MIN_LENGTH_DEFAULT)


def _segments_scope_text(stats, chromosome):
    """'45,566 segments > 100 bp, chromosome 1' (segments analysed), '' if unknown."""
    if not stats or "min_length" not in stats:
        return ""
    where = "all chromosomes" if chromosome in (None, "", "all") else f"chromosome {chromosome}"
    return f"{stats.get('nb_segments_kept', 0):,} segments > {stats['min_length']:,} bp, {where}"


def _segments_min_length_arg(request, nb_genomes):
    """Argument of generateNodePAVfromGFA.pl: a size, or auto:<maximal number of segments>."""
    if request != "auto":
        return request
    return "auto:" + str(min(SEGMENTS_AUTO_MAX_SEGMENTS, SEGMENTS_AUTO_MAX_CELLS // max(1, nb_genomes)))


# ── Heatmap PAV of the segments: two modes ──────────────────────────────────────────────────
# "ordered": one column per segment, in the order of the reference, colour = symlog of the size
# "physical": segments at their position on the reference, width = size,
#             colour = presence (same / inverted orientation) or absence
SEGMENTS_HEATMAP_ORDERED = "ordered"
SEGMENTS_HEATMAP_PHYSICAL = "physical"
# gaps between two segments (segments below the minimal size) narrower than this fraction of the
# displayed length are not drawn (sub-pixel; this halves the number of columns)
SEGMENTS_PHYSICAL_GAP_FRACTION = 1.0 / 4000


def _segments_requested_mode_file(session):
    return f"{tmp_dir}/{session}.segments_heatmap_mode"


def _segments_requested_mode(session):
    """Mode of the segments heatmap chosen in the interface (saved by change_segments_heatmap_mode)."""
    try:
        with open(_segments_requested_mode_file(session)) as fh:
            return SEGMENTS_HEATMAP_ORDERED if fh.read().strip() == SEGMENTS_HEATMAP_ORDERED else SEGMENTS_HEATMAP_PHYSICAL
    except Exception:
        return SEGMENTS_HEATMAP_PHYSICAL   # default mode (as the radio button of the interface)


def _segments_columns_file(session, reference):
    """Columns of the heatmap in physical mode (node of each column, None = gap, and x edges);
    absent in ordered mode. Used to find the segment of a click."""
    return f"{tmp_dir}/{session}.{reference}.segments.heatmap_columns.json"


def _segments_drawn_mode_file(session, reference):
    return f"{tmp_dir}/{session}.{reference}.segments.heatmap_mode_drawn"


def _segments_drawn_mode(session, reference):
    try:
        with open(_segments_drawn_mode_file(session, reference)) as fh:
            return fh.read().strip()
    except Exception:
        return None


def _segments_heatmap_columns(session, reference):
    try:
        with open(_segments_columns_file(session, reference)) as fh:
            return json.load(fh)
    except Exception:
        return None


def _segment_from_gfa2_click(click_data, session, reference):
    """Segment (e.g. '12_3456') clicked in graph_gfa2, in both modes (None if a gap / nothing)."""
    try:
        point = click_data["points"][0]
    except Exception:
        return None
    x = point.get("x")
    if isinstance(x, str):
        return x   # ordered mode: categorical axis = segment names
    cols = _segments_heatmap_columns(session, reference) if session and reference else None
    if not cols:
        return None if x is None else str(x)
    nodes, edges = cols.get("nodes") or [], cols.get("edges") or []
    pn = point.get("pointNumber")
    if isinstance(pn, (list, tuple)) and len(pn) == 2 and isinstance(pn[1], int) and 0 <= pn[1] < len(nodes):
        return nodes[pn[1]]
    try:
        import bisect
        c = bisect.bisect_right(edges, float(x)) - 1
        return nodes[c] if 0 <= c < len(nodes) else None
    except Exception:
        return None


def _segments_physical_columns(prefix, node_names):
    """Columns of the physical heatmap: x edges (bp, cumulative if several chromosomes), index of the
    row of node_pav.tsv of each column (None = gap), node of each column, chromosomes (name, start, end)."""
    pos = pd.read_csv(prefix + ".node_positions.tsv", sep="\t", dtype={"Node": str})
    if "Chrom" not in pos.columns:
        pos["Chrom"] = ""
    pos["Chrom"] = pos["Chrom"].fillna("").astype(str)
    pos = pos.drop_duplicates(subset="Node")
    chroms, offsets, acc = [], {}, 0
    for c in dict.fromkeys(pos["Chrom"]):
        offsets[c] = acc
        end = int(pos.loc[pos["Chrom"] == c, "End"].max())
        chroms.append((c, acc, acc + end))
        acc += end
    df = pd.DataFrame({"Node": [str(n) for n in node_names], "row": range(len(node_names))}).merge(pos, on="Node", how="inner")
    df["x0"] = df["Chrom"].map(offsets).fillna(0) + df["Start"] - 1
    df["x1"] = df["Chrom"].map(offsets).fillna(0) + df["End"]
    df = df.sort_values(["x0", "row"])
    span = max(1, acc)
    gap_min = span * SEGMENTS_PHYSICAL_GAP_FRACTION
    edges, rows, nodes = [], [], []
    right = None
    for x0, x1, row, node in zip(df["x0"].tolist(), df["x1"].tolist(), df["row"].tolist(), df["Node"].tolist()):
        if right is None:
            edges.append(float(x0))
        elif x0 - right > gap_min:
            # gap (segments below the minimal size, or not in the graph): empty column
            rows.append(None)
            nodes.append(None)
            edges.append(float(x0))
        # (small gap: the segment starts at the end of the previous one)
        right = max(float(x1), edges[-1] + 1)
        edges.append(right)
        rows.append(int(row))
        nodes.append(node)
    return edges, rows, nodes, chroms


# above this number of cells (genomes x segments), the hover of the segments heatmap only gives the
# name and position of the segment (not its value in the genome): lighter figure
SEGMENTS_HOVER_FULL_MAX_CELLS = 400000


def _segments_chromosome_hover(chrom_names, field):
    """Value stored in customdata[field] for each chromosome of the reference, and text of the chromosome
    in the hover template: the name itself (one chromosome), prefix + number ('Chr%{customdata[5]:02d}')
    when all the names end with distinct numbers, else 'chromosome #k' (order of the matrix)."""
    names = [str(c) for c in chrom_names]
    if len(names) <= 1:
        name = names[0] if names else ""
        return {name: 0}, name.replace("%{", "% {")
    ref = "%{customdata[" + str(field) + "]"
    found = [re.match(r"^(.*?)(\d+)$", n) for n in names]
    if (all(found) and len({m.group(1) for m in found}) == 1
            and len({int(m.group(2)) for m in found}) == len(names)):
        prefix = found[0].group(1).replace("%{", "% {")
        widths = {len(m.group(2)) for m in found}
        padded = len(widths) == 1 and any(m.group(2).startswith("0") for m in found)
        fmt = f":0{widths.pop()}d" if padded else ""
        return {n: int(m.group(2)) for n, m in zip(names, found)}, prefix + ref + fmt + "}"
    return {n: i + 1 for i, n in enumerate(names)}, "chromosome #" + ref + "}"


def _segments_hover_data(prefix, node_names, z_original, mode):
    """customdata (genomes x segments x k, int32) and hover template of the segments heatmap: name of the
    segment ('12_3456'), start - end (and chromosome) on the reference, value in the genome (+/- size,
    0 = absent). Above SEGMENTS_HOVER_FULL_MAX_CELLS cells: name and position only (lighter); the name is
    then taken from the x axis in ordered mode."""
    n = len(node_names)
    z = np.asarray(z_original, dtype=float)
    n_genomes = z.shape[0] if z.ndim == 2 else 0
    full = n_genomes * n <= SEGMENTS_HOVER_FULL_MAX_CELLS
    name_from_x = (not full) and mode == SEGMENTS_HEATMAP_ORDERED
    # fields: [count, id,] start, end, [value,] [chromosome]
    fields = ([] if name_from_x else ["count", "id"]) + ["start", "end"] + (["value"] if full else [])
    col = {f: i for i, f in enumerate(fields)}
    count = np.zeros(n, dtype=np.int32)
    gfa_id = np.zeros(n, dtype=np.int32)
    for i, name in enumerate(node_names):
        parts = str(name).split("_")
        if len(parts) >= 2 and parts[0].isdigit() and parts[-1].isdigit():
            count[i], gfa_id[i] = int(parts[0]), int(parts[-1])
    start = np.zeros(n, dtype=np.int32)
    end = np.zeros(n, dtype=np.int32)
    chrom = np.zeros(n, dtype=np.int32)
    chrom_text = ""
    try:
        pos = pd.read_csv(prefix + ".node_positions.tsv", sep="\t", dtype={"Node": str})
        if "Chrom" not in pos.columns:
            pos["Chrom"] = ""
        pos["Chrom"] = pos["Chrom"].fillna("").astype(str)
        pos = pos.drop_duplicates(subset="Node").set_index("Node")
        values, chrom_text = _segments_chromosome_hover(list(dict.fromkeys(pos["Chrom"])), len(fields))
        pos = pos.reindex([str(x) for x in node_names])
        ok = pos["Start"].notna().values
        start[ok] = pos["Start"].values[ok].astype(np.int64)
        end[ok] = pos["End"].values[ok].astype(np.int64)
        chrom[ok] = pos["Chrom"].map(values).fillna(0).values[ok].astype(np.int64)
    except Exception as e:
        logger.warning("Positions of the segments not read for the hover: %s", e)
    several = ("customdata[" + str(len(fields))) in chrom_text
    k = len(fields) + (1 if several else 0)
    cd = np.empty((n_genomes, n, k), dtype=np.int32)
    per_segment = {"count": count, "id": gfa_id, "start": start, "end": end}
    for f, i in col.items():
        if f in per_segment:
            cd[:, :, i] = per_segment[f][None, :]
    if full and n_genomes:
        cd[:, :, col["value"]] = np.nan_to_num(z).astype(np.int64)
    if several:
        cd[:, :, len(fields)] = chrom[None, :]
    where = (chrom_text + ":") if chrom_text else ""
    name = "%{x}" if name_from_x else "%{customdata[0]}_%{customdata[1]}"
    template = ("<b>Segment " + name + "</b>"
                "<br>Position on the reference: " + where +
                "%{customdata[" + str(col["start"]) + "]:,} - %{customdata[" + str(col["end"]) + "]:,} bp"
                "<br>Genome: %{y}")
    if full:
        template += ("<br>In this genome: %{customdata[" + str(col["value"]) + "]:,}"
                     " (size in bp, negative = inverted, 0 = absent)")
    template += "<br><i>click for the details of the segment</i><extra></extra>"
    return cd, template


def _segments_save_drawn(session, reference, mode, columns):
    """Columns (physical mode only) and mode drawn, for the clicks and change_segments_heatmap_mode."""
    try:
        if columns:
            with open(_segments_columns_file(session, reference), "w") as fh:
                json.dump(columns, fh)
        else:
            _unlink_quiet(_segments_columns_file(session, reference))
        with open(_segments_drawn_mode_file(session, reference), "w") as fh:
            fh.write(mode)
    except Exception as e:
        logger.warning("Columns of the segments heatmap not saved: %s", e)


def _segments_physical_figure(session, reference, list_sp2, df_pav_node, list_strains, z_original,
                              scoary_file, specific_to, seg_scope, hover=None):
    prefix = f"{tmp_dir}/{session}.{reference}.segments"
    node_names = df_pav_node["Node"].astype(str).tolist()
    edges, rows, nodes, chroms = _segments_physical_columns(prefix, node_names)
    n_genomes = len(list_sp2)
    if not rows or not len(z_original):
        return go.Figure(), None
    sign = np.sign(np.asarray(z_original, dtype=float))          # genomes x segments: 1, -1, 0
    idx = np.array([r if r is not None else -1 for r in rows])
    z = sign[:, idx]
    z[:, idx < 0] = np.nan
    z_list = [[None if np.isnan(v) else int(v) for v in line] for line in z.tolist()]
    if hover is None:
        hover = _segments_hover_data(prefix, node_names, z_original, SEGMENTS_HEATMAP_PHYSICAL)
    cd = hover[0][:, np.where(idx < 0, 0, idx), :]   # gaps: not hovered (z = None)

    colorscale = [[0, "#b2182b"], [1 / 3, "#b2182b"], [1 / 3, "#ffffff"], [2 / 3, "#ffffff"],
                  [2 / 3, "#2166ac"], [1, "#2166ac"]]
    heatmap = go.Heatmap(
        z=z_list, x=edges, y=list_sp2, zmin=-1.5, zmax=1.5, colorscale=colorscale,
        colorbar=dict(tickvals=[-1, 0, 1], ticktext=["Present (inverted)", "Absent", "Present"], len=0.6),
        customdata=cd, hovertemplate=hover[1],
        hoverongaps=False)

    multi = len(chroms) > 1
    x_title = ("Cumulative position on the reference chromosomes (bp)" if multi
               else "Position on the reference" + (f" (chromosome {chroms[0][0]})" if chroms and chroms[0][0] else "") + " (bp)")
    title = ('Presence/absence matrix of segments in the pangenome graph' + seg_scope +
             '. <br>Segments are drawn at their position in the reference genome, with a width proportional to their size. '
             'Grey = regions without analysed segment.')

    pvalues = None
    if specific_to is not None and len(specific_to) > 0 and scoary_file and os.path.exists(scoary_file):
        df_sc = pd.read_csv(scoary_file)
        df_sc["log_pval"] = -np.log10(df_sc["Naive_p"])
        pvalues = pd.merge(df_sc, df_pav_node, on="Node", how="right")["log_pval"].tolist()

    if pvalues is not None:
        fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.5, 0.5], vertical_spacing=0.05)
        fig.add_trace(heatmap, row=1, col=1)
        xs, ys = [], []
        for c, r in enumerate(rows):
            if r is not None:
                xs.append((edges[c] + edges[c + 1]) / 2)
                ys.append(pvalues[r])
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", marker=dict(size=5, color="MediumPurple")), row=2, col=1)
        fig.update_yaxes(title_text="-log10(pvalues)", row=2, col=1)
        fig.update_yaxes(tickmode="linear", autorange="reversed", row=1, col=1)
        fig.update_xaxes(title_text=x_title, row=2, col=1)
        fig.update_layout(height=900)
        title += " <br>Pan-GWAS results are shown below the PAV matrix."
    else:
        fig = go.Figure(data=heatmap)
        fig.update_yaxes(autorange="reversed", tickmode="linear")
        fig.update_xaxes(title_text=x_title)

    shapes, annotations = [], []
    if multi:
        for name, start, end in chroms:
            if start > 0:
                shapes.append(dict(type="line", xref="x", yref="paper", x0=start, x1=start, y0=0, y1=1,
                                   line=dict(color="black", width=1)))
            annotations.append(dict(x=(start + end) / 2, y=1.0, xref="x", yref="paper", yanchor="bottom",
                                    text=str(name), showarrow=False, font=dict(size=10)))
    fig.update_layout(title=title, plot_bgcolor="#d9d9d9", shapes=shapes, annotations=annotations,
                      meta={"segment_columns": nodes, "segment_edges": edges})
    fig.update_xaxes(showgrid=False, zeroline=False)
    fig.update_yaxes(showgrid=False)
    return fig, {"nodes": nodes, "edges": edges}


def _segments_heatmap_figure(session, reference, list_sp2, specific_to, seg_scope, mode=SEGMENTS_HEATMAP_ORDERED):
    """PAV heatmap of the segments (graph_gfa2) from the outputs of generateNodePAVfromGFA.pl.
    Returns (figure, node_names)."""
    scoary_output_file2 = tmp_dir + "/" + str(session) + ".scoary_results2.txt"
    df_pav_node = pd.read_csv(tmp_dir +"/"+str(session) + "." + str(reference) + ".segments.node_pav.tsv", sep="\t")
    list_strains = df_pav_node.columns.tolist()
    list_strains.remove("Node")
    node_names = df_pav_node["Node"].astype(str).tolist()
    #df_pav_node = df_pav_node[list_strains]
    z_original = pd.DataFrame(columns=[])
    if not df_pav_node.empty:
        transposed_df_pav_node = df_pav_node[list_strains].transpose()
        # genomes without any path in the analysed region are absent from the file: 0
        df_ordered = transposed_df_pav_node.reindex(list_sp2).fillna(0)
        z_original = df_ordered.values

    prefix = f"{tmp_dir}/{session}.{reference}.segments"
    if mode == SEGMENTS_HEATMAP_PHYSICAL and not df_pav_node.empty:
        try:
            graph_gfa2, columns = _segments_physical_figure(session, reference, list_sp2, df_pav_node, list_strains,
                                                            z_original, scoary_output_file2, specific_to, seg_scope)
            if columns:
                _segments_save_drawn(session, reference, SEGMENTS_HEATMAP_PHYSICAL, columns)
                return graph_gfa2, node_names
        except Exception as e:
            logger.warning("Physical view of the segments not built: %s", e)
    mode = SEGMENTS_HEATMAP_ORDERED
    hover = (_segments_hover_data(prefix, node_names, z_original, mode) if not df_pav_node.empty
             else (None, None))

    # Transformation symlog (float32: lighter figure)
    z_symlog = (np.sign(z_original) * np.log10(np.abs(z_original) + 1)).astype(np.float32)

    if specific_to is not None and len(specific_to) > 0 and os.path.exists(scoary_output_file2):

        df_scoary_results2 = pd.read_csv(scoary_output_file2)
        df_scoary_results2["log_pval"] = -np.log10(df_scoary_results2["Naive_p"])
        #df_pav_node = pd.read_csv(tmp_dir +"/"+str(session) + "." + str(reference) + ".segments.node_pav.tsv", sep="\t")
        merged_with_positions_scoary2 = pd.merge(df_scoary_results2, df_pav_node, left_on='Node', right_on='Node', how='right')
        pvalues_list2 = merged_with_positions_scoary2['log_pval'].tolist()
        graph_gfa2 = make_subplots(
            rows=2,
            cols=1,
            shared_xaxes=True,
            row_heights=[0.5, 0.5], 
            vertical_spacing=0.05
        )
        # Heatmap
        graph_gfa2.add_trace(
            go.Heatmap(
                    z=z_symlog,
                    x=node_names,
			y=list_sp2,
                    colorscale='RdBu',
                    zmid=0,
                    customdata=hover[0],
                    hovertemplate=hover[1] or 'x: %{x}<br>y: %{y}<extra></extra>',
                    hoverongaps = False),
            row=1,
            col=1
        )
        # Scatter
        graph_gfa2.add_trace(
            go.Scatter(
                
                x=node_names,
                y=pvalues_list2,
                mode="markers",
                #hover_data=["Gene","log_pval"],
                marker=dict(size=5, color='MediumPurple')
            ),
            row=2,
            col=1
        )
        graph_gfa2.update_yaxes(title_text="-log10(pvalues)", row=2, col=1)
        graph_gfa2.update_yaxes(tickmode="linear", row=1, col=1)
        graph_gfa2.update_layout(height=900)
        graph_gfa2.update_layout(title='Presence/absence matrix of segments in the pangenome graph' + seg_scope + '. <br>Segments are ordered according to their position in the reference genome. The color scale is symlog transformed (base 10) of the segment size. <br>Pan-GWAS results are shown below the PAV matrix.')

    else:

        graph_gfa2 = go.Figure(data=go.Heatmap(
                z=z_symlog,
                x=node_names,
                y=list_sp2,
                colorscale='RdBu',
                zmid=0,
                showscale=True,
                customdata=hover[0],
                hovertemplate=hover[1] or 'x: %{x}<br>y: %{y}<extra></extra>',
                hoverongaps = False))
        graph_gfa2.update_yaxes(autorange="reversed",tickmode="linear")
        graph_gfa2.update_layout(
            title='Presence/absence matrix of segments in the pangenome graph' + seg_scope + '. <br>Segments are ordered according to their position in the reference genome. The color scale is symlog transformed (base 10) of the segment size.',
        )

    _segments_save_drawn(session, reference, SEGMENTS_HEATMAP_ORDERED, None)
    return graph_gfa2, node_names


# files written by generateNodePAVfromGFA.pl (<prefix>.<suffix>)
SEGMENTS_PERL_OUTPUTS = [".stats.txt", ".node_positions.tsv", ".node_pav.tsv", ".node_pav.binary.csv",
                         ".segments_x.txt", ".segments_y.txt"]


def _build_segments_outputs(directory, session, reference, list_sp2, specific_to, chromosome=None, min_length=None):
    """Segments of the pangenome graph (tab "Segments"): runs generateNodePAVfromGFA.pl on the selected
    chromosome of the reference and builds the PAV matrix and upset plot of segments."""
    tab_style_segments = { 'display' : 'none'}
    node_names = []   # populated below if GFA file is present
    gfa_file = directory+"/pangenome.gfa"
    graph_gfa = go.Figure()
    graph_gfa2 = go.Figure()
    upset_plot_segments = None
    nb_segments = 0
    nb_links = 0
    seg_scope = ""
    if os.path.exists(gfa_file) and os.path.getsize(gfa_file) > 0:

        tab_style_segments = marker_tab_style  
        
        # chromosome of the reference to analyse (choice shown only if the reference has several chromosomes)
        options, chromosome, show = _segments_chromosome_choice(gfa_file, reference, chromosome)
        min_length_request = _segments_min_length_request(min_length)
        _save_segments_chromosome_choice(session, reference, options, chromosome, show, list_sp2,
                                         {"min_length_request": min_length_request})
        cmd_args = [
            "perl", "generateNodePAVfromGFA.pl",
            f"{directory}/pangenome.gfa",
            str(reference),
            f"{tmp_dir}/{session}.{reference}.segments",
            ",".join(list_sp2),
            "" if chromosome == "all" else str(chromosome),
            _segments_min_length_arg(min_length_request, len(list_sp2))
        ]
        if chromosome != "all" and not _segments_chromosome_names_shared(gfa_file, reference, chromosome):
            # chromosome filter on the reference only: other genomes taken whole
            cmd_args.append("reference")
        dprint(cmd_args)
        seg_prefix = f"{tmp_dir}/{session}.{reference}.segments"
        seg_cache_key = _shared_cache_key("segments_v2", _file_signature(gfa_file), str(reference), list(list_sp2),
                                          cmd_args[6:], _file_signature("generateNodePAVfromGFA.pl"))
        # outputs of a previous chromosome removed (they may be hard links to the shared cache)
        for _suffix in SEGMENTS_PERL_OUTPUTS + [".stats.json"]:
            _unlink_quiet(seg_prefix + _suffix)
        if _shared_cache_restore(seg_cache_key, seg_prefix):
            logger.warning("Segments (chromosome %s) reused (shared cache): generateNodePAVfromGFA.pl not run", chromosome or "all")
        else:
            _t0 = time_module.time()
            res = subprocess.run(cmd_args, capture_output=True, text=True)
            logger.warning("generateNodePAVfromGFA.pl (chromosome %s): %.1f s", chromosome or "all", time_module.time() - _t0)
            if res.returncode != 0:
                logger.warning("generateNodePAVfromGFA.pl failed: %s", (res.stderr or "")[-2000:])
            else:
                _shared_cache_store(seg_cache_key, seg_prefix, SEGMENTS_PERL_OUTPUTS)

        # stats.txt: segments and links of the whole graph [, segments kept, size threshold, auto/fixed, kept length]
        seg_stats = {"min_length_request": min_length_request}
        with open(tmp_dir +"/"+str(session) + "." + str(reference)+".segments.stats.txt",'r') as file:
            for line in file:
                infos = line.strip().split(",")
                nb_segments = infos[0]
                nb_links = infos[1]
                seg_stats.update({"nb_segments_graph": int(infos[0]), "nb_links_graph": int(infos[1])})
                if len(infos) >= 6:
                    seg_stats.update({"nb_segments_kept": int(infos[2]), "min_length": int(infos[3]),
                                      "min_length_mode": infos[4], "kept_length": int(infos[5])})
        _save_segments_chromosome_choice(session, reference, options, chromosome, show, list_sp2, seg_stats)
        seg_scope = _segments_scope_text(seg_stats, chromosome)
        if seg_scope:
            seg_scope = " (" + seg_scope + ")"


        # (the "graph_gfa" figure built here from segments_x.txt / segments_y.txt was never displayed:
        # its Output is commented out; removed to save time)
        scoary_table2 = []
        scoary_output_file2 = tmp_dir + "/" + str(session) + ".scoary_results2.txt"
        if specific_to is not None and len(specific_to) > 0:

            dprint("TO BE MOVED")
            # with open(tmp_dir + "/" + str(session) + ".scoary_input2.csv", "a") as i:
            #     df_for_scoary = pd.read_csv(tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.node_pav.tsv",sep='\t')
            #     col_position = df_for_scoary.columns.get_loc("Node") + 1
            #     df_for_scoary.insert(col_position, "Non-unique Gene name", None)
            #     df_for_scoary.insert(col_position + 1, "Annotation", None)
            #     df_for_scoary.insert(col_position + 2, "No. isolates", None)
            #     df_for_scoary.insert(col_position + 3, "No. sequences", None)
            #     df_for_scoary.insert(col_position + 4, "Avg sequences per isolate", None)
            #     df_for_scoary.insert(col_position + 5, "Genome Fragment", None)
            #     df_for_scoary.insert(col_position + 6, "Order within Fragment", None)
            #     df_for_scoary.insert(col_position + 7, "Accessory Fragment", None)
            #     df_for_scoary.insert(col_position + 8, "Accessory Order with Fragment", None)
            #     df_for_scoary.insert(col_position + 9, "QC", None)
            #     df_for_scoary.insert(col_position + 10, "Min group size nuc", None)
            #     df_for_scoary.insert(col_position + 11, "Max group size nuc", None)
            #     df_for_scoary.insert(col_position + 12, "Avg group size nuc", None)
            #     df_for_scoary.rename(columns={'ClutserID': 'Gene'}, inplace=True)
            #     df_for_scoary.to_csv(tmp_dir + "/" + str(session) + ".scoary_input2.csv",index=False)

            # cmd_args = [
            #     scoary_exe,
            #     "-g", f"{tmp_dir}/{session}.scoary_input2.csv",
            #     "-t", f"{tmp_dir}/{session}.traits.csv",
            #     "-o", f"{tmp_dir}/{session}_scoary_output2"
            # ]
            # subprocess.run(cmd_args, capture_output=True)

            # src_pattern = f"{tmp_dir}/{session}_scoary_output2/*results.csv"
            # src_files = glob.glob(src_pattern)
            # if src_files:
            #     dst = f"{tmp_dir}/{session}.scoary_results2.txt"
            #     shutil.copy(src_files[0], dst)

            # #merged_with_positions_scoary = pd.DataFrame(columns=["Gene","Naive_p","Bonferroni_p","Odds_ratio","log_pval","start"])
            # df_scoary_results2 = pd.DataFrame(columns=["Gene","Naive_p","Bonferroni_p","Odds_ratio"])

            # if os.path.exists(scoary_output_file2):

            #     df_scoary_results2 = pd.read_csv(scoary_output_file2)

            #     #merged_with_positions_scoary = pd.merge(df_scoary_results, merged_with_positions, left_on='Gene', right_on='name')

            #     #merged_with_positions_scoary["log_pval"] = -np.log10(merged_with_positions_scoary["fisher_p"])
            #     df_scoary_results2["log_pval"] = -np.log10(df_scoary_results2["Naive_p"])

            # scoary_table2 = df_scoary_results2.to_dict('records')

        graph_gfa2, node_names = _segments_heatmap_figure(session, reference, list_sp2, specific_to, seg_scope,
                                                          _segments_requested_mode(session))

        try:
            df_upset_segments = pd.read_csv(f"{tmp_dir}/{session}.{reference}.segments.node_pav.binary.csv",index_col=0)
            df_upset_segments = df_upset_segments.reindex(columns=list_sp2).fillna(0).astype(int)
            upset_plot_segments = build_upset_plot(df_upset_segments, 'Upset plot of segments/nodes across genomes (only top 30 intersections are displayed)','Segments')
        except Exception as e:
            logger.warning("Upset plot of segments not built: %s", e)
            upset_plot_segments = None
        
	    #graph_gfa2.update_layout(width=600,margin=dict(r=10))
            #graph_gfa2.update_yaxes(tickmode="linear")

        
    
    



    return tab_style_segments, node_names, graph_gfa2, upset_plot_segments, nb_segments, nb_links


@app.callback(
        
    Output("update-status", "children"),
    Output("nb_of_genomes",'children'),
    Output("nb_of_pangenes",'children'),
    Output("nb_of_coregenes",'children'),
    Output("nb_of_singletons",'children'),
    Output("nb_of_genomes2",'children'),
    Output("nb_of_segments",'children'),
    Output("nb_of_edges",'children'),
    Output("nb_of_vntr",'children'),
    Output("nb_of_genomes3",'children'),
    Output("nb_of_snps",'children'),
    Output("nb_of_genomes4",'children'),
    Output('PAV_graph', 'figure'),
    Output('graph_upset', 'figure'),
    Output('table_pangenes', 'rowData'),
    Output('table_pangenes','columnDefs'),
    Output('table_coregenes', 'rowData'),
    Output('table_coregenes','columnDefs'),
    Output('table_accessory', 'rowData'),
    Output('table_accessory','columnDefs'),
        #Output('datatable-paging','srcDoc'),
    Output('graph_ANI', 'figure'),
    Output('graph_gene2', 'figure'),
    Output('graph_pie2', 'figure'),
    #Output('graph_COG_all', 'figure'),
    #Output('graph_COG1', 'figure'),
    Output('graph_COG2', 'figure'),
    Output('graph_modules', 'figure'),
    Output('graph_pathways', 'figure'),
    Output('rarefaction2', 'figure'),
    Output("my-dashbio-default-circos", "layout"),
    Output("my-dashbio-default-circos", "tracks"),
    Output("ref_genome", 'children'),
    #Output("table_of_search",'rowData'),
    Output("graph_macrosynteny", 'figure'),
    Output('clinker','children'),
    Output('mlva_table', 'rowData'),
    Output('graph_mlva', 'figure', allow_duplicate=True),
    Output('PCA','figure'),
    Output('iframe-content', 'src'),
    Output('iframe-snptree', 'src'),
    Output('results', 'style'),
    Output('VCF_graph', 'figure'),
    Output('sNMF', 'figure'),
    Output('sNMF_cross_entropy', 'figure'),
    
    #Output('graph_gfa', 'figure'),
    Output('graph_gfa2', 'figure'),
    Output('pav-node-names-store', 'data'),
    Output('mainloading','children'),
    Output('tab_segments','style'),
    Output('tab_repeats','style'),
    Output('tab_snps','style'),
    Output('tab_ani','style'),
    Output('tab_defense','style'),
    Output('tab_kegg','style'),
    Output('current_session','value'),
    Output('colorizing_pca','options'),
    Output('colorizing_tree','options'),
    Output('colorizing_tree1','options'),
    Output('graph_COG_selected','figure'),
    Output('graph_COG_enrichment','figure'),
    Output("nb_of_clusters",'children'),
    Output("nb_of_selected_clusters",'children'),
    Output("nb_of_selected_clusters2",'children'),
    Output("circos_legend", 'children'),
    Output("circos_legend2", 'children'),
    Output('pcoa','figure'),
    Output('table_clustering_assignation', 'rowData'),
    Output('graph_upset_segments','figure'),
    Output('graph_defense','figure'),
    State('reference', 'value'),
    State('ordering', 'value'),
    #State('sample_ordering', 'value'),
    State('colorizing', 'value'),
    State('colorizing_labels', 'value'),
    State('projets', 'value'),
    State('url','hash'),
    Input("btn-update", "n_clicks"),
    State('specific_to','value'),
    State('cluster_search','value'),
    State('bedfile','value'),
    State('metadata_table','selectedRows'),
    State("my-dashbio-default-circos", "id"),
    State("my-dashbio-default-circos", "size"),     # unused (tracks rebuilt in the callback); distinct from the State above
    State("chromosome",'value'),
    State("minimal_size_block",'value'),
    State('pav_search_type','value'),
    State('pav_search_mode','value'),
    State('pav_search_combine','value'),
    State('segments_chromosome','value'),
    State('segments_min_length','value'),
    State('segments_min_length_user','data'),

    background=True,
    prevent_initial_call=True
)
def trigger_heavy_update(reference,ordering,colorizing,colorizing_labels,proj_title,url,n_clicks,specific_to,cluster_search,bedfile,metadata_table,current_layout,current_tracks,chromosome, minimal_size_block, search_type='keyword', search_mode='highlight', search_combine='or', segments_chromosome=None, segments_min_length=None, segments_min_length_user=None):
    # the Circos is entirely rebuilt here: its layout / tracks are no longer sent by the browser
    current_layout, current_tracks = None, [{}, {}, {}, {}]
    if not proj_title:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + proj_title
    else:
        path = row[0]
    directory = path

    # the search text is no longer passed to a shell (pure pandas search): only check the type
    if not isinstance(cluster_search, str):
        cluster_search = ""
    if not isinstance(bedfile, str):
        bedfile = ""

    session = str(uuid.uuid4())

    _timer = _StepTimer("Display graphes")
    dprint("Initialisation of dataframes")

    df,df_metadata,df_ANI,merged_with_positions,list_species,list_continent,list_organisms,karyotype_dict_list,dict_list_gene_plus,dict_list_gene_minus,df_matrix = init_dataframes(path)
    list_of_lists = []
    # with clusterID
    df_metadata2 = df_metadata
    # without clusterID
    df_metadata3 = df_metadata[(df_metadata["Continent"] != "none")]
    
    #if (continent != "all"):
    #    df_metadata2 = df_metadata2[(df_metadata2["Continent"] == continent) | (df_metadata2["Continent"] == "none")]
    #    df_metadata3 = df_metadata3[df_metadata3["Continent"] == continent]
        
    #if (organism != "all"):
    #    df_metadata2 = df_metadata2[(df_metadata2["Organism"] == organism) | (df_metadata2["Organism"] == "none")]
    #    df_metadata3 = df_metadata3[df_metadata3["Organism"] == organism]

    

    list_selected = ['ClutserID']
    #if submit_samples:
    if metadata_table:
        wjdata = json.loads(json.dumps(metadata_table, indent=2))
        val = wjdata
        for strain in wjdata:
            strain_name = strain['Strain name']
            list_selected.append(strain_name)
                
    else:
        for value in df_metadata2['Strain name']:
            list_selected.append(value)
            
    
    ####################################################################
    # intersection between ordered list of samples and selected samples
    ####################################################################
    
    list_sp2 = []
    list_sp = []
    list1 = []
    for value in df.columns:
        list1.append(value)


    for value in list1:
        if value in list_selected:
            list_sp.append(value)
            if value != 'ClutserID':
                list_sp2.append(value)
      
    
    nb_pangenes = 0
    nb_coregenes = 0
    nb_specific_genes = 0
    cluster_names=[]
    cluster_indexes=[]
    df2 = df[list_sp].copy()

    # transpose and save
    df2_bis = df2.set_index("ClutserID")
    matrix01_transpose_df = df2_bis.transpose()
    pass  # debug export removed (perf): df2_bis.to_csv(tmp_dir + "/" + str(session) + ".matrix01.before_transposition.tsv",sep="\t")
    matrix01_transpose_df.to_csv(tmp_dir + "/" + str(session) + ".matrix01.tsv",sep="\t")


    # add sum column indicating the number of strains holding the gene
    df2['sum'] = df2.drop('ClutserID', axis=1).sum(axis=1)

    # keep only rows with at least one gene
    df2 = df2[df2["sum"] > 0].copy()
    
    # reset clean index
    df2.reset_index(drop=True, inplace=True)

    # remove CLUSTER tag
    df2['ClutserID'] = df2['ClutserID'].astype(str)
    df2['ClutserID'] = df2['ClutserID'].str.replace('CLUSTER000','')
    df2['ClutserID'] = df2['ClutserID'].str.replace('CLUSTER00','')
    df2['ClutserID'] = df2['ClutserID'].str.replace('CLUSTER0','')
    df2['ClutserID'] = df2['ClutserID'].str.replace('CLUSTER','')

    # initialize type column
    df2['type'] = ''

    df2.loc[df2['sum'] == 1, 'type'] = 'Strain-specific'
    df2.loc[df2['sum'] == len(list_sp2), 'type'] = 'Core-gene'
    df2.loc[
        (df2['sum'] < len(list_sp2)) & (df2['sum'] > 1),
        'type'
    ] = 'Dispensable-gene'
    

    ##############################################
    # Generate Core-gene and accessory files
    ##############################################
    dprint("Generate Core-gene and accessory files")
    with open(directory+"/cog_of_clusters.2.txt", "w") as out:
        subprocess.run(
            ["awk" , "{print $1\"\t\"$2\"\t\"$3}", directory+"/cog_of_clusters.txt"],
            stdout=out,
            check=True
        )

    df_cog_of_clusters = pd.DataFrame(columns=['Cluster', 'COG', 'COGcat'])
    if os.path.exists(directory+"/cog_of_clusters.2.txt") and os.path.getsize(directory+"/cog_of_clusters.2.txt") > 0:
        df_cog_of_clusters = pd.read_csv(directory+'/cog_of_clusters.2.txt',sep='\t')
        df_cog_of_clusters.columns = ['Cluster', 'COG', 'COGcat']

    # get only values of column ClutserID from df2, and put empty values for COG and COGcat
    else:
        df_cog_of_clusters = df2[["ClutserID"]]
        df_cog_of_clusters['COG'] = ""
        df_cog_of_clusters['COGcat'] = ""
        df_cog_of_clusters.rename(columns={'ClutserID': 'Cluster'}, inplace=True)
        df_cog_of_clusters["Cluster"] = df_cog_of_clusters["Cluster"].astype(int)
    
    


    df2[['ClutserID']] = df2[['ClutserID']].apply(pd.to_numeric)

    # get only the first COG assigned to a cluster
    df_cog_of_clusters_grouped_by_cluster = df_cog_of_clusters.groupby('Cluster').first()

    #df_cog_of_clusters_grouped_by_cluster = df_cog_of_clusters_grouped_by_cluster.astype({"Cluster": int})
    merged_with_cog = pd.merge(df2, df_cog_of_clusters_grouped_by_cluster, how="left", left_on='ClutserID', right_on='Cluster')

    # Get functions of clusters
    # If the file is missing, empty or malformed, do not crash: warn and leave the Product column empty
    functions_file = directory + "/functions_of_clusters.tsv"
    df_functions = pd.DataFrame({'Cluster': pd.Series(dtype='int64'), 'Product': pd.Series(dtype='object')})
    if os.path.exists(functions_file) and os.path.getsize(functions_file) > 0:
        try:
            df_read = pd.read_csv(functions_file, sep="\t")
            if df_read.shape[1] >= 2 and len(df_read) > 0:
                df_read = df_read.iloc[:, [0, -1]]
                df_read.columns = ['Cluster', 'Product']
                df_read['Cluster'] = pd.to_numeric(
                    df_read['Cluster'].astype(str).str.replace('CLUSTER', ''), errors='coerce')
                df_read = df_read.dropna(subset=['Cluster'])
                df_read['Cluster'] = df_read['Cluster'].astype('int64')
                df_functions = df_read
            else:
                logger.warning("functions_of_clusters.tsv has no usable content (%s): Product column will be empty", functions_file)
        except Exception as e:
            logger.warning("Could not read functions_of_clusters.tsv (%s): %s. Product column will be empty", functions_file, e)
    else:
        logger.warning("functions_of_clusters.tsv not found or empty (%s): Product column will be empty", functions_file)
    merged_with_functions = pd.merge(merged_with_cog, df_functions, how="left", left_on='ClutserID', right_on='Cluster')
    merged_with_functions['Product'] = merged_with_functions['Product'].fillna("")
    merged_with_cog = merged_with_functions

    


    

    ####################################################################
    # Generate rarefaction curve. Takes randomly N columns from dataframe
    # and counts number of pan- and core-genes
    ####################################################################
    dprint("Generate rarefaction curve")
    strain_index = 0
    df01_only = df[list_sp2]
    
    list1 = []
    list2 = []
    list3 = []

    # compute only for small datasets (otherwise it is too long to compute)
    if len(list_sp2) < 60:
        for strain in list_sp2:
            strain_index+=1
            for number in range(3):
                df_random = df01_only.sample(n=strain_index, axis='columns')
                
                df_random['sum'] = df_random.sum(axis=1)
                # get pangenes: keep only if at least one gene is present
                df_random = df_random[df_random["sum"] > 0]
                n_pangenes = len(df_random)
                df_random = df_random[df_random["sum"] == strain_index]
                n_coregenes = len(df_random)
                list1.append(str(strain_index))
                list1.append(str(strain_index))
                list2.append(str(n_pangenes))
                list2.append(str(n_coregenes))
                list3.append("Pan-genes")
                list3.append("Core-genes")

    data = {'Number strains': list1,'Number genes': list2,"Type": list3}
    df_rarefaction = pd.DataFrame(data)
    # in-memory round trip (was a file shared by all sessions in tmp_dir)
    df_rarefaction2 = pd.read_csv(io.StringIO(df_rarefaction.to_csv(index=False)),sep=',')
    fig_rarefaction = px.box(df_rarefaction2, title="Rarefaction curve",x="Number strains", y="Number genes",color="Type")

    # ##########################################################
    # # test for changing color for specific genes or strains
    # ##########################################################
    search_res2 = []
 
    # # ##############################################
    # # # get clusters specific to a subset of samples
    # # ##############################################
    # if specific_to is not None and len(specific_to) > 0:
    #     list_of_clusters = [1000]
        
    #     # 1) get clusters for which gene is present for these samples
    #     specific_to.append("ClutserID")
    #     df_specific_to = df[specific_to]
    #     df_specific_to['sum'] = df_specific_to.drop('ClutserID', axis=1).sum(axis=1)
    #     # get only if at least one gene is present
    #     df_specific_to = df_specific_to[df_specific_to["sum"] == len(specific_to)-1]
    #     # remove CLUSTER tag (TODO: to be removed)

    #     list1 = df_specific_to['ClutserID'].tolist()
    #     #list1bis = [eval(i) for i in list1]
        
        
    #     # 2) get clusters for which the number of presence correspond to the number of selected samples
    #     same_number_df = merged_with_cog[merged_with_cog["sum"] == len(specific_to)-1]
    #     list2 = same_number_df['ClutserID'].tolist()
        
    #     # 3) get overlapping clusters between the two dataframes
    #     intersected_list = [value for value in list1 if value in list2]

    #     df_search = pd.DataFrame(intersected_list, columns=['ClutserID'])
    #     search_res2 = df_search.to_dict('records')
    #     #df_specific_final2.to_csv("df_specific_to.csv")
        
    #     list_of_clusters = intersected_list

    #     df_search = pd.DataFrame(list_of_clusters, columns=['ClutserID'])
    #     search_res2 = df_search.to_dict('records')
        
    #     #for sample in list_sp2:
    #     #    df2[sample] =  np.where( (df2[sample] == 1) & (df2["ClutserID"].isin(list_of_clusters)==False),0.67,df2[sample])


    dprint("ok0")
    #################################################
    # manage Circos
    #################################################
    
    
    gene_position_file = directory+'/genomes/genomes/'+str(reference)+'.ptt'
    gene_position_file2 = directory+'/genomes/genomes/'+str(reference)+'.2.ptt'

    # Remove lines from ptt
    if is_string_without_special_character(reference):
        with open(directory+"/genomes/genomes/"+reference+".2.ptt", "w") as out:
            subprocess.run(
                ["grep" , "-P", "Location|^\d+\.\.",  directory+"/genomes/genomes/"+reference+".ptt"],
                stdout=out,
                check=True
            )


    merged_with_positions2 = []
    if os.path.exists(gene_position_file) & os.path.exists(gene_position_file2):
        #df_gene_positons = pd.read_csv('data/Xo/'+reference+'.ptt',sep='\t')
        df_gene_positons = pd.read_csv(directory+'/genomes/genomes/'+reference+'.2.ptt',sep='\t')
        df_gene_positons["PID"] = df_gene_positons["PID"].str.replace(":", "", regex=False)
        df_gene_positons = df_gene_positons.replace(to_replace='\|', value='_', regex=True)

        if 'block_id' not in df_gene_positons.columns:
            df_gene_positons.insert(0, 'block_id', 'chr1')


        # create a simplified matrix, with only the first gene if a list of genes for the reference
        simplified_df_matrix = df_matrix

        dprint(simplified_df_matrix)
        dprint(df_gene_positons)

        simplified_df_matrix[[reference]] = simplified_df_matrix[reference].str.extract('([^,]+),*', expand=True)

        merged_with_positions = _merge_with_gene_positions(simplified_df_matrix, [df_gene_positons], reference)
        
        #merged_with_positions = pd.merge(df_matrix, df_gene_positons, left_on=reference, right_on='PID')


        if len(merged_with_positions) != 0:

            # rename and reorganize columns
            merged_with_positions = merged_with_positions.rename(columns={'ClutserID': 'name'})
            merged_with_positions[['start', 'end']] = merged_with_positions['Location'].str.split('\.\.', expand=True)
            merged_with_positions2 = merged_with_positions
            #merged_with_positions.insert(0, 'block_id', 'chr1')
            merged_with_positions.insert(0, 'color', 'black')
            merged_with_positions = merged_with_positions[['name','block_id','start', 'end','color','Strand']]
            merged_with_positions['start'] = merged_with_positions['start'].astype(int)
            gene_plus_df = merged_with_positions[merged_with_positions["Strand"] == "+"]
            gene_minus_df = merged_with_positions[merged_with_positions["Strand"] == "-"]
            dict_list_gene_plus = gene_plus_df.to_dict('records')
            dict_list_gene_minus = gene_minus_df.to_dict('records')
            karyotype_df = merged_with_positions.groupby('block_id').max().reset_index()
            karyotype_df = karyotype_df.rename(columns={'block_id': 'id'})
            karyotype_df['label'] = karyotype_df.loc[:, 'id']
            karyotype_df = karyotype_df.rename(columns={'start': 'len'})
            karyotype_df = karyotype_df[['id','label','len','color']]
            karyotype_dict_list = karyotype_df.to_dict('records')
        else:
            merged_with_positions = simplified_df_matrix
            merged_with_positions = merged_with_positions.rename(columns={'ClutserID': 'name'})


    df_cog_terms = pd.read_csv('COG_terms.txt',sep='\t')
    merged_with_cog_term = pd.merge(df_cog_terms, merged_with_cog, how="right", left_on='COG', right_on='COG')


    merged_with_cog = merged_with_cog_term
    pass  # debug export removed (perf): merged_with_cog.to_csv(directory+"/merged_with_cog.txt",sep="\t")

    core_df = merged_with_cog[merged_with_cog["sum"] == len(list_sp2)]
    specific_df = merged_with_cog[merged_with_cog["sum"] == 1]

    accessory_df = merged_with_cog[(merged_with_cog["sum"] != 1) & (merged_with_cog["sum"] < len(list_sp2))]
    
    nb_pangenes = len(df2)

    nb_specific_genes = len(specific_df)
    nb_coregenes = len(core_df)
    nb_accessory = nb_pangenes - nb_specific_genes - nb_coregenes

    

    #################################################
    # pie chart
    #################################################
    dic = {}
    dic['Type'] = ['Strain-specific','Core genes','Accessory genes']
    dic['Nb'] = [nb_specific_genes,nb_coregenes,nb_accessory]
    df_synthesis = pd.DataFrame.from_dict(dic)
    
    fig_pie = px.pie(df_synthesis, values='Nb', names='Type', title='Distribution of core-genes and accessory genes')



    core_df['ClutserID'] = core_df['ClutserID'].astype(int)
    core_df_merged_with_positions = pd.merge(core_df, merged_with_positions, left_on='ClutserID', right_on='name')
    
    core_df_merged_with_positions = core_df_merged_with_positions[['name','block_id','start', 'end','color','Strand']]
    core_df_merged_with_positions.to_csv(tmp_dir + "/" + str(session) + ".core.txt",index=False,sep='\t')
    
    core_list_dict = core_df_merged_with_positions.to_dict('records')

    specific_df['ClutserID'] = specific_df['ClutserID'].astype(int)

    specific_df_merged_with_positions = pd.merge(specific_df, merged_with_positions, left_on='ClutserID', right_on='name')
    specific_df_merged_with_positions = specific_df_merged_with_positions[['name','block_id','start', 'end','color','Strand']]
    specific_list_dict = specific_df_merged_with_positions.to_dict('records')    
    
    fig_gene = px.histogram(df2, x="sum", title='Gene clusters frequency distribution')


    ################
    # Upset plot
    ################
    df_upset = df2.drop(["ClutserID","sum","type"], axis='columns')

    upset_plot = build_upset_plot(df_upset, 'Upset plot of gene content across genomes (only top 30 intersections are displayed)','Genes')

    df_upset.to_csv(tmp_dir + "/" + str(session) + ".df_upset.csv")   
        
    df_matrix.to_csv(tmp_dir + "/" + str(session) + ".df_matrix.csv")
    df2.to_csv(tmp_dir + "/" + str(session) + ".df2.csv")
    merged_with_positions2.to_csv(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")
    df_metadata3.to_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv")
    merged_with_cog.to_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv")
    df.to_csv(tmp_dir + "/" + str(session) + ".df.csv")

    core_df = merged_with_cog[merged_with_cog['type'] == "Core-gene"]
    singletons_df = merged_with_cog[merged_with_cog['type'] == "Strain-specific"]


    
    list_clusters1 = []
    list_clusters2 = []
    nb_of_selected_clusters = ""
    nb_of_selected_clusters2 = ""
    nb_of_clusters = ""
    table_cluster1 = gene_table_records(core_df)

    
    
    table_cluster2 = gene_table_records(specific_df)
    circos_legend2 = ["Core-genes"]
    circos_legend = ["Strain-specific genes"]
    if specific_to:
        ##########################################
        # get clusters respecting combination
        ##########################################
        combination = ""
        combination_opposite = ""
        for item in list_sp2:
            if item != 'ClutserID' and item in specific_to:
                combination = combination + "1"
                combination_opposite = combination_opposite + "0"
            else:
                combination = combination + "0"
                combination_opposite = combination_opposite + "1"

        df_upset = pd.read_csv(tmp_dir + "/" + str(session) + ".df_upset.csv", index_col=0)
        df2 = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)
        mask = pd.Series(
            list(map(int, combination)),
            index=df_upset.columns
        )
        selected = (df_upset == mask).all(axis=1)
        df_selected = df_upset.loc[selected]
        df_selected = df2[selected]
        df_selected.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters.csv")
        _set_default_gene_selection(session, False)
        dictionary_selected = gene_table_records(df_selected)


        ##########################################
        # get clusters respecting opposite combination
        ##########################################
        mask_opposite = pd.Series(
            list(map(int, combination_opposite)),
            index=df_upset.columns
        )
        selected = (df_upset == mask_opposite).all(axis=1)
        df_selected_opposite = df_upset.loc[selected]
        
        df_selected_opposite = df2[selected]
        df_selected_opposite.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv")

        dictionary_selected_opposite = gene_table_records(df_selected_opposite)


        list_clusters1 = df_selected["ClutserID"].tolist()
        list_clusters2 = df_selected_opposite["ClutserID"].tolist()        

        nb_of_clusters = "All Pangenes: " +str(len(df2))+ " clusters"
        nb_of_selected_clusters = "Clusters respecting PAV pattern: "+str(len(dictionary_selected))+ " clusters"
        nb_of_selected_clusters2 = "Clusters respecting opposite PAV pattern: "+str(len(dictionary_selected_opposite))+ " clusters"
        
        table_cluster1 = dictionary_selected

        table_cluster2 = dictionary_selected_opposite

        # for circos
        df_selected_merged_with_positions = pd.merge(df_selected, merged_with_positions, left_on='ClutserID', right_on='name')
        df_selected_merged_with_positions = df_selected_merged_with_positions[['name','block_id','start', 'end','color','Strand']]
        core_list_dict = df_selected_merged_with_positions.to_dict('records')

        df_selected_opposite_merged_with_positions = pd.merge(df_selected_opposite, merged_with_positions, left_on='ClutserID', right_on='name')
        df_selected_opposite_merged_with_positions = df_selected_opposite_merged_with_positions[['name','block_id','start', 'end','color','Strand']]
        specific_list_dict = df_selected_opposite_merged_with_positions.to_dict('records')

        circos_legend2 = ["Clusters respecting PAV pattern"]
        circos_legend = ["Clusters respecting opposite PAV pattern"]

    else:
        core_df.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters.csv")
        _set_default_gene_selection(session, True)     # core-genes / singletons: not colored by default
        singletons_df.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv")


        nb_of_clusters = "All Pangenes: " +str(len(df2))+ " clusters"
        nb_of_selected_clusters = "Core-genes: " +str(len(core_df))+ " clusters"
        nb_of_selected_clusters2 = "Singletons / Specific genes: " +str(len(singletons_df))+ " clusters"

            

    fig = heatmap_PAV(proj_title,session,ordering,metadata_table,reference,colorizing_labels,cluster_search,bedfile,colorizing,1,
                      search_type=search_type, search_mode=search_mode, search_combine=search_combine)

    
    #fig.update_traces(showscale=False)
    fig.update_layout(clickmode='event+select')


    #####################################################################
    # strain clustering, distance matrix, PCoA and tree
    ##################################################################### 
    #pcoa,table_clustering_assignation = update_clustering(2,"distance",0.3,session,"HierarchicalClustering")
    # Hierarchical clustering is now computed on demand (button under the gene tables).
    # Remove results of a previous run so that they are not displayed for this new selection.
    for _ext in (".clusters.tsv", ".pav_jaccard_tree.nwk", ".pcoa_coordinates.tsv", ".genome_distance.tsv", ".jaccard_distance.tsv"):
        _f = tmp_dir + "/" + str(session) + _ext
        if os.path.exists(_f):
            os.remove(_f)
    table_clustering_assignation = []
    pcoa = empty_figure()

    # pcoa_df = pcoa_df.merge(
    #     df_metadata,
    #     on="strain",
    #     how="left"
    # )
    # print(pcoa_df)

    
    #print(df_merged)


###################
# TODO: pour ajouter legende sur le circos
###################
    # colors = ['red', 'green', 'blue', 'orange']
    # labels = ['Catégorie A', 'Catégorie B', 'Catégorie C', 'Catégorie D']
    # for color, label in zip(colors, labels):
    #     fig.add_trace(go.Scatter(
    #         x=[None],  # Pas de données
    #         y=[None],
    #         mode='markers',
    #         marker=dict(size=10, color=color),
    #         legendgroup=label,
    #         showlegend=True,
    #         name=label
    #     ))

    # fig.update_layout(
    #     showlegend=True,
    #     legend=dict(
    #         title="Légende personnalisée",
    #         x=1,
    #         y=1,
    #         bgcolor="rgba(255,255,255,0.7)"
    #     )
    # )

    _timer.step("genes (tables, upset, PAV heatmap)")
    #######################
    # Defense systems
    #######################
    tab_style_defense = {'display': 'none'}
    fig_defense = None
    if os.path.exists(directory + "/defense.txt"):
        tab_style_defense = marker_tab_style 

        df_defense = pd.read_csv("/mnt/c/Users/dereeper/Documents/formation_python_scientifique_2022/dash/defense_pav.tsv",sep="\t")
        types = df_defense["Type"].astype(str).tolist()
        dprint("type ====================================")
        dprint(types)
        
        transposed_df = df_defense.transpose()

        list_ind = df_defense.columns.to_list()
        dprint(list_ind)    

        z = []
        for row in transposed_df.itertuples():
            z.append(list(row[1:]))
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [1, 'teal']]
        fig_defense = go.Figure(data=
                                      go.Heatmap(
                                            z=z,
                                            x=types,
                                            y=list_ind,
                                            zmin=0,
                                            zmax=1,
                                            colorscale=colorscale,
                                            # showscale=False
                                        )
                )


    #######################
    # ANI
    #######################

    fig_ANI = None
    tab_style_ani = {'display': 'none'}
    if os.path.exists(directory + "/fastani.out.matrix.complete.xls") and os.path.getsize(directory + "/fastani.out.matrix.complete.xls") > 0:
        tab_style_ani = marker_tab_style 
        # rows indexed by genome name (instead of 0..n-1) and same genome order for rows and columns,
        # so that strain names are displayed on both axes of the clustergram
        df_ANI_indexed = df_ANI.copy()
        df_ANI_indexed["Genomes"] = df_ANI_indexed["Genomes"].astype(str)
        df_ANI_indexed = df_ANI_indexed.drop_duplicates(subset="Genomes").set_index("Genomes")
        genomes_ani = [g for g in list_sp2 if g in df_ANI_indexed.index and g in df_ANI_indexed.columns]
        df_ANI_selected = df_ANI_indexed.loc[genomes_ani, genomes_ani]

        # Clustered heatmap with the genome names on the LEFT, between the row dendrogram and the
        # heatmap (no overlap with the color legend, kept on the right). Falls back to the original
        # dash_bio Clustergram if anything goes wrong.
        try:
            fig_ANI = build_ani_clustered_heatmap(df_ANI_selected)
        except Exception as e:
            print("ANI clustered heatmap failed, using dash_bio.Clustergram:", e)
            fig_ANI = dash_bio.Clustergram(
                data=df_ANI_selected,
                column_labels=list(df_ANI_selected.columns.values),
                row_labels=list(df_ANI_selected.index),
                height=1200,
                width=1700,
                center_values=False,
                line_width=2,
                color_map= [
                    [0.0, 'yellow'],
                    [1.0, 'red']
                ]
            )
    #fig_ANI.update_traces(showlegend=False) # does not work

    #df_ANI_selected.to_csv("export2.tsv")

    
    
    table_pangenes = gene_table_records(merged_with_cog)
    merged_with_cog.to_csv(tmp_dir + "/" + str(session) + ".export_merged_with_cog.csv")
    
    current_layout = karyotype_dict_list
    
    #current[0].update(data=circos_graph_data["cytobands"], type="HIGHLIGHT",config=highlight_config)
    current_tracks[0].update(data=dict_list_gene_plus,type="HIGHLIGHT",config=highlight_config1)
    current_tracks[1].update(data=dict_list_gene_minus,type="HIGHLIGHT",config=highlight_config2)
    current_tracks[2].update(data=core_list_dict,type="HIGHLIGHT",config=highlight_config3)
    current_tracks[3].update(data=specific_list_dict,type="HIGHLIGHT",config=highlight_config4)


    ##############################
    # COG graphes
    ##############################
    #data_COG1 = pd.DataFrame()
    data_COG2 = pd.DataFrame()
    fig_COG1 = None
    fig_COG2 = None
    # cog_category_2_counts.txt may be missing, empty or malformed (e.g. eukaryotic
    # projects without COG annotation, where the workflow wrote unrelated tables
    # into it). In that case, skip the COG graphs instead of crashing the callback.
    cog_counts_file = directory + "/cog_category_2_counts.txt"
    data_COG2_loaded = None
    if os.path.exists(cog_counts_file) and os.path.getsize(cog_counts_file) > 0:
        try:
            data_COG2_loaded = pd.read_csv(cog_counts_file, sep='\t')
            if "COG" not in data_COG2_loaded.columns:
                logger.warning("COG counts file %s has no 'COG' column (columns: %s): COG graphs skipped",
                               cog_counts_file, list(data_COG2_loaded.columns)[:5])
                data_COG2_loaded = None
        except Exception as e:
            logger.warning("COG counts file %s could not be parsed (%s): COG graphs skipped", cog_counts_file, e)
            data_COG2_loaded = None
    if data_COG2_loaded is not None:
        #data_COG1 = pd.read_csv(directory+'/cog_category_counts.txt',sep='\t')
        #data_COG1 = data_COG1.rename(columns={'COG': 'Genome'})
        data_COG2 = data_COG2_loaded
        data_COG2 = data_COG2.rename(columns={'COG': 'Genome'})
        #data_COG1_selected = data_COG1[data_COG1["Genome"].isin(list_sp2)]
        data_COG2_selected = data_COG2[data_COG2["Genome"].isin(list_sp2)]

        df_count = merged_with_cog.groupby(['COGcat']).size().reset_index(name='counts')
        pass  # debug export removed (perf): df_count.to_csv("COG.count.txt")

        occur = df_cog_of_clusters.groupby(['COG']).size()
        top30 = df_cog_of_clusters['COG'].value_counts().head(30).reset_index()
        top30.columns = ['COG', 'counts']
        top30_with_cog_term = pd.merge(df_cog_terms, top30, how="right", left_on='COG', right_on='COG')

        #dftet = px.data.tips()


        #fig_COG_all = px.pie(df_count, values='counts', names='COGcat', title='Distribution of COG categories among all clusters')
        fig_COG_all = px.bar(df_count, x='COGcat', y='counts', title='Distribution of COG categories among all clusters')
        
        
        #fig_COG1 = px.bar(data_COG1_selected, x='Genome', y=data_COG1_selected.columns, title="Distribution of COG functional categories")
        fig_COG2 = px.bar(data_COG2_selected, x='Genome', y=data_COG2_selected.columns, title="Distribution of COG functional categories")
        #fig_COG1.update_layout(
        #    yaxis_title="Number of genes with COG category"
        #)
        fig_COG2.update_layout(
            yaxis_title="Number of genes with COG category"
        )

        fig_COG2 = px.bar(top30_with_cog_term, x='counts', y='COG term', orientation='h', title="Top 30 most frequent COGs in the pangenome")


    dprint("ok2")

    ##############################
    # KEGG graphes
    ##############################
    fig_modules = None
    fig_pathways = None
    nb_kegg_modules = nb_kegg_pathways = 0
    if os.path.exists(directory+"/kegg_of_clusters.txt") and os.path.getsize(directory+"/kegg_of_clusters.txt") > 0 :

        data_kegg = pd.read_csv(directory+'/kegg_of_clusters.txt',sep='\t',header=None,names=["module", "module_name", "KO", "cluster"])
        data_kegg = data_kegg.replace(r'^\s*$', np.nan, regex=True)
        # # Les lignes sans 4e colonne deviennent NaN
        data_kegg["present"] = data_kegg["cluster"].notna()

        data_modules = data_kegg[data_kegg["module"].str.startswith("M")]
        data_pathways = data_kegg[data_kegg["module"].str.startswith("map")]

        genomes = df.columns[1:]

        df_heatmap_modules = pd.merge(df, data_modules, left_on='ClutserID', right_on='cluster')
        heat = (
            df_heatmap_modules
            .groupby("module")[genomes]
            .sum()
        )

        heat = (
            df_heatmap_modules
            .groupby("module")[genomes]
            .sum()
            .T
        )
        
        # normalization by the mean
        heat_norm = heat.sub(heat.mean(axis=0), axis=1)

        fig_modules = go.Figure(
            go.Heatmap(
                z=heat_norm.values,
                x=heat_norm.columns,
                y=heat_norm.index,
                colorscale="RdBu",
                zmid=0,
                colorbar_title="Deviation from module mean (KO)"
            )
        )


        
        nb_kegg_modules = heat_norm.shape[1]
        fig_modules.update_layout(
            title="KEGG modules: Relative KEGG module completeness across genomes",
            yaxis_title="Genomes",
            xaxis_title="KEGG modules"
        )

        df_heatmap_pathways = pd.merge(df, data_pathways, left_on='ClutserID', right_on='cluster')
        heat = (
            df_heatmap_pathways
            .groupby("module")[genomes]
            .sum()
            .T
        )
        # normalization by the mean
        heat_norm = heat.sub(heat.mean(axis=0), axis=1)

        fig_pathways = go.Figure(
            go.Heatmap(
                z=heat_norm.values,
                x=heat_norm.columns,
                y=heat_norm.index,
                colorscale="RdBu",
                zmid=0,
                colorbar_title="Deviation from pathway mean (KO)"
            )
        )
        nb_kegg_pathways = heat_norm.shape[1]
        fig_pathways.update_layout(
            title="KEGG pathways: Relative KEGG pathways completeness across genomes",
            yaxis_title="Genomes",
            xaxis_title="KEGG pathways"
        )




    # KEGG tab shown only when there is something to display
    tab_style_kegg = tab_style if (nb_kegg_modules > 0 or nb_kegg_pathways > 0) else {'display': 'none'}

    ############################################################
    # accessory-based tree
    ############################################################

    
    newick = ""

    if os.path.exists(tmp_dir + "/" + str(session) + ".pav_jaccard_tree.nwk") and os.path.getsize(tmp_dir + "/" + str(session) + ".pav_jaccard_tree.nwk") > 0:
    
        # get tree in newick format as a variable
        with open(tmp_dir + "/" + str(session) + ".pav_jaccard_tree.nwk") as fp:
            newick = fp.read()

        df_metadata.to_csv(directory+'/metadata.csv',sep=',',index=False)
        #df_metadata["Country"] = df_metadata["Country"].str.split(":", n=1).str[0].str.strip()
        df_metadata["Country"] = (
                        df_metadata["Country"]
                        .fillna("")
                        .astype(str)
                        .str.split(":", n=1)
                        .str[0]
                        .str.strip()
                    )
        
        metadata_csv = ""
        with open(directory+'/metadata.csv') as fp:
            metadata_csv = fp.read()

        df_strains_clusters = pd.read_csv(tmp_dir + "/" + str(session) + ".clusters.tsv",sep="\t")
        df_metadata_selected2 = pd.merge(df_metadata, df_strains_clusters, how="right", left_on='Strain name', right_on='strain')

        #generate_tree_html(newick, df_metadata, "Country", tmp_dir + "/" + str(session) + ".tree.html")
        generate_tree_html(newick, df_metadata_selected2, "HierarchicalClustering", "assets/tree."+str(session)+".html")

        df_pcoa = pd.read_csv(tmp_dir + "/" + str(session) + ".pcoa_coordinates.tsv",sep="\t")
        categories = sorted(df_pcoa["HierarchicalClustering"].dropna().unique())
        df_pcoa["Clusters"] = df_pcoa["HierarchicalClustering"].astype(str)
        pcoa = px.scatter(df_pcoa, 
                          x='PCoA1', 
                          y='PCoA2', 
                          hover_name="strain", 
                          hover_data=["HierarchicalClustering"],
                          color="Clusters",
                          labels=PCA_AXIS_LABELS,
                          title=GENES_ORDINATION_TITLE, 
                          category_orders={
                                "Clusters": [str(x) for x in categories]
                            },
                        )
        pcoa.update_traces(marker=dict(size=12))





    _timer.step("ANI/COG/KEGG")
    ############################################################
    # Calculate coordinates of core-genes for macrosynteny
    ############################################################

    # remove duplicates from a list
    list_selected = list(dict.fromkeys(list_selected))
    
    df_matrix_filtered = df_matrix[list_selected]
    # (core_genes.txt and the copies of the .ptt in tmp/selection.<session> were only used by
    # GetSyntenicBlocks.pl / Clinker, removed from the Macro-Synteny tab on 2026-12-10)

    list_selected.remove("ClutserID")
    list_of_species_macrosyneny = [sp for sp in list_selected
                                   if os.path.exists(directory+"/genomes/genomes/"+sp+".ptt")
                                   and os.path.getsize(directory+"/genomes/genomes/"+sp+".ptt") > 0][:MACROSYNTENY_MAX_GENOMES]

    # inputs of the macro-synteny callbacks (chromosome list, change of chromosome without Display graphes)
    graph_macrosynteny = go.Figure()
    clinker = html.Div()
    try:
        _macro_save_inputs(session, directory, reference, list(list_of_species_macrosyneny), df_matrix_filtered)
        macro_options, macro_default = macrosynteny_chromosome_options(session)
        if chromosome not in [o["value"] for o in macro_options]:
            chromosome = macro_default
        graph_macrosynteny = compute_macrosynteny_figure(session, chromosome, minimal_size_block)
        _macro_mark_displayed(session, chromosome, minimal_size_block)
    except Exception as e:
        logger.warning("Macro-synteny not computed: %s", e)
        graph_macrosynteny = _macro_empty_figure("Macro-synteny could not be computed (see the logs).")

    _timer.step("macrosynteny")
    ##############################################################################################
    # VNTR table / MLVA
    ##############################################################################################
    vntr_file = directory+'/vntr_matrix.tsv'

    list_selected = ['ID','Repeat','Flanking']
    #if submit_samples:
    if metadata_table:
        wjdata = json.loads(json.dumps(metadata_table, indent=2))
        val = wjdata
        for strain in wjdata:
            strain_name = strain['Strain name']
            list_selected.append(strain_name)


    df_vntr = pd.DataFrame(columns=['ID','Repeat','Flanking'])
    flanking_sequences = ""
    tab_style_repeats = {'display': 'none'}
    if os.path.exists(vntr_file) and os.path.getsize(vntr_file) > 0:

        tab_style_repeats = marker_tab_style

        # remove lines/markers with missing data
        vntr_file_nomissing = directory+'/vntr_matrix.nomissing.tsv'

        with open(vntr_file_nomissing, "w") as out:
            subprocess.run(
                ["grep" , "-v", "-", vntr_file],
                stdout=out,
                check=True
            )

        df_vntr = pd.read_csv(vntr_file_nomissing,sep='\t')
        df_vntr_filtered = df_vntr[list_selected]
        df_vntr = df_vntr_filtered

        # df_vntr_filtered = df_vntr.drop(list_selected, axis=1)
        # df_vntr = df_vntr_filtered

        # for row in df_vntr.itertuples():
        #     id = row[1]
        #     flanking = row[3]
        #     flanking_sequences = flanking_sequences + ">" + str(id) + "\n" + str(flanking) + "\n"
            

    
    repeat_names = df_vntr["ID"].astype(str).tolist()

    df_vntr.to_csv(tmp_dir + "/" + str(session) + ".vntr_matrix.tsv",sep='\t',index=False)
    nb_of_vntr = str(len(repeat_names))



    newdf = df_vntr.drop(["ID","Repeat","Flanking"], axis='columns')
    graph_mlva = px.imshow(newdf.T, 
                           aspect="auto",
                           labels=dict(y="Samples", x="VNTR loci", color="Number of repeats"),
                           x=repeat_names,
                           #y=list_sp2,
                           title='Genotyping matrix showing the number of repeats for each VNTR loci',
                           text_auto=True
                           )
    graph_mlva.update_yaxes(tickmode="linear") 
    mlva_table = vntr_table_records(df_vntr)
    newdf.T.to_csv(directory+ "/export_mlva.tsv",sep='\t')

    # filter samples
    selected_file = open(tmp_dir + "/" + str(session) + ".selected_genomes.txt", "w")
    list_selected.remove("ID")
    list_selected.remove("Repeat")
    list_selected.remove("Flanking")
    with open(tmp_dir + "/" + str(session) + ".selected_genomes.txt", "w") as f:
        f.write("\n".join(list_selected) + "\n")

    dprint("ok4")

    ##############################################################################################
    # SNP
    ##############################################################################################
    vcf_file = directory+"/variants.vcf"
    df_vcf_transposed = pd.DataFrame()
    df_pca = pd.DataFrame(columns=['#IID', 'PC1', 'PC2','PC3'])
    df_crossentropy = pd.DataFrame(columns=['K', 'Cross-entropy'])
    dfsnmf = pd.DataFrame(columns=['Individual','Ancestry','Cluster','K'])
    individual_order = []
    individual_order_by_Pop1 = []
    col_names = []
    nb_of_snps = 0
    tab_style_snps = {'display': 'none'}
    if os.path.exists(vcf_file) and os.path.getsize(vcf_file) > 0:

        tab_style_snps = marker_tab_style

        #################################################################
        # Phylogenetic tree from SNPs
        #################################################################
        

        _filter_vcf_of_selected_genomes(vcf_file, f"{tmp_dir}/{session}.selected_genomes.txt",
                                        f"{tmp_dir}/{session}.selected_genomes")

    if os.path.exists(f"{tmp_dir}/{session}.selected_genomes.vcf"):

        
        vcf_file = tmp_dir + "/" + str(session) + ".selected_genomes.vcf"

        # number of SNPs (without the indels), counted as in the table "All SNPs"
        nb_of_snps = str(vcf_variant_counts(vcf_file)[0])

        # SNP-based tree, PCA and sNMF are now computed on demand (button under the SNP tables).
        # Remove results of a previous run so that they are not displayed for this new selection.
        for _ext in (".dataset.tree", ".metadata.txt", ".plink.eigenvec", ".plink.eigenvec.tsv", ".pca_metadata_base.csv"):
            _f = tmp_dir + "/" + str(session) + _ext
            if os.path.exists(_f):
                os.remove(_f)
        df_metadata[df_metadata['Strain name'].isin(list_selected)].to_csv(tmp_dir + "/" + str(session) + ".snp_metadata.csv", index=False)

        #################################################################
        # --- Heatmap of genotypes from VCF ---
        #################################################################
        order_samples = pd.read_csv(directory+"/1.Orthologs_Cluster.txt", nrows=0, sep="\t").columns.tolist()
        order_samples.remove("ClutserID")
        list_sp2_sorted = [sample for sample in order_samples if sample in list_sp2]
        list_sp2 = list_sp2_sorted


        # only if vcf_file exists

        try:
            df_vcf = parse_vcf(vcf_file, int(5000), list_sp2)
            df_vcf_transposed = df_vcf.T
        except Exception as e:
            fig_VCF = px.imshow(np.zeros((2,2)))
            fig_VCF.update_layout(title=f"Error during parsing: {str(e)}")

        if df.shape[0] == 0 or df.shape[1] == 0:
            fig_VCF = px.imshow(np.zeros((2,2)))

            fig_VCF.update_layout(title="No variant or sample found(check VCF file)")

        
        

        
    fig_VCF = px.imshow(
            df_vcf_transposed.values,
            labels={'x': 'Variants', 'y': 'Samples', 'color': 'Alt allele count'},
            x=df_vcf_transposed.columns,
            y=df_vcf_transposed.index,
            aspect='auto',
            origin='upper',
            zmin=0,
            zmax=2,
            color_continuous_scale='Viridis'
    )

    fig_VCF.update_layout(
            margin=dict(l=200, r=20, t=50, b=150),
            #height=800,
            title="SNP Genotyping matrix (only the first 5000 variants are displayed)"
    )
    fig_VCF.update_yaxes(tickmode="linear") 

    
    
    
    fig_scatter = empty_figure()

    fig_snmf = empty_figure()
    fig_cross_entropy = empty_figure()


    _timer.step("VNTR + SNPs")
    #############################################################################################
    # GFA viewer
    #############################################################################################
    tab_style_segments, node_names, graph_gfa2, upset_plot_segments, nb_segments, nb_links = _build_segments_outputs(
        directory, session, reference, list_sp2, specific_to, segments_chromosome,
        _segments_min_length_for_project(segments_min_length_user, proj_title, reference))

    dprint("ok5")
    
    ##############################################################################################
    # merge main cluster table and cluster search in order to report the same columns
    ##############################################################################################
    if (len(search_res2) > 1):
        df_search = pd.DataFrame.from_dict(search_res2)
        df_search = pd.merge(df_search,merged_with_cog, left_on='ClutserID', right_on='ClutserID')
        search_res2 = df_search.to_dict('records')
        df_search = pd.merge(df_search,df_matrix, left_on='ClutserID', right_on='ClutserID')
        df_search.to_csv(directory+ "/search_results.txt",sep="\t",index=False)


    columnDefs3 = [
        {"field": "ClutserID", "headerName": "Cluster", "filter": "agTextColumnFilter", "pinned": "left", "width": 120},
        {"field": "type", "headerName": "Type", "filter": "agTextColumnFilter", "width": 150},
        {"field": "Product", "headerName": "Product", "filter": "agTextColumnFilter", "flex": 1, "minWidth": 300},
        {"field": "COG term", "headerName": "COG term", "filter": "agTextColumnFilter", "flex": 1, "minWidth": 300},
    ]
    # scoary_table = []
    # if (len(scoary_table) > 1):
    #     df_scoary = pd.DataFrame.from_dict(scoary_table)
    #     merged_with_cog = pd.merge(df_scoary,merged_with_cog, left_on='Gene', right_on='ClutserID',how = 'outer')
    #     table_pangenes = merged_with_cog.to_dict('records')
    #     columnDefs3 = [
    #         {"field": "ClutserID", "width": 120},
    #         {"field": "COG term", "width": 500},
    #         {"field": "type", "width": 150},
    #         {"field": "Odds_ratio", "width": 150},
    #         {"field": "Naive_p", "width": 150},
    #         {"field": "Bonferroni_p", "width": 150}
    #     ]
        
    # export final merged table
    merged_with_cog.to_csv(tmp_dir+ "/"+str(session)+".merged_with_cog_final.csv",sep="\t",index=False)

    list_metadata_columns = df_metadata.columns.tolist()
    list_metadata_columns.remove("Strain name")
    list_metadata_columns.append("HierarchicalClustering")

    nb_genomes = str(len(list_sp2))
    
    _timer.step("segments + tables")
    _timer.done()
    dprint("ok6")
    return "",nb_genomes, str(nb_pangenes),str(nb_coregenes), str(nb_specific_genes),nb_genomes,nb_segments,nb_links,nb_of_vntr,nb_genomes,nb_of_snps,nb_genomes,fig,upset_plot,table_pangenes,columnDefs3,table_cluster1,columnDefs3,table_cluster2,columnDefs3,fig_ANI,fig_gene,fig_pie,fig_COG2,fig_modules,fig_pathways,fig_rarefaction,*_genes_circos_display(session, current_layout, current_tracks),reference, graph_macrosynteny, clinker, mlva_table, graph_mlva, fig_scatter, "", "", {'display': 'block'}, fig_VCF, fig_snmf, fig_cross_entropy, graph_gfa2, node_names, '', tab_style_segments, tab_style_repeats, tab_style_snps, tab_style_ani,tab_style_defense, tab_style_kegg, session,list_metadata_columns + ['Population as defined by sNMF'],list_metadata_columns + ['Population as defined by sNMF'],list_metadata_columns + ['HierarchicalClustering'], empty_figure(),empty_figure(),nb_of_clusters,nb_of_selected_clusters,nb_of_selected_clusters2,circos_legend,circos_legend2, pcoa, table_clustering_assignation,upset_plot_segments,fig_defense

############################################
# Disable button during loading
############################################s
# @app.callback(
#     Output('btn-update', 'disabled'),
#     Input('btn-update', 'n_clicks'),
#     prevent_initial_call=True
# )
# def hide_update_button(n_clicks):
#     return True


# @app.callback(
#     Output('btn-update', 'disabled', allow_duplicate=True),
#     Input('current_session', 'value'),
#     prevent_initial_call=True
# )
# def show_update_button(session_value):
#     return False

    #############################################################################################
    # Extraction and visualization of a subgraph
    #############################################################################################  

@app.callback(
    Output("subgraph-result-area", "children"),
    Input("display_subgraph_segment", "n_clicks"),
    State("selected-cell-segment", "data"),
    State("stored-node-id", "data"),
    State("subgraph-steps", "value"),
    State("subgraph-bp", "value"),
    State("subgraph-viz-type", "value"),
    State("current_session", "value"),
    State('projets', 'value'),
    State('metadata_table', 'selectedRows'),
    prevent_initial_call=True
)
def run_subgraph_extraction(n_clicks,node_list_input, node_data, steps, bp_dist, viz_type, session, project_name, selected_rows):
    # Prefer the node-list text input; fall back to the stored single node

    node_ids_raw = ""
    if node_list_input:
        node_ids_raw = node_list_input.get('value')
    else:
        return dbc.Alert("No node specified! Enter node IDs in the field above or click a node on the graph.", color="warning")

    # # Parse and clean the list
    # node_ids_list = [n.strip() for n in node_ids_raw.split(',') if n.strip().isdigit()]
    # if not node_ids_list:
    #     return dbc.Alert("No valid numeric node IDs found. Please enter comma-separated integers.", color="warning")

    # segment names are "<rank>_<GFA node ID>" (node_pav.tsv): odgi needs the GFA node ID
    node_ids_list = [_gfa_node_id(n) for n in str(node_ids_raw).split(',') if str(n).strip()]
    if not node_ids_list:
        return dbc.Alert("No node specified! Enter node IDs in the field above or click a node on the graph.", color="warning")
    
    node_id = node_ids_list[0]    # primary ID (kept for BED logic / single-node paths)
    node_ids_csv = ','.join(node_ids_list)  # for -l flag

    
    # --- 1. Setup Paths ---
    row = query_db("SELECT path FROM projects WHERE title = ?", (project_name,), one=True)
    project_path = row[0] if row else conf["session_dir"] + "/" + project_name
    input_gfa = os.path.join(project_path, "pangenome.gfa")
    
    import time
    timestamp = int(time.time())
    output_base = os.path.join(tmp_dir, f"{session}_node{node_id}_{timestamp}")
    output_og = output_base + ".og"

    # --- 2. Generate BED File (from stored single-node gene metadata, if available) ---
    bed_file_path = output_base + ".genes.bed"
    has_genes = False

    if node_data and isinstance(node_data, dict) and node_data.get("genes"):
        try:
            with open(bed_file_path, "w") as f:
                for gene in node_data["genes"]:
                    f.write(f"{gene['reference_genome']}\t{gene['start']}\t{gene['end']}\t{gene['gene_name']}\n")
            has_genes = True
        except Exception as e:
            print(f"Error writing BED: {e}")

    # --- 3. Build Command ---
    # Use -l (comma-separated list) for one or more nodes
    cmd_parts = [
        "bash", os.path.join(APP_SCRIPT_DIR, "extract_subgraphs.sh"),
        "-i", input_gfa,
        "-o", output_og,
        "-l", node_ids_csv,
    ]

    # Add Selected Genomes (Paths)
    if selected_rows:
        selected_genomes = [row["Strain name"] for row in selected_rows if "Strain name" in row]
        if selected_genomes:
            paths_file_path = output_base + ".paths.txt"
            with open(paths_file_path, "w") as f:
                for genome in selected_genomes:
                    f.write(f"{genome}\n")
            cmd_parts.extend(["-p", paths_file_path])

    # Handle Mutually Exclusive Context Flags
    if bp_dist is not None and bp_dist > 0:
        cmd_parts.extend(["-L", str(bp_dist)])
    elif steps is not None and steps > 0:
        cmd_parts.extend(["-c", str(steps)])
    else:
        cmd_parts.extend(["-c", "1"])

    if has_genes:
        cmd_parts.extend(["-B", bed_file_path])
    
    # Add Visualization Flag
    
    cmd_parts.append(viz_type)

    # --- 4. Run Script ---
    full_cmd = " ".join(cmd_parts)
    dprint(f"Running: {full_cmd}")
    
    try:
        subprocess.run(cmd_parts, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        return html.Div([
            dbc.Alert("Error during extraction", color="danger"),
            html.Pre(e.stderr)
        ])

    # --- 5. Return Visualization (Now Interactive) ---
    

    # Handle Image Formats (PNG/SVG) using dcc.Graph for Zoom/Pan
    image_path = None
    mime_type = ""
    
    if viz_type == '--odgi':
        image_path = output_base + "_odgi.png"
        mime_type = "data:image/png;base64"
    elif viz_type == '--bandage':
        image_path = output_base + "_bandage.svg"
        mime_type = "data:image/svg+xml;base64"
    elif viz_type == '--vg':
        image_path = output_base + "_vg.svg"
        mime_type = "data:image/svg+xml;base64"
        
    if image_path and os.path.exists(image_path):
        # 1. Read and Encode Image
        encoded_image = base64.b64encode(open(image_path, 'rb').read()).decode('ascii')
        source_url = f"{mime_type},{encoded_image}"
        
        # 2. Get Dimensions to set graph ratio
        img_w, img_h = get_image_dimensions(image_path)
        
        # 3. Create Figure with Image Layout
        fig = go.Figure()
        
        # Add the image
        fig.add_layout_image(
            dict(
                source=source_url,
                xref="x",
                yref="y",
                x=0,
                y=0, # Plotly places image top-left at y=size_y usually, or we flip axis
                sizex=img_w,
                sizey=img_h,
                sizing="contain",
                layer="below"
            )
        )
        
        # Configure Axes
        fig.update_xaxes(visible=False, range=[0, img_w])
        # Invert Y axis so image coordinates match (0,0 at top-left)
        fig.update_yaxes(visible=False, range=[img_h, 0], scaleanchor="x")
        
        # Configure Layout for Interaction
        subgraph_title = f"Subgraph around segment {node_ids_raw}"
        if str(node_ids_raw) != node_ids_csv:
            subgraph_title += f" (GFA node {node_ids_csv})"
        if viz_type == '--bandage':
            subgraph_title += " — selected segment in red"
        fig.update_layout(
            width=1000, # or '100%' via style
            height=800,
            margin={"l": 0, "r": 0, "t": 0, "b": 0},
            dragmode="pan", # Enable Panning by default
            plot_bgcolor="white"
        )
        
        # Return Graph with config enabling scroll zoom
        return html.Div([
            html.H6(subgraph_title, className="mt-3 mb-1"),
            dcc.Graph(
                figure=fig, 
                config={'scrollZoom': True, 'displayModeBar': True},
                style={"width": "100%", "height": "80vh"}
            ),
        ])

    return dbc.Alert("Extraction finished, but no output file was found.", color="warning")

@app.callback(
    Output("giraffe-options", "style"),
    Output("bandage-options", "style"),
    Input("align-method", "value")
)
def toggle_align_method(method):
    if method == "bandage":
        return {'display': 'none'}, {'display': 'block'}
    return {'display': 'block'}, {'display': 'none'}

@app.callback(
    Output("collapse-blast", "is_open"),
    Input("btn-collapse-blast", "n_clicks"),
    State("collapse-blast", "is_open"),
)
def toggle_blast_collapse(n, is_open):
    if n:
        return not is_open
    return is_open

@app.callback(
    Output("collapse-qpaths", "is_open"),
    Input("btn-collapse-qpaths", "n_clicks"),
    State("collapse-qpaths", "is_open"),
)
def toggle_qpaths_collapse(n, is_open):
    if n:
        return not is_open
    return is_open

  #############################################################################################
    # Extraction and visualization of a subgraph based on alignments
    #############################################################################################  

# Callback: Run Sequence Alignment Script
@app.callback(
    Output("alignment-results-container", "style"),
    Output("alignment-error", "children"),
    Output("hit-selector", "options"),
    Output("hit-selector", "value"),
    Output("store-alignment-hits", "data"),
    Output("store-alignment-path", "data"),
    Input("btn-align-sequence", "n_clicks"),
    State("seq-input-fasta", "value"),
    State("seq-read-type", "value"),
    State("seq-context", "value"),      # Node Steps
    State("seq-context-bp", "value"),   # Base Pairs (NEW)
    State("current_session", "value"),
    State('projets', 'value'),
    State("align-method", "value"),
    State("bandage-blastp", "value"),
    State("bandage-ifilter", "value"),
    State("bandage-qcfilter", "value"),
    State("bandage-evfilter", "value"),
    State("bandage-alfilter", "value"),
    State("bandage-bsfilter", "value"),
    State("bandage-pathnodes", "value"),
    State("bandage-minpatcov", "value"),
    State("bandage-minhitcov", "value"),
    State("bandage-minmeanid", "value"),
    State("bandage-maxevprod", "value"),
    State("bandage-minpatlen", "value"),
    State("bandage-maxpatlen", "value"),
    State("bandage-minlendis", "value"),
    State("bandage-maxlendis", "value"),
    State("bandage-topn", "value"),
    State("metadata_table", "selectedRows"),
    prevent_initial_call=True
)
def run_sequence_alignment(n_clicks, fasta_content, read_type, context_steps, context_bp, session, project_name, method, blastp, ifilter, qcfilter, evfilter, alfilter, bsfilter, pathnodes, minpatcov, minhitcov, minmeanid, maxevprod, minpatlen, maxpatlen, minlendis, maxlendis, topn, selected_rows):
    is_valid, cleaned_fasta, error_message, seq_type = validate_fasta_input(fasta_content)
    if not is_valid:
        return {'display': 'block'}, dbc.Alert(error_message, color="danger"), [], None, None, None
    
    # 1. Setup Paths
    row = query_db("SELECT path FROM projects WHERE title = ?", (project_name,), one=True)
    project_path = row[0] if row else conf["session_dir"] + "/" + project_name
    input_gfa = os.path.join(project_path, "pangenome.gfa")
    
    # Process selected genomes
    path_list_arg = ""
    if selected_rows:
        selected_genomes = [row["Strain name"] for row in selected_rows if "Strain name" in row]
        if selected_genomes:
            path_list_arg = ",".join(selected_genomes)

    # Unique directory
    import time
    timestamp = int(time.time())
    output_dir = os.path.join(tmp_dir, f"{session}_align_{timestamp}")
    os.makedirs(output_dir, exist_ok=True)
    
    # 2. Save Fasta
    fasta_path = os.path.join(output_dir, "input.fasta")
    with open(fasta_path, "w") as f:
        f.write(cleaned_fasta)
        
    # 3. Build Command
    if method == "bandage":
        cmd = [
            "bash", "extract_subgraph_bandage.sh",
            "-f", fasta_path,
            "-g", input_gfa,
            "-d", output_dir
        ]
        if path_list_arg:
            cmd.extend(["-p", path_list_arg])
        if blastp: cmd.extend(["--blastp", str(blastp)])
        if ifilter: cmd.extend(["--ifilter", str(ifilter)])
        if qcfilter: cmd.extend(["--qcfilter", str(qcfilter)])
        if evfilter: cmd.extend(["--evfilter", str(evfilter)])
        if alfilter: cmd.extend(["--alfilter", str(alfilter)])
        if bsfilter: cmd.extend(["--bsfilter", str(bsfilter)])
        if pathnodes: cmd.extend(["--pathnodes", str(int(pathnodes))])
        if minpatcov is not None: cmd.extend(["--minpatcov", str(minpatcov)])
        if minhitcov is not None: cmd.extend(["--minhitcov", str(minhitcov)])
        if minmeanid is not None: cmd.extend(["--minmeanid", str(minmeanid)])
        if maxevprod: cmd.extend(["--maxevprod", str(maxevprod)])
        if minpatlen is not None: cmd.extend(["--minpatlen", str(minpatlen)])
        if maxpatlen is not None: cmd.extend(["--maxpatlen", str(maxpatlen)])
        if minlendis is not None and str(minlendis).strip() != "": cmd.extend(["--minlendis", str(int(minlendis))])
        if maxlendis is not None and str(maxlendis).strip() != "": cmd.extend(["--maxlendis", str(int(maxlendis))])
        if topn: cmd.extend(["--topn", str(int(topn))])
        
    else:
        # Default Vg Giraffe
        cmd = [
            "bash", "extract_subgraph_sequences.sh",
            "-f", fasta_path,
            "-g", input_gfa,
            "-d", output_dir,
            "-r", read_type
        ]
        if path_list_arg:
            cmd.extend(["-p", path_list_arg])

    # Handle mutually exclusive context logic (BP takes precedence if provided)
    if context_bp is not None and str(context_bp).strip() != "":
        cmd.extend(["-L", str(context_bp)])
    elif context_steps is not None:
        cmd.extend(["-n", str(context_steps)])
    
    dprint(f"Running Alignment: {' '.join(cmd)}")
    
    # 4. Run Script
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"Alignment Error: {e.stderr}")
        return {'display': 'block'}, dbc.Alert("Alignment failed. See server logs for details.", color="danger"), [], None, None, None

    # 5. Parse hits_metadata.json  (produced by both process_bandage_hits.py and process_gaf.py)
    manifest_path = os.path.join(output_dir, "hits_metadata.json")
    if not os.path.exists(manifest_path):
        print("No hits_metadata.json found.")
        return {'display': 'block'}, dbc.Alert("No hits found (hits_metadata.json missing).", color="warning"), [], None, None, None

    try:
        with open(manifest_path, 'r') as f:
            hits_dict = json.load(f)
    except Exception as e:
        print(f"JSON Error: {e}")
        return {'display': 'block'}, dbc.Alert("Failed to parse hits_metadata.json.", color="danger"), [], None, None, None

    if not hits_dict:
        return {'display': 'block'}, dbc.Alert("No hits found in the alignment.", color="warning"), [], None, None, None

    # Convert dict → list (both process_* scripts store dicts keyed by hit_name)
    hits_data = list(hits_dict.values())

    # 6. Populate Dropdown
    options = []
    for hit in hits_data:
        nodes = hit.get('nodes', [])
        nodes_str = ",".join(nodes) if isinstance(nodes, list) else str(nodes)
        nodes_display = nodes_str[:40] + "..." if len(nodes_str) > 40 else nodes_str
        method_tag = hit.get('method', '')
        label = f"[{method_tag}] {hit['id']} — {len(nodes) if isinstance(nodes, list) else '?'} nodes"
        options.append({'label': label, 'value': hit['id']})

    first_val = options[0]['value'] if options else None

    return {'display': 'block'}, "", options, first_val, hits_data, output_dir

    
    

@app.callback(
    Output("heatmap_of_pathway", "figure"),
    Output("pathway_info","children"),
    Input("graph_modules", "clickData"),
    Input("graph_pathways", "clickData"),
    State('projets', 'value'),
    prevent_initial_call=True
)
def update_heatmap_KEGG(module_click, pathway_click, proj_title):

    if not proj_title:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + proj_title
    else:
        path = row[0]
    directory = path

    selected_module = None
    selected_module_id = None
    if ctx.triggered_id == "graph_modules":
        click = module_click
        selected_module = click["points"][0]["x"]

    elif ctx.triggered_id == "graph_pathways":
        click = pathway_click
        selected_module = click["points"][0]["x"]

    else:
        return go.Figure()

    if click is None:
        return go.Figure()

    
    
    
    data_kegg = pd.read_csv(directory+'/kegg_of_clusters.txt',sep='\t',header=None,names=["module", "module_name", "KO", "cluster"])
    data_kegg = data_kegg.replace(r'^\s*$', np.nan, regex=True)
    data_kegg["present"] = data_kegg["cluster"].notna()

    filtered_df = data_kegg[(data_kegg['module'] == selected_module) & (data_kegg['present'] == True)]

    df_pav = pd.read_csv(directory+'/1.Orthologs_Cluster.2.txt', sep='\t')
    df_heatmap = pd.merge(filtered_df, df_pav, left_on='cluster', right_on='ClutserID')
    module_id = valeur = df_heatmap["module"].iloc[0]
    module_name = valeur = df_heatmap["module_name"].iloc[0]

    df_heatmap.drop(['module', 'module_name','present','ClutserID'], axis='columns', inplace=True)
    df_heatmap = df_heatmap.T


    x_labels = [
        f"{ko}-{int(cluster)}"
        if pd.notna(cluster) else ko
        for ko, cluster in zip(df_heatmap.loc["KO"], df_heatmap.loc["cluster"])
    ]

    heat = df_heatmap.iloc[2:].copy().astype(int)
        
    fig = go.Figure(data=
        go.Heatmap(
            z=heat.values,
            x=x_labels,
            y=heat.index,
            zmin=0,
            zmax=1,
            colorscale = [[0, 'whitesmoke'], [1, 'teal']],
            showscale=True
        )
    )

    link = html.A(f"{module_id} : {module_name}",href=f"https://www.kegg.jp/pathway/{module_id}",target="_blank")
    if ctx.triggered_id == "graph_modules":
        link = html.A(f"{module_id} : {module_name}",href=f"https://www.kegg.jp/module/{module_id}",target="_blank")
                
    fig.update_layout(title_text=selected_module,xaxis_title="Gene clusters",yaxis_title="Genomes")
    return fig,link




# Callback 2: Visualize Selected Hit
@app.callback(
    Output("hit-visualization-area", "children"),
    Output("hit-metrics-area", "children"),
    Input("hit-selector", "value"),
    Input("hit-viz-type", "value"),
    State("store-alignment-hits", "data"),
    State("store-alignment-path", "data"),
    prevent_initial_call=True
)
def display_selected_hit(hit_id, viz_type, hits_data, output_dir):
    if not hit_id or not hits_data or not output_dir:
        return html.Div("No hit selected."), ""
    
    # Find hit data
    selected_hit = next((h for h in hits_data if h['id'] == hit_id), None)
    if not selected_hit:
        return html.Div("Hit not found."), ""
    
    # Metrics panel — content depends on alignment method
    method = selected_hit.get('method', 'bandage')

    if method == 'vg_giraffe':
        metrics_div = html.Div([
            html.H6([
                f"Hit: {selected_hit.get('query', hit_id)}",
                dbc.Badge("vg giraffe", color="primary", className="ms-2")
            ]),
            dbc.Row([
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Query length", className="card-subtitle"),
                    html.H4(selected_hit.get('query_length', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=2),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Aligned region", className="card-subtitle"),
                    html.H4(f"{selected_hit.get('query_start', '?')} – {selected_hit.get('query_end', '?')}", className="card-title")
                ])], color="light", outline=True), width=3),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Strand", className="card-subtitle"),
                    html.H4(selected_hit.get('strand', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=1),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Residue matches", className="card-subtitle"),
                    html.H4(selected_hit.get('residue_matches', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=2),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Mapping quality", className="card-subtitle"),
                    html.H4(selected_hit.get('mapping_quality', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=2),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Align score / Div", className="card-subtitle"),
                    html.H4(f"{selected_hit.get('alignment_score', 'N/A')} / {selected_hit.get('divergence', 'N/A')}", className="card-title")
                ])], color="light", outline=True), width=2),
            ], className="mb-2"),
            html.Label("Path (GAF):"),
            dcc.Textarea(
                value=selected_hit.get('path_string', ''),
                style={'width': '100%', 'height': 60},
                readOnly=True,
            ),
        ])
    else:  # bandage
        metrics_div = html.Div([
            html.H6([
                f"Hit: {selected_hit.get('query', hit_id)}",
                dbc.Badge("Bandage", color="success", className="ms-2")
            ]),
            dbc.Row([
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Identity", className="card-subtitle"),
                    html.H4(selected_hit.get('identity', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=3),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Query Cov", className="card-subtitle"),
                    html.H4(selected_hit.get('coverage_query', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=3),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("E-value", className="card-subtitle"),
                    html.H4(selected_hit.get('e_value_product', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=3),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H6("Length discrepancy", className="card-subtitle"),
                    html.H4(selected_hit.get('length_discrepancy', 'N/A'), className="card-title")
                ])], color="light", outline=True), width=3),
            ], className="mb-2"),
            html.Label("Hit Sequence:"),
            dcc.Textarea(
                value=selected_hit.get('sequence', ''),
                style={'width': '100%', 'height': 100},
                readOnly=True,
                title="Copy this sequence"
            ),
        ])

    image_filename = ""
    mime_type = ""
    
    if viz_type == 'odgi':
        image_filename = selected_hit.get('odgi_image')
        mime_type = "data:image/png;base64"
    elif viz_type == 'bandage':
        image_filename = selected_hit.get('bandage_image')
        mime_type = "data:image/svg+xml;base64"
        
    full_path = os.path.join(output_dir, image_filename)
    
    if os.path.exists(full_path):
        encoded_image = base64.b64encode(open(full_path, 'rb').read()).decode('ascii')
        source_url = f"{mime_type},{encoded_image}"
        
        # Helper to get dims (reuse the function defined in previous step)
        img_w, img_h = get_image_dimensions(full_path)
        
        fig = go.Figure()
        fig.add_layout_image(
            dict(
                source=source_url,
                xref="x", yref="y",
                x=0, y=0,
                sizex=img_w, sizey=img_h,
                sizing="contain",
                layer="below"
            )
        )
        fig.update_xaxes(visible=False, range=[0, img_w])
        fig.update_yaxes(visible=False, range=[img_h, 0], scaleanchor="x")
        fig.update_layout(
            width=1200, height=800,
            margin={"l": 0, "r": 0, "t": 0, "b": 0},
            dragmode="pan",
            plot_bgcolor="white"
        )
        
        return dcc.Graph(
            figure=fig,
            config={'scrollZoom': True, 'displayModeBar': True},
            style={"width": "100%", "height": "80vh"}
        ), metrics_div
    
    return dbc.Alert(f"Image file {image_filename} not found.", color="danger"), metrics_div

@app.callback(
    Output('PCA', 'figure', allow_duplicate=True),
    Input('dimension_pca', 'value'),
    Input('colorizing_pca', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True    
)

def pca(dimension_pca,colorizing_pca,session):

    if os.path.exists(f"{tmp_dir}/{session}.metadata.txt"):
        df_pca_metadata = fix_metadata_years(pd.read_csv(f"{tmp_dir}/{session}.metadata.txt"))
        if colorizing_pca in df_pca_metadata.columns and colorizing_pca != "Assigned_to_pop":
            color_col = colorizing_pca
            if color_col == "Country":
                df_pca_metadata[color_col] = df_pca_metadata[color_col].map(clean_country)
            cmap = category_color_map(df_pca_metadata[color_col])
            cmap["Unknown"] = "#7f7f7f"
            df_pca_metadata[color_col] = df_pca_metadata[color_col].map(lambda v: "Unknown" if is_missing_category(v) else str(v))
        else:
            color_col = 'Assigned_to_pop'
            df_pca_metadata[color_col] = df_pca_metadata[color_col].astype(str)
            cmap = population_color_map(df_pca_metadata[color_col])
        order = {color_col: sorted(df_pca_metadata[color_col].unique(), key=natural_key)}
        if dimension_pca=="3D":
            fig_scatter = px.scatter_3d(df_pca_metadata, x='PC1', y='PC2', z='PC3', color=color_col, hover_name="Individual",
                                        hover_data=["Assigned_to_pop"], color_discrete_map=cmap, category_orders=order)
        else:
            fig_scatter = px.scatter(df_pca_metadata, x='PC1', y='PC2', color=color_col, hover_name="Individual",
                                     hover_data=["Assigned_to_pop"], color_discrete_map=cmap, category_orders=order)
    else:
        fig_scatter = px.scatter(pd.DataFrame({'PC1':[], 'PC2':[], 'PC3':[]}), x='PC1', y='PC2')
        fig_scatter.update_layout(title="No PCA data found.")

    fig_scatter.update_traces(marker=dict(size=8 if dimension_pca == "3D" else 12))
    fig_scatter.update_layout(height=650, margin=dict(l=10, r=10, t=40, b=10))
    return fig_scatter


##########################################################################################
# Search in the gene PAV matrix: keyword / COG / KEGG / genomic region of the reference.
# Pure pandas (no shell call): the user text is never passed to grep/awk.
# Returns the set of matching cluster IDs (int), used either to highlight the clusters
# on the PAV heatmap or to restrict the heatmap to these clusters (filter mode).
##########################################################################################
_PAV_SEARCH_MAX_TERMS = 50
_PAV_SEARCH_MAX_TERM_LEN = 100
_PAV_SEARCH_MAX_REGIONS = 500


def _pav_cluster_ids(series):
    """Cluster IDs as numbers (accepts 12, '12', 'CLUSTER12', 12.0)."""
    return pd.to_numeric(series.astype(str).str.replace('CLUSTER', '', regex=False).str.strip(), errors='coerce')


def _pav_split_terms(text):
    if not isinstance(text, str):
        return []
    terms = [t.strip() for t in re.split(r'[,;\n]+', text)]
    terms = [t[:_PAV_SEARCH_MAX_TERM_LEN] for t in terms if t]
    return terms[:_PAV_SEARCH_MAX_TERMS]


def _pav_concat_text(df, cols):
    """Concatenate several columns into one lower-case string per row (vectorized)."""
    out = None
    for c in cols:
        col = df[c].fillna('').astype(str)
        out = col if out is None else out + ' | ' + col
    if out is None:
        return pd.Series('', index=df.index)
    return out.str.lower()


def _pav_read_csv_safe(path, **kwargs):
    try:
        if os.path.exists(path) and os.path.getsize(path) > 0:
            return pd.read_csv(path, **kwargs)
    except Exception as e:
        logger.warning("PAV search: could not read %s: %s", path, e)
    return None


def _pav_combine_masks(masks, combine):
    """masks: list of (term, set_of_ids). Returns the union (or) / intersection (and)."""
    result = None
    for _, ids in masks:
        if result is None:
            result = set(ids)
        elif combine == 'and':
            result &= ids
        else:
            result |= ids
    return result if result is not None else set()


def _pav_keyword_table(directory, session):
    """One searchable text per cluster: functions, COG, gene IDs of all genomes, reference annotation."""
    pieces = []
    df_cog = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_cog_final.csv", sep='\t')
    if df_cog is not None and 'ClutserID' in df_cog.columns:
        cols = [c for c in ['Product', 'COG term', 'COG', 'COGcat'] if c in df_cog.columns]
        if cols:
            pieces.append(pd.DataFrame({'id': _pav_cluster_ids(df_cog['ClutserID']), 'text': _pav_concat_text(df_cog, cols)}))
    # gene IDs / names of every genome (cells of the orthologs matrix)
    df_matrix = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".df_matrix.csv", index_col=0)
    if df_matrix is not None and 'ClutserID' in df_matrix.columns:
        cols = [c for c in df_matrix.columns if c != 'ClutserID']
        pieces.append(pd.DataFrame({'id': _pav_cluster_ids(df_matrix['ClutserID']), 'text': _pav_concat_text(df_matrix, cols)}))
    # annotation of the reference genome (.ptt: Product, Gene, Synonym, PID...)
    df_pos = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")
    if df_pos is not None and 'name' in df_pos.columns:
        cols = [c for c in ['Product', 'Gene', 'Synonym', 'PID', 'Code', 'COG'] if c in df_pos.columns]
        if cols:
            pieces.append(pd.DataFrame({'id': _pav_cluster_ids(df_pos['name']), 'text': _pav_concat_text(df_pos, cols)}))
    if not pieces:
        return None
    table = pd.concat(pieces, ignore_index=True).dropna(subset=['id'])
    return table


def _pav_search_keyword(directory, session, terms, combine, messages):
    table = _pav_keyword_table(directory, session)
    if table is None or table.empty:
        messages.append("No annotation table available for keyword search.")
        return set()
    masks = []
    for term in terms:
        ids = set(table.loc[table['text'].str.contains(term.lower(), regex=False), 'id'].astype(int))
        masks.append((term, ids))
        if not ids:
            messages.append(f"'{term}': no match.")
    return _pav_combine_masks(masks, combine)


def _pav_search_cog(directory, session, terms, combine, messages):
    pieces = []
    # all COGs of each cluster (cog_of_clusters.2.txt), not only the first one kept in the merged table
    df_all = _pav_read_csv_safe(directory + "/cog_of_clusters.2.txt", sep='\t', header=None, dtype=str)
    if df_all is not None and df_all.shape[1] >= 3:
        df_all = df_all.iloc[:, :3]
        df_all.columns = ['ClutserID', 'COG', 'COGcat']
        pieces.append(df_all)
    df_cog = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_cog_final.csv", sep='\t', dtype=str)
    if df_cog is not None and 'ClutserID' in df_cog.columns:
        pieces.append(df_cog[[c for c in ['ClutserID', 'COG', 'COGcat', 'COG term'] if c in df_cog.columns]])
    if not pieces:
        messages.append("No COG annotation for this project.")
        return set()
    table = pd.concat(pieces, ignore_index=True)
    for c in ['COG', 'COGcat', 'COG term']:
        if c not in table.columns:
            table[c] = ''
        table[c] = table[c].fillna('').astype(str)
    table['id'] = _pav_cluster_ids(table['ClutserID'])
    table = table.dropna(subset=['id'])
    if (table['COG'].str.strip() == '').all() and (table['COGcat'].str.strip() == '').all():
        messages.append("No COG annotation for this project.")
        return set()
    masks = []
    for term in terms:
        t = term.strip()
        if re.fullmatch(r'(?i)COG\d+', t):                       # COG identifier
            m = table['COG'].str.upper().str.contains(t.upper(), regex=False)
        elif re.fullmatch(r'[A-Za-z]', t):                       # functional category letter
            m = table['COGcat'].str.upper().str.contains(t.upper(), regex=False)
        else:                                                    # free text in the COG description
            m = table['COG term'].str.lower().str.contains(t.lower(), regex=False) | \
                table['COG'].str.lower().str.contains(t.lower(), regex=False)
        ids = set(table.loc[m, 'id'].astype(int))
        masks.append((t, ids))
        if not ids:
            messages.append(f"'{t}': no COG match.")
    return _pav_combine_masks(masks, combine)


def _pav_search_kegg(directory, session, terms, combine, messages):
    data_kegg = _pav_read_csv_safe(directory + '/kegg_of_clusters.txt', sep='\t', header=None,
                                   names=["module", "module_name", "KO", "cluster"], dtype=str)
    if data_kegg is None:
        messages.append("No KEGG annotation for this project (kegg_of_clusters.txt missing or empty).")
        return set()
    data_kegg = data_kegg.fillna('')
    data_kegg['id'] = _pav_cluster_ids(data_kegg['cluster'].replace('', np.nan))
    data_kegg = data_kegg.dropna(subset=['id'])
    masks = []
    for term in terms:
        t = term.strip()
        tl = t.lower()
        if re.fullmatch(r'(?i)(ko:)?K\d{5}', t):                 # KEGG orthology
            m = data_kegg['KO'].str.lower().str.contains(tl.replace('ko:', ''), regex=False)
        elif re.fullmatch(r'(?i)(M\d{5}|map\d{5}|ko\d{5})', t):  # module / pathway identifier
            tl2 = 'map' + tl[2:] if tl.startswith('ko') else tl
            m = data_kegg['module'].str.lower() == tl2
        else:                                                    # module / pathway name
            m = data_kegg['module_name'].str.lower().str.contains(tl, regex=False)
        ids = set(data_kegg.loc[m, 'id'].astype(int))
        masks.append((t, ids))
        if not ids:
            messages.append(f"'{t}': no KEGG match.")
    return _pav_combine_masks(masks, combine)


def _pav_norm_chrom(name):
    """'chr01', 'Chr1', 'chromosome_1', '1' -> '1' (tolerates the different naming conventions)."""
    n = str(name).strip().lower()
    n = re.sub(r'^(chromosome|chrom|chr)[_\-\s]*', '', n)
    n = n.lstrip('0') or n
    return n


def _parse_pav_regions(text):
    """Parse regions: 'chr1:100-200', BED lines 'chr1<TAB>100<TAB>200', '100-200' (any chromosome), 'chr1'.
    Returns (list of (chrom_or_None, start, end), list of rejected lines)."""
    regions, rejected = [], []
    if not isinstance(text, str):
        return regions, rejected
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(('#', 'track', 'browser')):
            continue
        clean = line.replace(',', '')
        m = re.fullmatch(r'(\S+?)\s*:\s*(\d+)\s*[-.]+\s*(\d+)', clean)                # chr:start-end
        if not m:
            m = re.fullmatch(r'(\S+)\s+(\d+)\s+(\d+)(\s+.*)?', clean)                 # BED
        if m:
            chrom, a, b = m.group(1), int(m.group(2)), int(m.group(3))
        else:
            m = re.fullmatch(r'(\d+)\s*(?:-+|\.\.|\s)\s*(\d+)', clean)                # start-end
            if m:
                chrom, a, b = None, int(m.group(1)), int(m.group(2))
            elif re.fullmatch(r'[A-Za-z0-9_.\-|]+', clean) and not clean.isdigit():   # whole chromosome
                chrom, a, b = clean, 0, float('inf')
            else:
                rejected.append(line)
                continue
        if a > b:
            a, b = b, a
        regions.append((chrom, a, b))
        if len(regions) >= _PAV_SEARCH_MAX_REGIONS:
            break
    return regions, rejected


def _pav_search_regions(session, regions_text, messages):
    regions, rejected = _parse_pav_regions(regions_text)
    for r in rejected[:5]:
        messages.append(f"Region not understood: '{r}' (expected chr:start-end or BED).")
    if not regions:
        return set()
    df_pos = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")
    if df_pos is None or 'name' not in df_pos.columns or 'start' not in df_pos.columns:
        messages.append("No gene positions for the reference genome: region search unavailable.")
        return set()
    df_pos = df_pos.copy()
    df_pos['start'] = pd.to_numeric(df_pos['start'], errors='coerce')
    df_pos['end'] = pd.to_numeric(df_pos['end'], errors='coerce') if 'end' in df_pos.columns else df_pos['start']
    df_pos['id'] = _pav_cluster_ids(df_pos['name'])
    df_pos = df_pos.dropna(subset=['start', 'end', 'id'])
    chrom_col = df_pos['block_id'].astype(str) if 'block_id' in df_pos.columns else pd.Series('chr1', index=df_pos.index)
    df_pos['chrom_norm'] = chrom_col.map(_pav_norm_chrom)
    known = sorted(chrom_col.unique().tolist())
    ids = set()
    for chrom, a, b in regions:
        # overlap between gene [start, end] and region [a, b]
        m = (df_pos['start'] <= b) & (df_pos['end'] >= a)
        if chrom is not None:
            mc = df_pos['chrom_norm'] == _pav_norm_chrom(chrom)
            if not mc.any():
                messages.append(f"Chromosome '{chrom}' not found in the reference (available: {', '.join(known[:10])}{'…' if len(known) > 10 else ''}).")
                continue
            m = m & mc
        ids |= set(df_pos.loc[m, 'id'].astype(int))
    return ids


def _pav_search_clusters(directory, session, search_type, terms_text, regions_text, combine='or'):
    """Returns (set of cluster IDs or None if no search requested, list of messages).
    Cached: the session files are written once per session (new uuid at each full update)."""
    ids, messages = _pav_search_clusters_cached(str(directory), str(session), str(search_type), terms_text or '', regions_text or '', str(combine))
    return (set(ids) if ids is not None else None), list(messages)


@lru_cache(maxsize=32)
def _pav_search_clusters_cached(directory, session, search_type, terms_text, regions_text, combine):
    ids, messages = _pav_search_clusters_uncached(directory, session, search_type, terms_text, regions_text, combine)
    return (frozenset(ids) if ids is not None else None), tuple(messages)


def _pav_recluster_subset(df_pav, samples, cluster_names, max_clusters=5000):
    """Hierarchical clustering of the filtered clusters (average linkage, Hamming distance on
    presence/absence) and of the genomes (Manhattan + ward.D, as the workflow), restricted to the subset.
    Returns (df_pav reordered, samples reordered, cluster_names reordered, message)."""
    from scipy.cluster.hierarchy import linkage, leaves_list
    msg = ""
    binary = (df_pav[samples].fillna(0).values > 0).astype(np.uint8)   # rows = clusters, cols = genomes
    row_order = list(range(binary.shape[0]))
    if 2 < binary.shape[0] <= max_clusters:
        row_order = leaves_list(linkage(binary, method='average', metric='hamming')).tolist()
    elif binary.shape[0] > max_clusters:
        msg = f"Clusters not re-clustered (more than {max_clusters}); genomes re-clustered only."
    col_order = list(range(binary.shape[1]))
    if binary.shape[1] > 2:
        # genomes: same method as the workflow (Manhattan + ward.D), ties kept in the matrix order
        from scipy.spatial.distance import pdist
        _merge, _h, _ = r_hclust(pdist(binary.T, metric=GENES_TREE_METRIC), binary.shape[1],
                                 method=GENES_TREE_HCLUST_METHOD)
        col_order = r_merge_leaf_order(r_merge_rotate(_merge, list(range(binary.shape[1]))))
    samples = [samples[i] for i in col_order]
    df_pav = df_pav.iloc[row_order][samples]
    cluster_names = [cluster_names[i] for i in row_order]
    return df_pav, samples, cluster_names, msg


def _pav_search_clusters_uncached(directory, session, search_type, terms_text, regions_text, combine='or'):
    messages = []
    terms = _pav_split_terms(terms_text)
    has_regions = isinstance(regions_text, str) and regions_text.strip() != ''
    if not terms and not has_regions:
        return None, messages
    result = None
    if terms:
        try:
            if search_type == 'cog':
                result = _pav_search_cog(directory, session, terms, combine, messages)
            elif search_type == 'kegg':
                result = _pav_search_kegg(directory, session, terms, combine, messages)
            else:
                result = _pav_search_keyword(directory, session, terms, combine, messages)
        except Exception as e:
            logger.warning("PAV search (%s) failed: %s", search_type, e)
            messages.append("Search failed (see logs).")
            result = set()
    if has_regions:
        try:
            region_ids = _pav_search_regions(session, regions_text, messages)
        except Exception as e:
            logger.warning("PAV region search failed: %s", e)
            messages.append("Region search failed (see logs).")
            region_ids = set()
        # terms AND regions when both are given
        result = region_ids if result is None else (result & region_ids)
    return result, messages


@app.callback(
    Output('cluster_search', 'value'),
    Output('bedfile', 'value'),
    Output('highlight_button', 'n_clicks'),
    Input('pav_search_reset', 'n_clicks'),
    State('highlight_button', 'n_clicks'),
    prevent_initial_call=True
)
def reset_pav_search(n_reset, n_search):
    if not n_reset:
        raise PreventUpdate
    # clearing the fields and bumping the Search button redraws the full heatmap
    return '', '', (n_search or 0) + 1


def _pav_table_title(current, default, n, filtered):
    """'Core-genes' / 'Clusters respecting PAV pattern: 12 clusters (filtered…)' -> same label, new count."""
    base = current if isinstance(current, str) and current.strip() else default
    base = re.sub(r'\s*:\s*\d+\s+clusters.*$', '', base).strip() or default
    return f"{base}: {n} clusters" + (" (filtered by the search)" if filtered else "")


@app.callback(
    Output('table_pangenes', 'rowData', allow_duplicate=True),
    Output('table_coregenes', 'rowData', allow_duplicate=True),
    Output('table_accessory', 'rowData', allow_duplicate=True),
    Output('nb_of_clusters', 'children', allow_duplicate=True),
    Output('nb_of_selected_clusters', 'children', allow_duplicate=True),
    Output('nb_of_selected_clusters2', 'children', allow_duplicate=True),
    Output('my-dashbio-default-circos', 'tracks', allow_duplicate=True),
    Output('pav_tables_filtered', 'data'),
    Input('highlight_button', 'n_clicks'),
    Input('pav_search_mode', 'value'),
    Input('current_session', 'value'),
    State('projets', 'value'),
    State('cluster_search', 'value'),
    State('bedfile', 'value'),
    State('pav_search_type', 'value'),
    State('pav_search_combine', 'value'),
    State('pav_tables_filtered', 'data'),
    State('nb_of_clusters', 'children'),
    State('nb_of_selected_clusters', 'children'),
    State('nb_of_selected_clusters2', 'children'),
    State('my-dashbio-default-circos', 'id'),
    prevent_initial_call=True
)
def apply_pav_search_to_tables_and_circos(n_search, search_mode, session, proj_title, cluster_search, bedfile, search_type, search_combine,
                                          was_filtered, title1, title2, title3, current_tracks):
    current_tracks = _genes_circos_tracks_from_server(session)
    """Filter mode: the gene tables (all / core or pattern / singletons or opposite pattern) and the
    Circos tracks are restricted to the clusters found by the search. Highlight mode or empty search:
    the full content is restored (only if it had been filtered, to avoid useless reloads)."""
    if not proj_title or not session:
        raise PreventUpdate
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    directory = row[0] if row else conf["session_dir"] + "/" + proj_title

    search_ids = None
    if search_mode == 'filter':
        search_ids, _ = _pav_search_clusters(directory, session, search_type, cluster_search, bedfile, search_combine)
    filtered = search_ids is not None

    if not filtered:
        # a new session (full update) already shows unfiltered tables
        if ctx.triggered_id == 'current_session' or not was_filtered:
            return [no_update] * 7 + [False]

    def keep(df, col='ClutserID'):
        if not filtered or df is None or len(df) == 0 or col not in df.columns:
            return df
        return df[_pav_cluster_ids(df[col]).isin(search_ids).values]

    df_all = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_cog_final.csv", sep='\t')
    df_sel = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".selected_clusters.csv", index_col=0)
    df_opp = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv", index_col=0)
    if df_all is None:
        raise PreventUpdate
    # tables 2 and 3 show the content of selected_clusters*.csv (core-genes / singletons by default,
    # or the clusters of the PAV pattern / upset bar clicked)
    if df_sel is None or 'ClutserID' not in df_sel.columns:
        df_sel = df_all[df_all['type'] == "Core-gene"] if 'type' in df_all.columns else df_all.iloc[0:0]
    if df_opp is None or 'ClutserID' not in df_opp.columns:
        df_opp = df_all[df_all['type'] == "Strain-specific"] if 'type' in df_all.columns else df_all.iloc[0:0]
    df_all, df_sel, df_opp = keep(df_all), keep(df_sel), keep(df_opp)

    out_tables = [gene_table_records(df_all), gene_table_records(df_sel), gene_table_records(df_opp)]
    out_titles = [
        _pav_table_title(title1, "All pangenes", len(df_all), filtered),
        _pav_table_title(title2, "Core-genes", len(df_sel), filtered),
        _pav_table_title(title3, "Singletons / specific genes", len(df_opp), filtered),
    ]

    # Circos: genes (+ / - strands) and the two highlighted sets of the reference genome
    tracks = no_update
    df_pos = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv", index_col=0)
    if current_tracks and len(current_tracks) >= 4 and df_pos is not None and 'name' in df_pos.columns:
        cols = [c for c in ['name', 'block_id', 'start', 'end', 'color', 'Strand'] if c in df_pos.columns]
        df_pos = keep(df_pos, 'name')[cols]
        pos_ids = _pav_cluster_ids(df_pos['name'])
        tracks = current_tracks
        if 'Strand' in df_pos.columns:
            tracks[0].update(data=df_pos[df_pos['Strand'] == '+'].to_dict('records'), type="HIGHLIGHT", config=highlight_config1)
            tracks[1].update(data=df_pos[df_pos['Strand'] == '-'].to_dict('records'), type="HIGHLIGHT", config=highlight_config2)
        tracks[2].update(data=df_pos[pos_ids.isin(set(_pav_cluster_ids(df_sel['ClutserID']).dropna())).values].to_dict('records'), type="HIGHLIGHT", config=highlight_config3)
        tracks[3].update(data=df_pos[pos_ids.isin(set(_pav_cluster_ids(df_opp['ClutserID']).dropna())).values].to_dict('records'), type="HIGHLIGHT", config=highlight_config4)

    if tracks is not no_update:
        tracks = _genes_circos_display(session, None, tracks)[1]
    return out_tables + out_titles + [tracks, filtered]


@app.callback(
    Output('PAV_graph', 'figure', allow_duplicate=True),
    Output('pav_search_status', 'children'),
    State('projets', 'value'),
    State('current_session', 'value'),
    Input('ordering', 'value'),
    #Input('sample_ordering', 'value'),
    State('metadata_table','selectedRows'),
    State('reference','value'),
    Input('colorizing_labels', 'value'),
    State('cluster_search', 'value'),
    State('bedfile', 'value'),
    Input('colorizing', 'value'),
    Input('highlight_button', 'n_clicks'),
    State('pav_search_type', 'value'),
    Input('pav_search_mode', 'value'),
    State('pav_search_combine', 'value'),
    Input('genes_circos_chromosome', 'value'),
    prevent_initial_call=True    
)
def heatmap_PAV_callback(proj_title,session,ordering,metadata_table,reference,colorizing_labels,cluster_search,bedfile,colorizing,highlight_button,search_type,search_mode,search_combine,genes_chromosome=None):
    if not proj_title or not session:
        raise PreventUpdate
    if ctx.triggered_id == 'genes_circos_chromosome':
        # the dropdown is also (re)filled after each "Display graphes": nothing to redraw if the heatmap
        # already shows this chromosome
        try:
            with open(tmp_dir + "/" + str(session) + ".pav_heatmap.chromosome") as fh:
                if fh.read().strip() == str(genes_chromosome or "all"):
                    raise PreventUpdate
        except OSError:
            pass
    no_search = not (cluster_search or '').strip() and not (bedfile or '').strip()
    # switching Highlight/Filter without any search: nothing to redraw
    if ctx.triggered_id == 'pav_search_mode' and no_search:
        raise PreventUpdate
    return heatmap_PAV(proj_title,session,ordering,metadata_table,reference,colorizing_labels,cluster_search,bedfile,colorizing,highlight_button,
                       search_type=search_type, search_mode=search_mode, search_combine=search_combine, return_status=True,
                       chromosome=genes_chromosome or "all")


# Gene PAV heatmap: above PAV_HEATMAP_BLOCKS_MIN_CLUSTERS gene clusters (e.g. 70,000 OrthoFinder clusters
# x 10 genomes), adjacent clusters sharing exactly the same presence/absence pattern are drawn as one
# block (width = number of clusters): exact picture, much lighter figure. If there are still more than
# PAV_HEATMAP_MAX_COLUMNS blocks, adjacent columns are grouped (approximation, _pav_bin_columns).
PAV_HEATMAP_BLOCKS_MIN_CLUSTERS = 50000
PAV_HEATMAP_MAX_COLUMNS = 10000


def _pav_pattern_blocks(z):
    """Starts of the runs of adjacent identical columns of z (list of rows, one per genome).
    Returns (z of the blocks: one column per run, list of the start index of each run)."""
    arr = np.nan_to_num(np.asarray(z, dtype=float), nan=0.0)
    n = arr.shape[1] if arr.ndim == 2 else 0
    if n == 0:
        return z, []
    changed = np.any(arr[:, 1:] != arr[:, :-1], axis=0)
    starts = np.concatenate([[0], np.nonzero(changed)[0] + 1])
    return arr[:, starts].tolist(), starts.tolist()


def _pav_bin_columns(z, cluster_names, max_columns=PAV_HEATMAP_MAX_COLUMNS, continuous=False, keep_value=None):
    """Groups adjacent columns of the PAV heatmap when there are more than max_columns clusters.

    z: list of rows (one per genome), cluster_names: one name per column.
    Returns (z_binned, names_binned, bin_starts, bin_size); bin_size == 1 means unchanged.
    - continuous=True ("Level of presence", "Gene copy number"): mean of the group.
    - otherwise (presence / categorical codes): the genome is "present" in the group if it has a gene in
      at least half of the clusters of the group, and then keeps the highest code of the group
      (e.g. red highlight > teal presence); keep_value (search highlight = 1) is kept as soon as
      one cluster of the group has it, so that a matching cluster never disappears.
    The name of a group is the name of its first cluster (a click on the column opens this cluster)."""
    n = len(cluster_names)
    if n <= max_columns or not z:
        return z, cluster_names, list(range(n)), 1
    bin_size = int(np.ceil(n / max_columns))
    arr = np.asarray(z, dtype=float)
    arr = np.nan_to_num(arr, nan=0.0)
    starts = np.arange(0, n, bin_size)
    if continuous:
        sums = np.add.reduceat(arr, starts, axis=1)
        counts = np.diff(np.append(starts, n))
        binned = sums / counts
    else:
        present = np.add.reduceat((arr > 0).astype(float), starts, axis=1)
        counts = np.diff(np.append(starts, n))
        maxi = np.maximum.reduceat(arr, starts, axis=1)
        binned = np.where(present >= counts / 2.0, maxi, 0.0)
        if keep_value is not None:
            has_keep = np.maximum.reduceat((arr == keep_value).astype(float), starts, axis=1) > 0
            binned = np.where(has_keep, keep_value, binned)
    names = [cluster_names[i] for i in starts]
    return binned.tolist(), names, starts.tolist(), bin_size



def _default_gene_selection_file(session):
    return tmp_dir + "/" + str(session) + ".selected_clusters.default"


def _set_default_gene_selection(session, is_default):
    """Marks the selection of genes (selected_clusters*.csv) as the default one (core-genes / singletons,
    not colored in the PAV heatmap) or as a PAV pattern chosen by the user (colored red / purple)."""
    f = _default_gene_selection_file(session)
    try:
        if is_default:
            open(f, "w").close()
        elif os.path.exists(f):
            os.remove(f)
    except Exception as e:
        logger.warning("Could not update %s: %s", f, e)


def heatmap_PAV(proj_title,session,ordering,metadata_table,reference,colorizing_labels,cluster_search,bedfile,colorizing,highlight_button,
                search_type='keyword', search_mode='highlight', search_combine='or', search_recluster=True, return_status=False,
                chromosome=None):
    """Builds the gene PAV heatmap. Also called directly (not as a callback) by apply_selection_in_PAV and
    trigger_heavy_update. With return_status=True, returns (figure, status text of the search)."""
    if not proj_title:
        return ("No project.", "") if return_status else "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + proj_title
    else:
        path = row[0]
    directory = path



    df_selected = pd.read_csv(tmp_dir + "/" + str(session) + ".selected_clusters.csv")
    df_selected_opposite = pd.read_csv(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv")
    list_clusters1 = df_selected["ClutserID"].tolist()
    list_clusters2 = df_selected_opposite["ClutserID"].tolist()
    # default selection (core-genes / singletons): all present genes in green, unless the colouring
    # "Core-genes and singletons" is chosen; a PAV pattern chosen by the user stays red / purple
    pattern_selected = (len(list_clusters1) > 0
                        and not os.path.exists(_default_gene_selection_file(session)))


    if not isinstance(cluster_search, str):
        cluster_search = ""
    if not isinstance(bedfile, str):
        bedfile = ""
    if search_mode not in ('highlight', 'filter'):
        search_mode = 'highlight'

    list_sp2 = []
    if metadata_table:
        wjdata = json.loads(json.dumps(metadata_table, indent=2))
        for strain in wjdata:
            strain_name = strain['Strain name']
            list_sp2.append(strain_name)

    dprint("Heatmap PAV function")
    cluster_names=[]
    scoary_output_file = tmp_dir + "/" + str(session) + ".scoary_results.txt"
    df_metadata3 = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))

    df_clustering = None
    if os.path.exists(tmp_dir+ "/"+str(session)+".clusters.tsv"):
        df_clustering = pd.read_csv(tmp_dir+ "/"+str(session)+".clusters.tsv",sep='\t')
    merged_with_positions2 = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")
    transposed_df = pd.DataFrame()
    df2 = pd.read_csv(tmp_dir + "/" + str(session) + ".df2.csv")

    cluster_names = df2["ClutserID"].astype(str).tolist()

    ##############################################
    # search: keyword / COG / KEGG / region
    ##############################################
    search_ids, search_messages = _pav_search_clusters(directory, session, search_type, cluster_search, bedfile, search_combine)
    search_active = search_ids is not None
    search_highlight = search_active and search_mode == 'highlight'
    search_filter = search_active and search_mode == 'filter'
    if search_active:
        n_in_matrix = int(_pav_cluster_ids(df2["ClutserID"]).isin(search_ids).sum())
        search_status = f"🔎 {n_in_matrix} gene cluster(s) match the search"
        search_status += " — highlighted in red." if search_mode == 'highlight' else " — heatmap restricted to these clusters."
        if search_highlight and colorizing not in (None, 'Default presence/absence'):
            search_status += " (Highlight is only visible with the 'Default presence/absence' colouring; use Filter or change the colouring.)"
        if search_messages:
            search_status += "  ⚠ " + " ".join(search_messages)
    else:
        search_status = ""

    search_res2 = []
    ticktext = ['Absence']
    tickval = ['0']
    colorscale = []
    zmax = 1

    dprint(cluster_search)
    if colorizing in ("Reference genome", "Core-genes", "Strain-specific genes", "Core-genes and singletons") or search_highlight or pattern_selected:
       colorscale = [[0, 'whitesmoke'], [0.67, 'teal'], [1, 'red']]
    else:
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [1, 'teal']]
        ticktext.append("Presence")
        tickval.append(1)
    
    if colorizing == "Level of presence":
        colorscale = [[0.0, '#ffffff'], [0.5, '#3b82f6'], [1.0, '#ef4444']]
        
        for sample in list_sp2:
            proportion = df2["sum"] / len(list_sp2)
            df2[sample] = np.where( (df2[sample] == 1),proportion,df2[sample])

    elif colorizing == "Gene copy number":
            

            copy_number,zmax = orthogroups_to_copy_number(
                    directory+"/1.Orthologs_Cluster.txt",
                    directory+"/gene_copy_number.tsv"
                )
            df2 = pd.read_csv(directory + "/gene_copy_number.tsv", sep="\t")
            presence_color = 1/zmax
            colorscale = [[0.0, '#ffffff'], [presence_color, '#3b82f6'], [1.0, '#ef4444']]

            


    elif colorizing == "Organism" or colorizing == "Continent" or colorizing == "Country" or colorizing == "Cluster assigned to sample":
        colorscale = []
        if colorizing == "Cluster assigned to sample":
            if df_clustering is None:
                df_clustering = pd.DataFrame({'strain': list_sp2, 'HierarchicalClustering': [1] * len(list_sp2)})
            df_metadata4 = df_clustering[df_clustering['strain'].isin(list_sp2)]
            list_organisms = df_metadata4["HierarchicalClustering"].unique().tolist()
            list_organisms = sorted(list_organisms, key=int)
            ordered_list_organisms = df_metadata4["HierarchicalClustering"].tolist()
            ordered_list_strains = df_metadata4["strain"].tolist()
        else:
            df_metadata4 = df_metadata3[df_metadata3['Strain name'].isin(list_sp2)]
            list_organisms = df_metadata4[colorizing].unique().tolist()
            ordered_list_organisms = df_metadata4[colorizing].tolist()
            ordered_list_strains = df_metadata4["Strain name"].tolist()
            
        nb_organisms = len(list_organisms)
        step = 1 / (nb_organisms+1)
        colorscale.append([0.0, "whitesmoke"])
        colorscale.append([step, "whitesmoke"])
        count = 0
        color_level = 0
        association = {}
        s = 0
        for organism in list_organisms:
            count+=0.1
            ticktext.append(organism)
            tickval.append(count)
            s+=step
            color = colors[color_level]
            colorscale.append([s, color])
            colorscale.append([s+step, color])
            color_level += 1
            association[organism] = count
        zmax = count

        
        
        count = 0
        for sample in ordered_list_strains:
            organism = ordered_list_organisms[count]
            count+=1
            val = association[organism]
            df2[sample] = np.where( (df2[sample] == 1),val,df2[sample])
            
            
            
    elif colorizing == "Reference genome":
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'red'], [1, 'red']]
        ticktext.append("Presence")
        tickval.append(0.67)
        #ticktext.append("Highlight")
        #tickval.append(0.75)
        for sample in list_sp2:
            proportion = df2["sum"] / len(list_sp2)
            if sample == reference:
                df2[sample] = np.where( (df2[sample] == 1),1,df2[sample])
            else:
                df2[sample] = np.where( (df2[sample] == 1),0.67,df2[sample])
    elif colorizing == "Core-genes and singletons":
        # core-genes in red, singletons (genes of a single genome) in purple, other present genes in green
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'purple'], [0.8, 'purple'], [0.8, 'red'], [1, 'red']]
        ticktext.append("Presence")
        tickval.append(0.67)
        is_core = df2["sum"] == len(list_sp2)
        is_singleton = df2["sum"] == 1
        for sample in list_sp2:
            present = df2[sample] == 1
            df2[sample] = np.where(present & is_singleton, 0.76,
                                   np.where(present & ~is_core, 0.67, df2[sample]))
    elif colorizing == "Core-genes":
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'red'], [1, 'red']]
        ticktext.append("Presence")
        tickval.append(0.67)
        for sample in list_sp2:
            proportion = df2["sum"] / len(list_sp2)
            df2[sample] = np.where( (df2[sample] == 1) & (proportion != 1),0.67,df2[sample])
    elif colorizing == "Strain-specific genes":
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'red'], [1, 'red']]
        ticktext.append("Presence")
        tickval.append(0.67)
        for sample in list_sp2:
            proportion = df2["sum"] / len(list_sp2)
            df2[sample] = np.where( (df2[sample] == 1) & (df2["sum"] > 1),0.67,df2[sample])
            
    ##############################################
    # get clusters specific to a subset of samples
    ##############################################
    elif pattern_selected and not search_highlight:

        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'purple'], [0.8, 'purple'], [0.8, 'red'], [1, 'red']]

        ticktext.append("Presence")
        tickval.append(0.67)
        list_of_clusters = list_clusters1
        list_of_clusters2 = list_clusters2
        list_of_clusters.extend(list_of_clusters2)


        
        # #specific_to = specific_to_opposite

        
        # # 1) get clusters for which gene is present for these samples
        # if "ClutserID" not in specific_to:
        #     specific_to.append("ClutserID")
        # df_specific_to = df[specific_to]
        # df_specific_to['sum'] = df_specific_to.drop('ClutserID', axis=1).sum(axis=1)
        # # get only if at least one gene is present
        # df_specific_to = df_specific_to[df_specific_to["sum"] == len(specific_to)-1]
        # # remove CLUSTER tag (TODO: to be removed)

        # #df_specific_to['ClutserID'] = df_specific_to['ClutserID'].str.replace('CLUSTER000','')
        # #df_specific_to['ClutserID'] = df_specific_to['ClutserID'].str.replace('CLUSTER00','')
        # #df_specific_to['ClutserID'] = df_specific_to['ClutserID'].str.replace('CLUSTER0','')
        # #df_specific_to['ClutserID'] = df_specific_to['ClutserID'].str.replace('CLUSTER','')
        # df_specific_to.to_csv("df_specific_to.csv")
        # list1 = df_specific_to['ClutserID'].tolist()
        # #list1bis = [eval(i) for i in list1]
        
        
        # # 2) get clusters for which the number of presence correspond to the number of selected samples
        # same_number_df = merged_with_cog[merged_with_cog["sum"] == len(specific_to)-1]
        # same_number_df.to_csv("df_specific_to2.csv")
        # list2 = same_number_df['ClutserID'].tolist()
        
        # # 3) get overlapping clusters between the two dataframes
        # intersected_list = [value for value in list1 if value in list2]

        
        
        # df_search = pd.DataFrame(intersected_list, columns=['ClutserID'])
        # search_res2 = df_search.to_dict('records')
        # #df_specific_final2.to_csv("df_specific_to.csv")
        
        # list_of_clusters = intersected_list

        # df_search = pd.DataFrame(list_of_clusters, columns=['ClutserID'])

        # search_res2 = df_search.to_dict('records')


        # print("size of list of clusters")
        # print(str(len(list_of_clusters)))
        # if len(list_of_clusters) > 0:
        #     list_strains,combination,combination_opposite = get_combination(list_of_clusters[0],proj_title,list_sp2)
        #     df_opposite = get_clusters_respecting_combination(session,combination_opposite)     
        #     list_of_clusters2 = df_opposite["ClutserID"].tolist()
        #     print("size of opposite")
        #     print(str(len(list_of_clusters2)))
        #     list_of_clusters.extend(list_of_clusters2)
        #     #for sample in list_sp2:
        #     #    df2[sample] =  np.where( (df2[sample] == 1) & (df2["ClutserID"].isin(list_of_clusters2)==False),0.67,df2[sample])

        
        for sample in list_sp2:
            df2[sample] =  np.where( (df2[sample] == 1) & (df2["ClutserID"].isin(list_of_clusters)==False),0.67,df2[sample])
        for sample in list_sp2:
            df2[sample] =  np.where( (df2[sample] == 1) & (df2["ClutserID"].isin(list_of_clusters2)==True),0.76,df2[sample])

            

    elif search_highlight:
        # matching clusters stay red (1), the other present genes become teal (0.67)
        colorscale = [[0, 'whitesmoke'],[0.5, 'whitesmoke'], [0.5, 'teal'], [0.75, 'teal'], [0.75, 'red'], [1, 'red']]
        ticktext.append("Presence")
        tickval.append(0.67)
        is_match = _pav_cluster_ids(df2["ClutserID"]).isin(search_ids)
        for sample in list_sp2:
            df2[sample] = np.where((df2[sample] == 1) & (~is_match), 0.67, df2[sample])
        search_res2 = pd.DataFrame(sorted(search_ids), columns=['ClutserID']).to_dict('records')

    ##############################################
    # chromosome of the reference: only the clusters with a gene of the reference on this chromosome
    ##############################################
    if chromosome is None:
        chromosome = _load_genes_circos_state(session).get("chromosome", "all")
    chromosome_filter = chromosome not in (None, "", "all")
    try:
        with open(tmp_dir + "/" + str(session) + ".pav_heatmap.chromosome", "w") as fh:
            fh.write(str(chromosome or "all"))
    except Exception:
        pass
    if chromosome_filter:
        df_pos_chrom = merged_with_positions2[merged_with_positions2["block_id"].astype(str) == str(chromosome)]
        ids_on_chrom = set(_pav_cluster_ids(df_pos_chrom["name"]).dropna().tolist())
        df2 = df2[_pav_cluster_ids(df2["ClutserID"]).isin(ids_on_chrom).values].copy()
        cluster_names = df2["ClutserID"].astype(str).tolist()
        if len(df2) == 0:
            fig = go.Figure()
            fig.update_layout(title_text=f'Presence/Absence Variation (PAV) matrix of genes — no gene cluster on chromosome {chromosome} of the reference',
                              xaxis={'visible': False}, yaxis={'visible': False})
            return (fig, search_status) if return_status else fig

    ##############################################
    # filter mode: keep only the matching clusters
    ##############################################
    if search_filter:
        df2 = df2[_pav_cluster_ids(df2["ClutserID"]).isin(search_ids).values].copy()
        cluster_names = df2["ClutserID"].astype(str).tolist()
        if len(df2) == 0:
            fig = go.Figure()
            fig.update_layout(title_text='Presence/Absence Variation (PAV) matrix of genes — no gene cluster matches the search',
                              xaxis={'visible': False}, yaxis={'visible': False})
            return (fig, search_status) if return_status else fig


    #if sample_ordering == "Hierarchical clustering":
    order_samples = pd.read_csv(directory+"/1.Orthologs_Cluster.txt", nrows=0, sep="\t").columns.tolist()
    order_samples.remove("ClutserID")
    list_sp2_sorted = [sample for sample in order_samples if sample in list_sp2]
    list_sp2 = list_sp2_sorted
    # elif sample_ordering == "Population as defined by sNMF":
    #     order_samples = pd.read_csv(tmp_dir+"/" + str(session) + ".metadata.txt", sep=",")
    #     individual_order_by_Pop1 = order_samples.sort_values(by=['Assigned_to_pop'])['Strain name'].tolist()
    #     list_sp2_sorted = [sample for sample in individual_order_by_Pop1 if sample in list_sp2]
    #     list_sp2 = list_sp2_sorted


    
    list_chromosomes = []
    merged_with_positions3 = []
    physical_cluster_ids = None
    if ordering != "Hierarchical clustering" and len(df2) > PAV_HEATMAP_BLOCKS_MIN_CLUSTERS:
        # too many clusters: the matrix is drawn as blocks of identical adjacent patterns, which only
        # makes sense in the hierarchical order (the option is also disabled in the dropdown)
        ordering = "Hierarchical clustering"
        search_status = (search_status + " " if search_status else "") + (
            f"Ordering by physical position is not available above {PAV_HEATMAP_BLOCKS_MIN_CLUSTERS:,} gene clusters "
            f"(here {len(df2):,}): hierarchical clustering used.")
    if ordering == "Hierarchical clustering":
        
        # remove sum and clutserID from the col
        if search_filter and search_recluster and len(df2) > 0:
            # hierarchical clustering computed on the filtered subset only
            try:
                df2, list_sp2, cluster_names, recluster_msg = _pav_recluster_subset(df2, list_sp2, cluster_names)
                search_status += " Re-clustered on the subset." + ((" " + recluster_msg) if recluster_msg else "")
            except Exception as e:
                logger.warning("PAV search: re-clustering of the subset failed: %s", e)
                search_status += " (Re-clustering of the subset failed, original order kept.)"
        df2 = df2[list_sp2]
        transposed_df = df2.transpose() 
        
        
    else:
        # to be modified for ordering clusters along pivot genome
        merged_with_positions2 = merged_with_positions2[['start','name','block_id']]
        merged_with_positions2['start'] = merged_with_positions2['start'].astype(int)
        df2['ClutserID'] = df2['ClutserID'].astype(int)
        merged_with_positions3 = pd.merge(df2, merged_with_positions2, left_on='ClutserID', right_on='name')
        merged_with_positions3 = merged_with_positions3.sort_values(by=['block_id','start'],ascending=True)
        pass  # debug export removed (perf): merged_with_positions3.to_csv("export.tsv")
        merged_with_positions3["col_concat"] = merged_with_positions3["block_id"].astype(str) + ":" + merged_with_positions3["start"].astype(str) + ":" + merged_with_positions3["ClutserID"].astype(str)
        cluster_names = merged_with_positions3["col_concat"].astype(str).tolist()
        # x labels are "block_id:start:ClutserID": the real cluster id is given in customdata (used by a click)
        physical_cluster_ids = merged_with_positions3["ClutserID"].astype(str).tolist()
        list_chromosomes = merged_with_positions3["block_id"].tolist()
        merged_with_positions4 = merged_with_positions3[list_sp2]

        transposed_df = merged_with_positions4.transpose()
    
    y_labels = []
    x_labels = []
    z = []
    for row in transposed_df.itertuples():
        y_labels.append(row[0])
        z.append(list(row[1:]))

    # too many clusters for one column each (e.g. 70,000 OrthoFinder clusters):
    # 1) adjacent clusters with exactly the same pattern -> one block (exact), 2) if still too many, grouping
    nb_clusters_total = len(cluster_names)
    cluster_names_full = cluster_names
    pav_blocks = None          # start index of each block of identical adjacent clusters
    pav_bin_starts, pav_bin_size = None, 1
    if nb_clusters_total > PAV_HEATMAP_BLOCKS_MIN_CLUSTERS:
        z_blocks, block_starts = _pav_pattern_blocks(z)
        if len(block_starts) <= PAV_HEATMAP_MAX_COLUMNS:
            z, pav_blocks = z_blocks, block_starts
            pav_bin_starts = block_starts
            cluster_names = [cluster_names_full[i] for i in block_starts]
            logger.warning("PAV heatmap: %d gene clusters drawn as %d blocks of identical patterns",
                           nb_clusters_total, len(block_starts))
        else:
            z, cluster_names, pav_bin_starts, pav_bin_size = _pav_bin_columns(
                z, cluster_names,
                continuous=colorizing in ("Level of presence", "Gene copy number"),
                keep_value=1 if search_highlight else None)
            logger.warning("PAV heatmap: %d gene clusters (%d different adjacent patterns) grouped by %d (%d columns)",
                           nb_clusters_total, len(block_starts), pav_bin_size, len(cluster_names))


    # colorscale = [
    #     [0.00, "whitesmoke"], [0.25, "whitesmoke"],
    #     [0.25, "yellow"], [0.50, "yellow"],
    #     [0.50, "green"], [0.75, "green"],
    #     [0.75, "red"], [1.00, "red"],
    # ]


    if list_clusters1 is not None and len(list_clusters1) > 0 and os.path.exists(scoary_output_file):

        df_scoary_results = pd.read_csv(scoary_output_file)
        df_scoary_results["log_pval"] = -np.log10(df_scoary_results["Naive_p"])
        merged_with_positions_scoary = pd.merge(df_scoary_results, pd.read_csv(tmp_dir + "/" + str(session) + ".df_matrix.csv"), left_on='Gene', right_on='ClutserID', how='right')
        if ordering != "Hierarchical clustering":
            merged_with_positions_scoary = pd.merge(df_scoary_results, merged_with_positions3, left_on='Gene', right_on='ClutserID', how='right')
        

        pvalues_list = merged_with_positions_scoary['log_pval'].tolist()
        if (search_filter or chromosome_filter) and ordering == "Hierarchical clustering":
            # p-values in the order of the (filtered, possibly re-clustered) heatmap columns
            pval_by_id = dict(zip(_pav_cluster_ids(df_scoary_results['Gene']), df_scoary_results['log_pval']))
            pvalues_list = [pval_by_id.get(i) for i in _pav_cluster_ids(pd.Series(cluster_names_full)).tolist()]
        if pav_bin_starts is not None:
            # blocks / grouped columns: best p-value (max -log10) of each group
            pv = pd.to_numeric(pd.Series(pvalues_list[:nb_clusters_total]), errors='coerce').to_numpy()
            if len(pv) < nb_clusters_total:
                pv = np.append(pv, [np.nan] * (nb_clusters_total - len(pv)))
            pvalues_list = [None if np.all(np.isnan(g)) else float(np.nanmax(g))
                            for g in np.split(pv, pav_bin_starts[1:])]
        


        fig = make_subplots(
            rows=2,
            cols=1,
            shared_xaxes=True,
            row_heights=[0.5, 0.5], 
            vertical_spacing=0.05
        )
        # Heatmap
        fig.add_trace(
            go.Heatmap(
                z=z,
                x=cluster_names,
                y=list_sp2,
                zmin=0,
                zmax=zmax,
                colorscale=colorscale,  # ou autre
                colorbar=dict(
                        tickvals=tickval,
                        ticktext= ticktext,
                        y=0.75,
                        len=0.5
                    ),
                # showscale=False
            ),
            row=1,
            col=1
        )
        # Scatter
        fig.add_trace(
            go.Scatter(
                x=cluster_names,
                y=pvalues_list,
                mode="markers",
                #hover_data=["Gene","log_pval"],
                marker=dict(size=5, color='MediumPurple')
            ),
            row=2,
            col=1
        )
        fig.update_yaxes(title_text="-log10(pvalues)", row=2, col=1)
        fig.update_yaxes(autorange="reversed", row=1, col=1,tickmode="linear")
        fig.update_layout(height=1100)
        fig.update_layout(title_text='Presence/Absence Variation (PAV) matrix of genes across selected genomes. Pan-GWAS results are shown below the PAV matrix.')
    else:
        fig = go.Figure(data=
                              go.Heatmap(
                                    z=z,
                                    x=cluster_names,
                                    y=list_sp2,
                                    zmin=0,
                                    zmax=zmax,
                                    colorscale=colorscale,  # ou autre
                                    colorbar=dict(
                                            tickvals=tickval,
                                            ticktext= ticktext
                                        ),
                                    # showscale=False
                                )
        )
                            
        fig.update_layout(title_text='Presence/Absence Variation (PAV) matrix of genes across selected genomes',xaxis_title="Gene clusters",yaxis_title="Samples")
        fig.update_yaxes(autorange="reversed",tickmode="linear")

        
        # for index, row in df_metadata3.iterrows():
        #     print(f"Index: {index} | Nom: {row['Strain name']} | Score: {row['Organism']}")
        #     fig.add_annotation(
        #                     x=-0.02,
        #                     y=index,
        #                     xref="paper",
        #                     yref="y",
        #                     text=str(row['Strain name']),
        #                     showarrow=False,
        #                     xanchor="right",
        #                     font=dict(color="red", size=11)
        #                 )

        #########################################
        # colorization of sample labels
        #########################################
        if colorizing_labels == "Organism" or colorizing_labels == "Continent" or colorizing_labels == "Country" or colorizing_labels == "Cluster assigned to sample":

            if colorizing_labels == "Cluster assigned to sample":
                if df_clustering is None:
                    df_clustering = pd.DataFrame({'strain': list_sp2, 'HierarchicalClustering': [1] * len(list_sp2)})
                df_metadata4 = df_clustering[df_clustering['strain'].isin(list_sp2)]
                list_organisms = df_metadata4["HierarchicalClustering"].unique().tolist()
                list_organisms = sorted(list_organisms, key=int)
                ordered_list_organisms = df_metadata4["HierarchicalClustering"].tolist()
                ordered_list_strains = df_metadata4["strain"].tolist()
            else:
                df_metadata4 = df_metadata3[df_metadata3['Strain name'].isin(list_sp2)]
                list_organisms = df_metadata4[colorizing_labels].unique().tolist()
                ordered_list_organisms = df_metadata4[colorizing_labels].tolist()
                ordered_list_strains = df_metadata4["Strain name"].tolist()
                
            nb_organisms = len(list_organisms)
            count = 0
            color_level = 0
            association = {}
            for organism in list_organisms:
                color="black"
                if color_level < len(colors):
                    color = colors[color_level]
                
                color_level += 1
                association[organism] = color


            if len(list_organisms) > 1:
                # colored tick labels (HTML in ticktext) instead of annotations: annotations were taken
                # into account by the autorange of the y axis (also after zoom / reset), leaving an empty
                # band without heatmap at the top and bottom
                ticktext = []
                for label in list_sp2:
                    color = "black"
                    if colorizing_labels == "Cluster assigned to sample":
                        cluster = df_clustering.loc[df_clustering['strain'] == label, 'HierarchicalClustering'].values[0]
                        color = colors[(int(cluster) - 1) % len(colors)]
                    else:
                        organism = df_metadata3.loc[df_metadata3['Strain name'] == label, colorizing_labels].values[0]
                        if organism in association:
                            color = association[organism]
                    ticktext.append(f"<span style='color:{color}'>{label}</span>")
                fig.update_yaxes(tickmode="array", tickvals=list_sp2, ticktext=ticktext, tickfont=dict(size=11))


    fig.update_layout(
        xaxis_title="Gene clusters",
        yaxis_title="Samples",
    )
    if colorizing == "Level of presence" or colorizing == "Gene copy number":
        fig.update_traces(showscale=True)
    else:
        fig.update_traces(showscale=False)
    if search_filter:
        fig.update_layout(title_text=f"Presence/Absence Variation (PAV) matrix of genes — filtered on the search ({nb_clusters_total} clusters)")
    if chromosome_filter:
        title = fig.layout.title.text or "Presence/Absence Variation (PAV) matrix of genes"
        fig.update_layout(title_text=f"{title} — chromosome {chromosome} of the reference ({nb_clusters_total:,} clusters)")
    if pav_blocks is not None:
        # x = positions of the clusters (block edges): width of a block = its number of clusters.
        # customdata = first cluster of the block (opened by a click), text = description of the block.
        edges = list(pav_blocks) + [nb_clusters_total]
        sizes = [edges[i + 1] - edges[i] for i in range(len(pav_blocks))]
        first = [str(cluster_names_full[a]) for a in pav_blocks]
        desc = [(f"cluster {first[i]}" if sizes[i] == 1 else
                 f"{sizes[i]:,} clusters with the same pattern ({first[i]} … {cluster_names_full[edges[i + 1] - 1]})")
                for i in range(len(pav_blocks))]
        nrows = len(z)
        fig.update_traces(x=edges, customdata=[first] * nrows, text=[desc] * nrows,
                          hovertemplate="%{y}<br>%{text}<extra></extra>", selector=dict(type="heatmap"))
        if len(fig.data) > 1:   # Pan-GWAS p-values below the heatmap: one point at the centre of each block
            fig.update_traces(x=[(edges[i] + edges[i + 1]) / 2 for i in range(len(pav_blocks))],
                              customdata=first, text=desc, selector=dict(type="scatter"))
        title = fig.layout.title.text or "Presence/Absence Variation (PAV) matrix of genes"
        fig.update_layout(
            title_text=f"{title}<br><sup>{nb_clusters_total:,} gene clusters drawn as {len(pav_blocks):,} blocks of adjacent "
                       f"clusters sharing the same presence/absence pattern (block width = number of clusters).</sup>",
            xaxis=dict(showticklabels=False))
    elif pav_bin_size == 1 and physical_cluster_ids is not None and len(physical_cluster_ids) == len(cluster_names):
        # ordering by physical position: one column per cluster, customdata = real cluster id
        # (the hover keeps showing the "block:start:cluster" label of the x axis)
        fig.update_traces(customdata=[physical_cluster_ids] * len(z), selector=dict(type="heatmap"))
        if len(fig.data) > 1:
            fig.update_traces(customdata=physical_cluster_ids, selector=dict(type="scatter"))
    elif pav_bin_size > 1:
        title = fig.layout.title.text or "Presence/Absence Variation (PAV) matrix of genes"
        fig.update_layout(
            title_text=f"{title}<br><sup>{nb_clusters_total:,} gene clusters: each column groups {pav_bin_size} adjacent clusters "
                       f"(present if found in at least half of them). Use the search (Filter) or a chromosome to see each cluster.</sup>",
            xaxis=dict(showticklabels=False))
    return (fig, search_status) if return_status else fig


@app.callback(
    Output('iframe-snptree', 'src', allow_duplicate=True),
    Input('colorizing_pca', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True    
)

def tree(colorizing_tree,session):
    if not os.path.exists(tmp_dir + "/" + str(session) + ".dataset.tree") or not os.path.exists(tmp_dir + "/" + str(session) + ".metadata.txt"):
        raise PreventUpdate
    
    with open(tmp_dir + "/" + str(session) + ".dataset.tree") as fp:
        snp_based_newick = fp.read()
        
        list_selected = pd.read_csv(tmp_dir + "/" + str(session) + ".selected_genomes.txt", header=None)[0].tolist()
        df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".metadata.txt"))
        dprint(list_selected)
        df_metadata_selected = df_metadata[df_metadata['Strain name'].isin(list_selected)] 
        pass  # debug export removed (perf): df_metadata_selected.to_csv("metadata_selected.csv",sep=',')
        generate_tree_html(snp_based_newick, df_metadata_selected, colorizing_tree, "assets/snp_based_tree."+str(session)+"." + colorizing_tree+".html")

    return "assets/snp_based_tree."+str(session)+"." + colorizing_tree+".html?t=" + str(int(time_module.time() * 1000))


@app.callback(
    Output('iframe-content', 'src', allow_duplicate=True),
    Input('colorizing_tree1', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True    
)

def tree1(colorizing_tree,session):
    if not os.path.exists(tmp_dir+"/"+str(session)+".pav_jaccard_tree.nwk") or not os.path.exists(tmp_dir + "/" + str(session) + ".clusters.tsv"):
        raise PreventUpdate
    
    with open(tmp_dir+"/"+str(session)+".pav_jaccard_tree.nwk") as fp:
        newick = fp.read()
        list_selected = pd.read_csv(tmp_dir + "/" + str(session) + ".selected_genomes.txt", header=None)[0].tolist()
        df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
        df_metadata_selected = df_metadata[df_metadata['Strain name'].isin(list_selected)] 
        df_strains_clusters = pd.read_csv(tmp_dir + "/" + str(session) + ".clusters.tsv",sep="\t")
        df_metadata_selected2 = pd.merge(df_metadata_selected, df_strains_clusters, how="right", left_on='Strain name', right_on='strain')

        dprint(df_metadata_selected2)
        pass  # debug export removed (perf): df_metadata_selected.to_csv("metadata_selected.csv",sep=',')
        generate_tree_html(newick, df_metadata_selected2, colorizing_tree, "assets/tree."+str(session)+"." + colorizing_tree+".html")

    return "assets/tree."+str(session)+"." + colorizing_tree+".html"



@app.callback(
        #Output('graph_enrichment', 'figure'),
        Output('enrichment_table', 'rowData'),
        Output('enrichment_table', 'style'),
        Input('submit-enrichment', 'n_clicks'),
        State('metadata_table','selectedRows'),
        State('projets', 'value'),
        State('current_session', 'value'),
        prevent_initial_call=True    
)

def enrichment(submit_enrichment,metadata_table,proj_title,session):

    if not proj_title:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + proj_title
    else:
        path = row[0]
    directory = path

    # get core genes 
    df_core = pd.read_csv(tmp_dir + "/" + str(session) + ".core.txt",sep="\t")
    df_core_clusters = df_core["name"]
    core_clusters_file = tmp_dir + "/" + str(session) + ".core_clusters.txt"
    df_core_clusters.to_csv(core_clusters_file,sep='\t',index=False)

    # get COG of clusters
    annotation_file = tmp_dir + "/" + str(session) + ".annotations.txt"
    cmd_args = ["cut", "-d", "\t", "-f", "1,2", directory + "/cog_of_clusters.txt"]
    with open(annotation_file, "w") as file:
        subprocess.run(cmd_args, stdout=file, stderr=subprocess.STDOUT, check=True)

    df_merged_with_cog = pd.read_csv(tmp_dir + "/" + str(session) + ".export_merged_with_cog.csv")



    df_cog_of_clusters = pd.read_csv(tmp_dir + "/" + str(session) + ".annotations.txt", sep="\t")
    # TODO: filter les annotations que celles qui sont dans notre selection
    df_cog_of_clusters.columns = ['orthogroup', 'terms']
    df_cog_of_clusters.to_csv(annotation_file,sep='\t',index=False)

    # calculate enrichment (odds ratios and pvalues)
    cmd_args = ["python", "enrichment.py", "--subsetA",core_clusters_file, "--annotations", annotation_file, "--out", tmp_dir + "/" + str(session) + ".enrichment.txt"]
    with open(f"{tmp_dir}/{session}.enrichment.log", "a") as log_file:
        subprocess.run(cmd_args, stdout=log_file, stderr=subprocess.STDOUT, check=True)

    df_enrichment = pd.read_csv(tmp_dir + "/" + str(session) + ".enrichment.txt", sep="\t")
    df_enrichment["-log10_pvalue"] = -np.log10(df_enrichment["p_value"])
    df_enrichment_bis = df_enrichment[df_enrichment['-log10_pvalue'] > 2]
    df_cog_terms = pd.read_csv('COG_terms.txt',sep='\t')
    df_enrichment_with_cog_term = pd.merge(df_enrichment_bis, df_cog_terms, how="right", left_on='term', right_on='COG')

    #df_enrichment["log2_odds_ratios"] = np.log2(df_enrichment["odds_ratio"])

    dictionary = df_enrichment_with_cog_term.to_dict('records')


    #graph_enrichment = px.scatter(df_enrichment_bis, x="odds_ratio", y="-log10_pvalue", text="term", title="Enrichment of COG terms in core genes compared to the pangenome")
    #graph_enrichment = px.bar(df_enrichment, x="term", y="-log10_pvalue", color="odds_ratio", title="Enrichment of COG terms in core genes compared to the pangenome")

    
    return dictionary, {'display': 'block'}


@app.callback(
        Output('graph_mlva', 'figure'),
        Input('submit-vntr', 'n_clicks'),
        State('mlva_table', 'selectedRows'),
        State('mlva_table', 'virtualRowData'),
        State('mlva_table', 'rowData'),
        State('current_session', 'value'),
        prevent_initial_call=True
)
def update_MLVA(submit_vntr, selected, v_rows, rows, session):
    """Heatmap of the number of repeats for the loci displayed in the table (after filtering)."""
    if not session:
        raise PreventUpdate
    loci, _ = repeats_loci(selected, v_rows, rows)
    m = repeats_matrix(session, loci)
    if m is None or m.shape[1] == 0:
        return message_figure("No locus to display")
    graph_mlva = px.imshow(m, aspect="auto",
                           labels=dict(y="Samples", x="VNTR loci", color="Number of repeats"),
                           text_auto=True)
    graph_mlva.update_layout(title=f'Genotyping matrix indicating number of repeats for {m.shape[1]} VNTR loci')
    graph_mlva.update_yaxes(tickmode="linear")
    return graph_mlva



############################################################################################
# Macro-synteny (2026-12-10): one chromosome of the reference followed in all the genomes
# (ribbons between consecutive genomes, "riparian" plot) + chromosome list of the reference.
# Inputs written by trigger_heavy_update: <tmp>/<session>.macrosynteny.json (genomes, reference,
# directory) and <tmp>/<session>.macrosynteny_matrix.tsv (ClutserID + gene ids of the genomes).
############################################################################################
MACROSYNTENY_MAX_GENOMES = 20
MACROSYNTENY_MAX_GAP = 10              # max distance (in gene ranks) between two consecutive anchors of a block
MACROSYNTENY_MAX_COPIES = 5            # clusters with more copies in a genome are ignored (paralog families)
MACROSYNTENY_MAX_CHROMS_PER_GENOME = 40
MACROSYNTENY_ALL = "all"
MACROSYNTENY_NB_COLORS = 12            # colour bins along the chosen chromosome of the reference
MACROSYNTENY_HOLE_GENES = 5           # default: a run is cut when more genes than this lie between two followed genes
MACROSYNTENY_HOLE_CHOICES = [0, 2, 5, 10, 30, 100]
MACROSYNTENY_GENES_DEFAULT = "core"   # genes followed: "core" (present in all the displayed genomes) or "reference"
MACROSYNTENY_MIN_RUN = 3              # runs shorter than this are noise (paralog hit, isoform): genes left out
MACROSYNTENY_MAX_REF_CHROMS = 100      # fragmented assemblies: only the largest sequences of the reference


def _macro_ref_chromosomes(ref, lengths):
    """Chromosomes of the reference proposed in the list: natural order (chr1, chr2...) when there are few of
    them, otherwise (contigs / scaffolds) the MACROSYNTENY_MAX_REF_CHROMS largest ones, largest first."""
    if len(lengths) <= 50:
        return sorted(lengths, key=lambda c: _chrom_sort_key(_macro_chrom_key(ref, c)))
    return sorted(lengths, key=lambda c: -lengths[c])[:MACROSYNTENY_MAX_REF_CHROMS]


def _macro_norm_id(value):
    """Gene id normalised as in init_dataframes ("|" -> "_", ":" removed)."""
    return str(value).strip().replace("|", "_").replace(":", "")


@lru_cache(maxsize=64)
def _macro_read_ptt_cached(ptt_file, mtime, size):
    genes, lengths, order = {}, {}, []
    with open(ptt_file, encoding="utf-8", errors="replace") as fh:
        ncols = None
        chrom_col = None
        for line in fh:
            fields = line.rstrip("\r\n").split("\t")
            if ncols is None:
                if fields and fields[0].strip() == "Location":
                    ncols = len(fields)
                    # recent .ptt: chromosome / contig in a "block_id" column; older bacterial .ptt
                    # (e.g. data_public/Xoo_Xoc) end with "Product": one sequence, called "1"
                    names = [f.strip().lower() for f in fields]
                    for name in ("block_id", "chromosome", "chrom", "contig"):
                        if name in names:
                            chrom_col = names.index(name)
                            break
                continue
            if len(fields) < 4 or ".." not in fields[0]:
                continue
            try:
                start, end = (int(x) for x in fields[0].split("..")[:2])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            chrom = fields[chrom_col].strip() if chrom_col is not None and len(fields) > chrom_col else ""
            if not chrom or chrom == "-":
                chrom = "1"
            if chrom not in lengths:
                lengths[chrom] = 0
                order.append(chrom)
            lengths[chrom] = max(lengths[chrom], end)
            strand = fields[1].strip() if len(fields) > 1 else "+"
            for idx in (3, 5, 4):           # PID, Synonym (locus_tag), Gene
                if idx < len(fields):
                    gid = fields[idx].strip()
                    if gid and gid != "-":
                        genes.setdefault(_macro_norm_id(gid), (chrom, start, end, strand))
    return genes, lengths, order


def _macro_read_ptt(ptt_file):
    """({gene id: (chromosome, start, end, strand)}, {chromosome: length}, [chromosomes in file order])
    from a .ptt: bacterial .ptt (2 title lines before the header) or .ptt made from a GFF (header first).
    Chromosome = last column (block_id); ids from PID, Synonym and Gene."""
    st = os.stat(ptt_file)
    return _macro_read_ptt_cached(ptt_file, st.st_mtime, st.st_size)


def _macro_chrom_key(genome, chrom):
    """Comparable chromosome name between genomes: "chr01", "1" and "<genome>1" (bacterial block_id) -> "1"."""
    c = str(chrom)
    g = str(genome)
    if g and c.startswith(g) and len(c) > len(g):
        c = c[len(g):]
    return _chrom_key(c)


def _macro_paths(session):
    return (tmp_dir + "/" + str(session) + ".macrosynteny.json",
            tmp_dir + "/" + str(session) + ".macrosynteny_matrix.tsv")


def _macro_save_inputs(session, directory, reference, genomes, df_matrix_filtered):
    """Called by trigger_heavy_update: what the macro-synteny callbacks need afterwards."""
    json_file, matrix_file = _macro_paths(session)
    genomes = [g for g in genomes if os.path.exists(directory + "/genomes/genomes/" + g + ".ptt")]
    if reference in genomes:
        genomes.remove(reference)
    if reference and os.path.exists(directory + "/genomes/genomes/" + str(reference) + ".ptt"):
        genomes.insert(0, reference)
    genomes = genomes[:MACROSYNTENY_MAX_GENOMES]
    cols = ["ClutserID"] + [g for g in genomes if g in df_matrix_filtered.columns]
    df_matrix_filtered[cols].to_csv(matrix_file, sep="\t", index=False)
    with open(json_file, "w") as fh:
        json.dump({"directory": directory, "reference": reference, "genomes": cols[1:]}, fh)


def _macro_load_inputs(session):
    json_file, matrix_file = _macro_paths(session)
    if not session or not os.path.exists(json_file) or not os.path.exists(matrix_file):
        return None
    with open(json_file) as fh:
        return json.load(fh)


def macrosynteny_chromosome_options(session):
    """Options / default value of the chromosome list (chromosomes of the reference, natural order)."""
    info = _macro_load_inputs(session)
    if not info or not info.get("genomes"):
        return [], None
    ref = info["genomes"][0]
    _, lengths, _ = _macro_read_ptt(info["directory"] + "/genomes/genomes/" + ref + ".ptt")
    chroms = _macro_ref_chromosomes(ref, lengths)
    options = [{"label": str(c), "value": str(c)} for c in chroms]
    if len(chroms) > 1:
        options.insert(0, {"label": "All chromosomes", "value": MACROSYNTENY_ALL})
    default = chroms[0] if chroms else None
    return options, default


def _macro_anchors(info, matrix_file):
    """{genome: {cluster: (chrom, start, end, strand)}} (first copy of each cluster found in the .ptt)."""
    matrix = pd.read_csv(matrix_file, sep="\t", dtype=str)
    anchors = {}
    for g in info["genomes"]:
        if g not in matrix.columns:
            continue
        genes, _, _ = _macro_read_ptt(info["directory"] + "/genomes/genomes/" + g + ".ptt")
        d = {}
        for cluster, cell in zip(matrix["ClutserID"].values, matrix[g].values):
            if not isinstance(cell, str) or cell in ("-", ""):
                continue
            ids = cell.split(",")
            if len(ids) > MACROSYNTENY_MAX_COPIES:
                continue
            for gid in ids:
                rec = genes.get(_macro_norm_id(gid))
                if rec:
                    d[cluster] = rec + (gid.strip(),)
                    break
        anchors[g] = d
    return anchors


def _macro_blocks(anch_a, anch_b, clusters, min_size, gap=MACROSYNTENY_MAX_GAP):
    """Colinear blocks between two genomes: chains of shared clusters, consecutive in A (rank gap <= gap)
    whose partners in B are on one chromosome, in the same direction, with a rank gap <= gap.
    Returns dicts (chrom_a, a_start, a_end, chrom_b, b_start, b_end, orientation, clusters)."""
    shared = [c for c in clusters if c in anch_a and c in anch_b]
    if not shared:
        return []
    # ranks of the genes within their chromosome, in each genome
    def ranks(anch):
        order = sorted(shared, key=lambda c: (anch[c][0], anch[c][1]))
        r, prev, i = {}, None, 0
        for c in order:
            if anch[c][0] != prev:
                prev, i = anch[c][0], 0
            r[c] = i
            i += 1
        return r
    ra, rb = ranks(anch_a), ranks(anch_b)
    order_a = sorted(shared, key=lambda c: (anch_a[c][0], ra[c]))
    blocks, open_blocks = [], []
    for c in order_a:
        ca, cb = anch_a[c][0], anch_b[c][0]
        still_open = []
        for blk in open_blocks:
            if blk["chrom_a"] != ca or ra[c] - blk["last_a"] > gap:
                blocks.append(blk)
            else:
                still_open.append(blk)
        open_blocks = still_open
        best = None
        for blk in open_blocks:
            if blk["chrom_b"] != cb:
                continue
            d = rb[c] - blk["last_b"]
            if d == 0 or abs(d) > gap:
                continue
            direction = 1 if d > 0 else -1
            if blk["dir"] not in (0, direction):
                continue
            if best is None or (len(blk["clusters"]), -abs(d)) > (len(best["clusters"]), -abs(rb[c] - best["last_b"])):
                best = blk
        if best is None:
            best = {"chrom_a": ca, "chrom_b": cb, "dir": 0, "clusters": []}
            open_blocks.append(best)
        elif best["dir"] == 0:
            best["dir"] = 1 if rb[c] > best["last_b"] else -1
        best["clusters"].append(c)
        best["last_a"], best["last_b"] = ra[c], rb[c]
    blocks.extend(open_blocks)
    result = []
    for blk in blocks:
        cl = blk["clusters"]
        if len(cl) < min_size:
            continue
        result.append({
            "chrom_a": blk["chrom_a"], "chrom_b": blk["chrom_b"],
            "a_start": min(anch_a[c][1] for c in cl), "a_end": max(anch_a[c][2] for c in cl),
            "b_start": min(anch_b[c][1] for c in cl), "b_end": max(anch_b[c][2] for c in cl),
            "orientation": -1 if blk["dir"] < 0 else 1, "clusters": cl})
    return result


def _macro_empty_figure(message):
    fig = go.Figure()
    fig.add_annotation(text=message, showarrow=False, x=0.5, y=0.5, xref="paper", yref="paper",
                       font=dict(size=15))
    fig.update_layout(xaxis=dict(visible=False), yaxis=dict(visible=False), plot_bgcolor="white", height=300)
    return fig


def _macro_ribbon(xa1, xa2, xb1, xb2, ya, yb, n=12):
    """Closed polygon of a curved ribbon from [xa1, xa2] at ya to [xb1, xb2] at yb."""
    xs, ys = [], []
    for i in range(n + 1):
        t = i / n
        s = 3 * t * t - 2 * t * t * t
        xs.append(xa1 + (xb1 - xa1) * s)
        ys.append(ya + (yb - ya) * t)
    for i in range(n, -1, -1):
        t = i / n
        s = 3 * t * t - 2 * t * t * t
        xs.append(xa2 + (xb2 - xa2) * s)
        ys.append(ya + (yb - ya) * t)
    xs.append(xs[0])
    ys.append(ys[0])
    return xs, ys


def _macro_runs(genome, anch, ref_anch, clusters, ref_chroms, run_bin, ptt_file, gap=MACROSYNTENY_MAX_GAP,
                hole=MACROSYNTENY_HOLE_GENES):
    """Colinear runs of one genome (2026-12-18): the followed clusters present in the genome and in the reference,
    along each chromosome, cut when the colour bin changes, when the order on the reference jumps by more than
    `gap` (ranks among the followed genes of this genome) or goes backwards by more than 2, or when more than
    `hole` genes of the genome lie between two consecutive followed genes (insertion / hole).
    Isolated genes and runs shorter than MACROSYNTENY_MIN_RUN (paralog hits, isoforms) are left out.
    Returns {"run_of": {cluster: run index}, "runs": [{chrom, start, end, dir, clusters}]}."""
    import bisect
    ref_rank_chrom = {c: i for i, c in enumerate(ref_chroms)}
    tracked = [c for c in anch if c in clusters and c in ref_anch]
    order = sorted(tracked, key=lambda c: (ref_rank_chrom.get(ref_anch[c][0], 10 ** 6), ref_anch[c][1]))
    rrank = {c: i for i, c in enumerate(order)}
    genes, _, _ = _macro_read_ptt(ptt_file)
    starts = {}
    for chrom, start, _end, _strand in set(genes.values()):
        starts.setdefault(chrom, []).append(start)
    for chrom in starts:
        starts[chrom].sort()
    by_chrom = {}
    for c in tracked:
        by_chrom.setdefault(anch[c][0], []).append(c)
    def build(by_chrom):
        runs, run_of = [], {}
        for chrom, cl in by_chrom.items():
            cl.sort(key=lambda c: (anch[c][1], anch[c][2]))
            # isolated genes (far, on the reference, from both their neighbours: paralog hit, small transposition)
            # are left out, so that they do not cut a run in two
            if len(cl) >= 3:
                keep = [cl[0]]
                for k in range(1, len(cl) - 1):
                    r0, r1, r2 = rrank[cl[k - 1]], rrank[cl[k]], rrank[cl[k + 1]]
                    if abs(r1 - r0) > gap and abs(r2 - r1) > gap and abs(r2 - r0) <= gap:
                        continue
                    keep.append(cl[k])
                keep.append(cl[-1])
                cl = keep
            st = starts.get(chrom, [])
            cur, prev = None, None
            for c in cl:
                new = cur is None
                if not new:
                    d = rrank[c] - rrank[prev]
                    between = bisect.bisect_left(st, anch[c][1]) - bisect.bisect_right(st, anch[prev][1])
                    if (run_bin(c) != run_bin(prev) or abs(d) > gap or between > hole
                            or (cur["dir"] != 0 and d * cur["dir"] < 0 and abs(d) > 2)):
                        new = True
                    elif cur["dir"] == 0 and d != 0:
                        cur["dir"] = 1 if d > 0 else -1
                if new:
                    cur = {"chrom": chrom, "start": anch[c][1], "end": anch[c][2], "dir": 0, "clusters": []}
                    runs.append(cur)
                cur["clusters"].append(c)
                cur.setdefault("pos", {})[c] = (anch[c][1], anch[c][2])
                cur["start"] = min(cur["start"], anch[c][1])
                cur["end"] = max(cur["end"], anch[c][2])
                run_of[c] = len(runs) - 1
                prev = c

        return runs, run_of

    runs, run_of = build(by_chrom)
    for _ in range(2):
        # genes of the very short runs (noise) are left out, then the runs are rebuilt without them
        noise = {c for r in runs if len(r["clusters"]) < MACROSYNTENY_MIN_RUN for c in r["clusters"]}
        if not noise:
            break
        by_chrom = {ch: [c for c in cl if c not in noise] for ch, cl in by_chrom.items()}
        runs, run_of = build(by_chrom)
    return {"run_of": run_of, "runs": runs}


def _macro_run_blocks(runs_a, runs_b, min_size):
    """Blocks between two genomes = clusters shared by a run of A and a run of B (at least min_size).
    The ends of the ribbons are snapped to the ends of the runs (first / last block of a run), so that a run has
    the same extent whatever the neighbouring genome; inside a run split between several blocks, each block keeps
    the extent of its own genes."""
    groups = {}
    for c, ra in runs_a["run_of"].items():
        rb = runs_b["run_of"].get(c)
        if rb is not None:
            groups.setdefault((ra, rb), []).append(c)
    blocks = []
    for (ra, rb), cl in groups.items():
        if len(cl) < min_size:
            continue
        A, B = runs_a["runs"][ra], runs_b["runs"][rb]
        blocks.append({"chrom_a": A["chrom"], "chrom_b": B["chrom"], "run_a": ra, "run_b": rb, "clusters": cl,
                       "orientation": -1 if (A["dir"] or 1) * (B["dir"] or 1) < 0 else 1})
    for side, runs in (("a", runs_a), ("b", runs_b)):
        per_run = {}
        for blk in blocks:
            r = runs["runs"][blk["run_" + side]]
            # extent of the genes of the block on this side
            idx = {c: i for i, c in enumerate(r["clusters"])}
            ids = sorted(idx[c] for c in blk["clusters"])
            blk["_" + side] = (ids[0], ids[-1])
            per_run.setdefault(blk["run_" + side], []).append(blk)
        for ri, blks in per_run.items():
            r = runs["runs"][ri]
            blks.sort(key=lambda bb: bb["_" + side])
            for k, blk in enumerate(blks):
                i0, i1 = blk["_" + side]
                if k == 0:
                    i0 = 0
                if k == len(blks) - 1:
                    i1 = len(r["clusters"]) - 1
                # run genes are sorted by position: the extent is given by the genes i0..i1 of the run
                genes = r["clusters"][i0:i1 + 1]
                blk[side + "_start"] = r["start"] if i0 == 0 else min(_macro_run_pos(r, g)[0] for g in genes)
                blk[side + "_end"] = r["end"] if i1 == len(r["clusters"]) - 1 else max(_macro_run_pos(r, g)[1] for g in genes)
    for blk in blocks:
        blk.pop("_a", None)
        blk.pop("_b", None)
    return blocks


def _macro_run_pos(run, cluster):
    return run["pos"][cluster]


def _macro_default_order(info):
    """Genomes under the reference, in the order of the matrix."""
    return list(info.get("genomes", [])[1:])


def macrosynteny_sorted_genomes(session, mode):
    """Order of the genomes under the reference: 'matrix', 'alpha', 'reference' (decreasing share of gene clusters
    with the reference) or 'similarity' (chain: each genome followed by the closest remaining one, starting from
    the reference; Jaccard index on the presence of the clusters)."""
    info = _macro_load_inputs(session)
    if not info:
        return []
    ref, others = info["genomes"][0], _macro_default_order(info)
    if mode == "alpha":
        return sorted(others, key=str.lower)
    if mode not in ("reference", "similarity"):
        return others
    matrix = pd.read_csv(_macro_paths(session)[1], sep="\t", dtype=str)
    pres = {g: set(matrix.loc[matrix[g].notna() & (matrix[g] != "-") & (matrix[g] != ""), "ClutserID"])
            for g in [ref] + others if g in matrix.columns}

    def jaccard(a, b):
        u = len(pres.get(a, set()) | pres.get(b, set()))
        return len(pres.get(a, set()) & pres.get(b, set())) / u if u else 0.0

    if mode == "reference":
        return sorted(others, key=lambda g: -jaccard(ref, g))
    order, last, left = [], ref, list(others)
    while left:
        nxt = max(left, key=lambda g: jaccard(last, g))
        order.append(nxt)
        left.remove(nxt)
        last = nxt
    return order


def compute_macrosynteny_figure(session, chromosome, min_size, order=None, genes=None, hole=None):
    """Riparian plot: the reference at the top, then the other genomes; ribbons = colinear blocks between
    two consecutive genomes. With one chromosome of the reference, only its genes are followed, and each
    genome shows the chromosomes that carry them (chr1 of the reference -> chr1 of the others + translocations)."""
    info = _macro_load_inputs(session)
    if not info or len(info.get("genomes", [])) < 2:
        return _macro_empty_figure("Macro-synteny needs at least 2 genomes with gene positions (.ptt): click on Display graphes.")
    try:
        min_size = max(2, int(min_size))
    except (TypeError, ValueError):
        min_size = 10
    genomes = info["genomes"]
    ref = genomes[0]
    if order is not None:
        # order chosen by the user (genomes under the reference; the missing ones are hidden)
        genomes = [ref] + [g for g in order if g in genomes and g != ref]
        if len(genomes) < 2:
            return _macro_empty_figure("Choose at least one genome to compare with the reference.")
    anchors = _macro_anchors(info, _macro_paths(session)[1])
    genomes = [g for g in genomes if anchors.get(g)]
    if ref not in genomes or len(genomes) < 2:
        return _macro_empty_figure("No gene of the matrix found in the .ptt files of the genomes.")
    lengths = {g: _macro_read_ptt(info["directory"] + "/genomes/genomes/" + g + ".ptt")[1] for g in genomes}

    single = chromosome not in (None, "", MACROSYNTENY_ALL)
    ref_anch = anchors[ref]
    if single:
        if chromosome not in lengths[ref]:
            return _macro_empty_figure("Chromosome %s not found in the reference %s." % (chromosome, ref))
        clusters = {c for c, rec in ref_anch.items() if rec[0] == chromosome}
        chrom_len = max(lengths[ref][chromosome], 1)
    else:
        clusters = set()
        for g in genomes:
            clusters.update(anchors[g].keys())
    if not clusters:
        return _macro_empty_figure("No gene cluster on chromosome %s of the reference." % chromosome)
    # 2026-12-18: by default only the genes present in ALL the displayed genomes (core genes of the display) are
    # followed, so that every ribbon links the same genes from top to bottom and the regions without core genes
    # (genomic islands, insertions, accessory genes) remain as gaps between the ribbons
    genes = genes or MACROSYNTENY_GENES_DEFAULT
    try:
        hole = int(hole) if hole is not None else MACROSYNTENY_HOLE_GENES
    except (TypeError, ValueError):
        hole = MACROSYNTENY_HOLE_GENES
    if genes == "core":
        for g in genomes:
            clusters = clusters & set(anchors[g].keys())
        if not clusters:
            return _macro_empty_figure("No gene shared by all the displayed genomes%s: hide some genomes, or follow "
                                       "all the genes of the reference." % (" on " + chromosome if single else ""))

    # colour of a block: position along the chosen chromosome / chromosome of the reference
    ref_chroms = _macro_ref_chromosomes(ref, lengths[ref])
    palette = px.colors.qualitative.Plotly + px.colors.qualitative.Dark24 + px.colors.qualitative.Light24
    chrom_colors = {c: palette[i % len(palette)] for i, c in enumerate(ref_chroms)}
    bin_colors = px.colors.sample_colorscale("Turbo", [i / max(1, MACROSYNTENY_NB_COLORS - 1)
                                                        for i in range(MACROSYNTENY_NB_COLORS)])
    grey = "#B0B0B0"

    def block_color(cl):
        recs = [ref_anch[c] for c in cl if c in ref_anch]
        if not recs:
            return grey, "not in the reference"
        if single:
            pos = sorted(r[1] for r in recs)[len(recs) // 2]
            k = min(MACROSYNTENY_NB_COLORS - 1, int(pos / chrom_len * MACROSYNTENY_NB_COLORS))
            return bin_colors[k], "%s:%.1f Mb" % (chromosome, pos / 1e6)
        counts = {}
        for r in recs:
            counts[r[0]] = counts.get(r[0], 0) + 1
        best = max(counts, key=counts.get)
        return chrom_colors.get(best, grey), str(best)

    def run_bin(c):
        rec = ref_anch[c]
        if single:
            return min(MACROSYNTENY_NB_COLORS - 1, int(rec[1] / chrom_len * MACROSYNTENY_NB_COLORS))
        return rec[0]

    # blocks between consecutive genomes, chromosomes shown in each row
    rows = [genomes[0]]
    if single:
        visible = {ref: [chromosome]}
    else:
        used = {ref_anch[x][0] for x in clusters if x in ref_anch}
        visible = {ref: [c for c in ref_chroms if c in used][:MACROSYNTENY_MAX_CHROMS_PER_GENOME]}
    # 2026-12-18: the blocks are built from colinear RUNS defined once per genome (consecutive genes of the
    # followed clusters, in the same order as on the reference, same colour), so that a segment of a chromosome
    # has the same start/end towards the genome above and the genome below; holes (insertions, missing genes)
    # break the runs and remain visible
    runs_cache = {}
    pair_blocks = []
    for ga, gb in zip(genomes[:-1], genomes[1:]):
        for g in (ga, gb):
            if g not in runs_cache:
                runs_cache[g] = _macro_runs(g, anchors[g], ref_anch, clusters, ref_chroms, run_bin,
                                            info["directory"] + "/genomes/genomes/" + g + ".ptt", hole=hole)
        blocks = [b for b in _macro_run_blocks(runs_cache[ga], runs_cache[gb], min_size)
                  if b["chrom_a"] in visible.get(ga, [])]
        weight = {}
        for b in blocks:
            weight[b["chrom_b"]] = weight.get(b["chrom_b"], 0) + len(b["clusters"])
        kept = sorted(weight, key=weight.get, reverse=True)[:MACROSYNTENY_MAX_CHROMS_PER_GENOME]
        blocks = [b for b in blocks if b["chrom_b"] in kept]
        visible[gb] = kept
        rows.append(gb)
        pair_blocks.append(blocks)
        if not kept:
            break

    # x layout: chromosomes end to end (Mb). The reference keeps its natural order; in the other rows each
    # chromosome is placed at the median position, on the reference, of its genes (robust to translocations,
    # and the same rule for all the rows, so that the order does not drift from row to row), and drawn
    # reversed (label "(rev.)") when its genes are mostly in the reverse order of the reference (2026-12-11)
    gap = 0.03 * max(sum(lengths[g][c] for c in visible[g]) for g in rows if visible.get(g)) / 1e6
    xstart = {}

    def place(g, order):
        x = 0.0
        for c in order:
            xstart[(g, c)] = x
            x += lengths[g][c] / 1e6 + gap
        return x - gap if order else 0.0

    widths = {ref: place(ref, visible[ref])}
    ref_visible = set(visible[ref])
    refx = {c: xstart[(ref, rec[0])] + (rec[1] + rec[2]) / 2e6
            for c, rec in ref_anch.items() if c in clusters and rec[0] in ref_visible}
    flipped = set()
    for g in rows[1:]:
        wanted = set(visible.get(g, []))
        per_chrom = {}
        for c, rec in anchors[g].items():
            if rec[0] in wanted and c in refx:
                per_chrom.setdefault(rec[0], []).append((refx[c], rec[1], ref_anch[c][0]))
        # each chromosome goes with the reference chromosome that shares most of its genes; for each reference
        # chromosome, its main homologue (most genes) comes first in the group, the smaller pieces (translocations,
        # unplaced contigs) on its left or right according to where their genes are on the reference
        info = {}
        for chrom, pts in per_chrom.items():
            counts = {}
            for p in pts:
                counts[p[2]] = counts.get(p[2], 0) + 1
            main = max(counts, key=counts.get)
            xs = sorted(p[0] for p in pts if p[2] == main)
            info[chrom] = (main, counts[main], xs)
        main_homologue = {}
        for chrom, (main, n, xs) in info.items():
            if main not in main_homologue or n > info[main_homologue[main]][1]:
                main_homologue[main] = chrom
        ref_rank = {c: k for k, c in enumerate(visible[ref])}
        keys = {}
        for chrom, (main, n, xs) in info.items():
            median = xs[len(xs) // 2]
            mh = main_homologue[main]
            if mh == chrom:
                side = 1
            else:
                mxs = info[mh][2]
                side = 0 if median < mxs[len(mxs) // 4] else 2
            keys[chrom] = (ref_rank.get(main, 10 ** 6), side, median)
        for chrom, pts in per_chrom.items():
            main = info[chrom][0]
            # orientation, measured on the genes of the main reference chromosome only
            sub = [(p[0], p[1]) for p in pts if p[2] == main]
            if len(sub) >= 5:
                rho = pd.Series([p[0] for p in sub]).rank().corr(pd.Series([p[1] for p in sub]).rank())
                if rho == rho and rho < -0.3:
                    flipped.add((g, chrom))
        visible[g] = sorted(visible.get(g, []), key=lambda c: (c not in keys, keys.get(c, (0, 0, 0)),
                                                               _chrom_sort_key(_macro_chrom_key(g, c))))
        widths[g] = place(g, visible[g])
    maxw = max(widths.values()) or 1.0
    shift = {g: (maxw - widths[g]) / 2 for g in rows}

    def xpos(g, c, p):
        if (g, c) in flipped:
            p = lengths[g][c] - p
        return shift[g] + xstart[(g, c)] + p / 1e6

    def span(g, c, p1, p2):
        a, b = xpos(g, c, p1), xpos(g, c, p2)
        return (a, b) if a <= b else (b, a)

    def drawn_orientation(b):
        o = b["orientation"]
        if (ga, b["chrom_a"]) in flipped:
            o = -o
        if (gb, b["chrom_b"]) in flipped:
            o = -o
        return o

    fig = go.Figure()
    bar = 0.07
    # ribbons, one trace per colour
    by_color, hover_x, hover_y, hover_t, hover_k = {}, [], [], [], []
    saved_blocks = []
    for i, blocks in enumerate(pair_blocks):
        ga, gb = rows[i], rows[i + 1]
        ya, yb = -i - bar, -(i + 1) + bar
        anch_a, anch_b = anchors[ga], anchors[gb]
        for b in blocks:
            # one chromosome: the block is cut where the colour (position on the reference) changes,
            # so that the gradient of the reference chromosome can be followed through the genomes
            # (the runs are already cut where the colour changes)
            for cl in [b["clusters"]]:
                xa1, xa2 = span(ga, b["chrom_a"], b["a_start"], b["a_end"])
                xb1, xb2 = span(gb, b["chrom_b"], b["b_start"], b["b_end"])
                if drawn_orientation(b) < 0:
                    xb1, xb2 = xb2, xb1
                xs, ys = _macro_ribbon(xa1, xa2, xb1, xb2, ya, yb)
                color, label = block_color(cl)
                lx, ly = by_color.setdefault((color, label if not single else ""), ([], []))
                lx.extend(xs + [None])
                ly.extend(ys + [None])
            xa1, xa2 = span(ga, b["chrom_a"], b["a_start"], b["a_end"])
            xb1, xb2 = span(gb, b["chrom_b"], b["b_start"], b["b_end"])
            if drawn_orientation(b) < 0:
                xb1, xb2 = xb2, xb1
            color, label = block_color(b["clusters"])
            key = len(saved_blocks)
            saved_blocks.append({"genome_a": ga, "genome_b": gb, "chrom_a": b["chrom_a"], "chrom_b": b["chrom_b"],
                                 "a_start": b["a_start"], "a_end": b["a_end"], "b_start": b["b_start"],
                                 "b_end": b["b_end"], "orientation": b["orientation"], "reference_label": label,
                                 "genes": [[c] + list(anch_a[c][:5]) + list(anch_b[c][:5])
                                           + list(ref_anch[c][:5] if c in ref_anch else [None] * 5)
                                           for c in sorted(b["clusters"], key=lambda c: anch_a[c][1])]})
            # several clickable points across the middle of the ribbon (the filled areas are not clickable)
            npts = 7
            for k in range(npts):
                f = (k + 0.5) / npts
                hover_x.append(((xa1 + (xa2 - xa1) * f) + (xb1 + (xb2 - xb1) * f)) / 2)
                hover_y.append((ya + yb) / 2)
                hover_k.append(key)
            text = "%s %s: %.2f-%.2f Mb<br>%s %s: %.2f-%.2f Mb<br>%d genes%s<br>reference: %s<br><i>click for the genes</i>" % (
                ga, b["chrom_a"], b["a_start"] / 1e6, b["a_end"] / 1e6,
                gb, b["chrom_b"], b["b_start"] / 1e6, b["b_end"] / 1e6,
                len(b["clusters"]), " (inverted)" if b["orientation"] < 0 else "", label)
            hover_t.extend([text] * npts)
    label_rank = {c: i for i, c in enumerate(ref_chroms)}
    for (color, label), (xs, ys) in sorted(by_color.items(), key=lambda kv: label_rank.get(kv[0][1], 10 ** 6)):
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", fillcolor=color,
                                 line=dict(width=0.5, color=color), opacity=0.55, hoverinfo="skip",
                                 name=label or "blocks", showlegend=bool(label)))
    fig.add_trace(go.Scatter(x=hover_x, y=hover_y, mode="markers", marker=dict(size=14, opacity=0),
                             hovertext=hover_t, hoverinfo="text", customdata=hover_k, showlegend=False,
                             name="macrosynteny_blocks"))
    try:
        with open(tmp_dir + "/" + str(session) + ".macrosynteny.blocks.json", "w") as fh:
            json.dump({"chromosome": chromosome, "min_size": min_size, "blocks": saved_blocks}, fh)
    except OSError as e:
        logger.warning("Blocks of the macro-synteny not saved: %s", e)
    # chromosomes
    lab_x, lab_y, lab_t = [], [], []
    for i, g in enumerate(rows):
        for c in visible.get(g, []):
            x0, x1 = span(g, c, 0, lengths[g][c])
            fig.add_shape(type="rect", x0=x0, x1=x1, y0=-i - bar, y1=-i + bar,
                          fillcolor="#4D4D4D", line=dict(width=0), layer="above")
            lab_x.append((x0 + x1) / 2)
            lab_y.append(-i + bar + 0.04)
            lab_t.append(str(c) + (" (rev.)" if (g, c) in flipped else ""))
    fig.add_trace(go.Scatter(x=lab_x, y=lab_y, mode="text", text=lab_t, textposition="top center",
                             textfont=dict(size=9), hoverinfo="skip", showlegend=False))
    nb = sum(len(b) for b in pair_blocks)
    if nb == 0:
        return _macro_empty_figure("No colinear block of at least %d genes%s: decrease the minimum number of genes per block." % (
            min_size, " on %s" % chromosome if single else ""))
    if single:
        title = "Macro-synteny of chromosome %s of %s (%d %sgenes) — %d colinear blocks of ≥ %d genes" % (
            chromosome, ref, len(clusters), "core " if genes == "core" else "", nb, min_size)
    else:
        title = "Macro-synteny (all chromosomes of %s, %d %sgenes) — %d colinear blocks of ≥ %d genes" % (
            ref, len(clusters), "core " if genes == "core" else "", nb, min_size)
    fig.update_layout(
        title=title, plot_bgcolor="white", height=max(350, 110 * len(rows) + 120),
        xaxis=dict(title="Position (Mb)", showgrid=False, zeroline=False),
        yaxis=dict(tickvals=[-i for i in range(len(rows))], ticktext=rows, showgrid=False, zeroline=False,
                   range=[-(len(rows) - 1) - 0.4, 0.45]),
        legend=dict(title="Chromosome of the reference") if not single else dict(),
        margin=dict(l=20, r=20, t=60, b=40), hovermode="closest")
    if single:
        # colour bar of the positions along the chromosome
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", showlegend=False, hoverinfo="skip",
                                 marker=dict(colorscale="Turbo", cmin=0, cmax=chrom_len / 1e6, color=[0],
                                             colorbar=dict(title="Position on<br>%s (Mb)" % chromosome,
                                                           thickness=12, len=0.6))))
    return fig


def _macro_order_key(session, order):
    if order is None:
        info = _macro_load_inputs(session) or {}
        order = _macro_default_order(info)
    return list(order)


def _macro_mark_displayed(session, chromosome, min_size, order=None, genes=None, hole=None):
    try:
        with open(tmp_dir + "/" + str(session) + ".macrosynteny.displayed", "w") as fh:
            json.dump({"chromosome": chromosome, "min_size": str(min_size),
                       "order": _macro_order_key(session, order),
                       "genes": genes or MACROSYNTENY_GENES_DEFAULT,
                       "hole": str(hole if hole is not None else MACROSYNTENY_HOLE_GENES)}, fh)
    except OSError:
        pass


def _macro_is_displayed(session, chromosome, min_size, order=None, genes=None, hole=None):
    try:
        with open(tmp_dir + "/" + str(session) + ".macrosynteny.displayed") as fh:
            d = json.load(fh)
        return (d.get("chromosome") == chromosome and d.get("min_size") == str(min_size)
                and d.get("order") == _macro_order_key(session, order)
                and d.get("genes") == (genes or MACROSYNTENY_GENES_DEFAULT)
                and d.get("hole") == str(hole if hole is not None else MACROSYNTENY_HOLE_GENES))
    except (OSError, ValueError):
        return False


# chromosome list of the reference, filled after each Display graphes
@app.callback(
    Output('chromosome', 'options'),
    Output('chromosome', 'value'),
    Input('current_session', 'value'),
    State('chromosome', 'value'),
    prevent_initial_call=True
)
def sync_macrosynteny_chromosome(session, current_value=None):
    if not session or not validate_session_id(session):
        raise PreventUpdate
    options, default = macrosynteny_chromosome_options(session)
    values = [o["value"] for o in options]
    value = current_value if current_value in values else default
    return options, value


# genomes under the reference (order of the rows): after each Display graphes, the previous order is kept
# if it only contains genomes of the new selection
@app.callback(
    Output('macrosynteny_genome_order', 'options'),
    Output('macrosynteny_genome_order', 'value'),
    Input('current_session', 'value'),
    State('macrosynteny_genome_order', 'value'),
    prevent_initial_call=True
)
def sync_macrosynteny_genome_order(session, current_order=None):
    if not session or not validate_session_id(session):
        raise PreventUpdate
    info = _macro_load_inputs(session)
    if not info:
        return [], []
    others = _macro_default_order(info)
    options = [{"label": g, "value": g} for g in others]
    if current_order and all(g in others for g in current_order):
        return options, current_order
    return options, others


@app.callback(
    Output('macrosynteny_genome_order', 'value', allow_duplicate=True),
    Output('macrosynteny_order_mode', 'value'),
    Input('macrosynteny_order_mode', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def sort_macrosynteny_genomes(mode, session):
    if not mode or not session or not validate_session_id(session):
        raise PreventUpdate
    order = macrosynteny_sorted_genomes(session, mode)
    if not order:
        raise PreventUpdate
    # the list works as a menu of actions: emptied after use, so that the same sort can be applied again
    return order, None


# height of the graph = height of the figure (the graph is responsive in width)
app.clientside_callback(
    """function(fig) {
        var h = (fig && fig.layout && fig.layout.height) ? fig.layout.height : 450;
        return {'width': '100%', 'height': h + 'px'};
    }""",
    Output('graph_macrosynteny', 'style'),
    Input('graph_macrosynteny', 'figure'),
)


def _macro_block_rows(session, key):
    """Title, summary, columnDefs and rows of the genes of a colinear block (click on the macro-synteny)."""
    with open(tmp_dir + "/" + str(session) + ".macrosynteny.blocks.json") as fh:
        blocks = json.load(fh)["blocks"]
    b = blocks[int(key)]
    info = _macro_load_inputs(session) or {}
    ref = (info.get("genomes") or [""])[0]
    products = {}
    cog_file = tmp_dir + "/" + str(session) + ".merged_with_cog.csv"
    if os.path.exists(cog_file):
        try:
            prod = pd.read_csv(cog_file, usecols=lambda c: c in ("ClutserID", "Product", "COG"), dtype=str)
            for row in prod.itertuples(index=False):
                products[str(getattr(row, "ClutserID"))] = (getattr(row, "Product", "") if "Product" in prod.columns else "",
                                                             getattr(row, "COG", "") if "COG" in prod.columns else "")
        except Exception as e:
            logger.warning("Products of the clusters not read: %s", e)
    ga, gb = b["genome_a"], b["genome_b"]
    show_ref = ref not in (ga, gb)
    rows = []
    for g in b["genes"]:
        c = str(g[0])
        prod, cog = products.get(c, ("", ""))
        row = {"Cluster": c,
               "gene_a": g[5], "pos_a": "%s:%d-%d (%s)" % (g[1], g[2], g[3], g[4]),
               "gene_b": g[10], "pos_b": "%s:%d-%d (%s)" % (g[6], g[7], g[8], g[9])}
        if show_ref:
            row["gene_ref"] = g[15] or ""
            row["pos_ref"] = "%s:%d-%d (%s)" % (g[11], g[12], g[13], g[14]) if g[11] is not None else ""
        row["COG"] = "" if str(cog) == "nan" else cog
        row["Product"] = "" if str(prod) == "nan" else prod
        rows.append(row)
    columns = list(rows[0].keys()) if rows else []
    headers = {"gene_a": "Gene " + ga, "pos_a": "Position " + ga, "gene_b": "Gene " + gb, "pos_b": "Position " + gb,
               "gene_ref": "Gene " + ref + " (reference)", "pos_ref": "Position " + ref + " (reference)"}
    column_defs = [{"field": c, "headerName": headers.get(c, c)} for c in columns]
    if column_defs:
        column_defs[0]["pinned"] = "left"
    title = "Colinear block: %s %s ↔ %s %s" % (ga, b["chrom_a"], gb, b["chrom_b"])
    summary = "%d genes — %s %s: %.3f-%.3f Mb — %s %s: %.3f-%.3f Mb%s — reference: %s" % (
        len(rows), ga, b["chrom_a"], b["a_start"] / 1e6, b["a_end"] / 1e6, gb, b["chrom_b"],
        b["b_start"] / 1e6, b["b_end"] / 1e6, " — inverted" if b["orientation"] < 0 else "", b["reference_label"])
    return title, summary, column_defs, rows


@app.callback(
    Output('macrosynteny_block_container', 'style'),
    Output('macrosynteny_block_title', 'children'),
    Output('macrosynteny_block_summary', 'children'),
    Output('macrosynteny_block_table', 'columnDefs'),
    Output('macrosynteny_block_table', 'rowData'),
    Input('graph_macrosynteny', 'clickData'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def show_macrosynteny_block(click, session):
    if not click or not session or not validate_session_id(session):
        raise PreventUpdate
    try:
        key = click["points"][0].get("customdata")
    except (KeyError, IndexError, TypeError):
        raise PreventUpdate
    if key is None:
        raise PreventUpdate
    try:
        title, summary, column_defs, rows = _macro_block_rows(session, key)
    except Exception as e:
        logger.warning("Genes of the colinear block not found: %s", e)
        raise PreventUpdate
    return {'display': 'block'}, title, summary, column_defs, rows


# a new figure (chromosome / size / Display graphes) hides the details of the previous block
@app.callback(
    Output('macrosynteny_block_container', 'style', allow_duplicate=True),
    Input('graph_macrosynteny', 'figure'),
    prevent_initial_call=True
)
def hide_macrosynteny_block(_fig):
    return {'display': 'none'}


@app.callback(
    Output('macrosynteny_block_table', 'exportDataAsCsv'),
    Input('macrosynteny_block_download_btn', 'n_clicks'),
    prevent_initial_call=True
)
def download_macrosynteny_block(n_clicks):
    return bool(n_clicks)


# change of chromosome / block size without clicking on Display graphes
@app.callback(
    Output('graph_macrosynteny', 'figure', allow_duplicate=True),
    Output('clinker', 'children', allow_duplicate=True),
    Input('chromosome', 'value'),
    Input('minimal_size_block', 'value'),
    Input('macrosynteny_genome_order', 'value'),
    Input('macrosynteny_genes', 'value'),
    Input('macrosynteny_hole', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def update_macrosynteny(chromosome, min_size, order, genes, hole, session):
    if not session or not validate_session_id(session) or not chromosome:
        raise PreventUpdate
    if _macro_is_displayed(session, chromosome, min_size, order, genes, hole):
        raise PreventUpdate
    info = _macro_load_inputs(session)
    if not info:
        raise PreventUpdate
    fig = compute_macrosynteny_figure(session, chromosome, min_size, order, genes, hole)
    _macro_mark_displayed(session, chromosome, min_size, order, genes, hole)
    return fig, no_update


def _merge_with_gene_positions(matrix_df, positions_list, key_col):
    """Merge the ortholog matrix with gene positions (.ptt).
    Gene identifiers in the ortholog matrix may correspond to the PID column
    (protein_id) or to Synonym (locus_tag) / Gene depending on how the genome
    was annotated: try each of them, on each positions table, and keep the first
    non-empty result. Returns an empty DataFrame if nothing matches."""
    for col in ("PID", "Synonym", "Gene"):
        for pos_df in positions_list:
            if col not in pos_df.columns or pos_df.empty:
                continue
            right = pos_df
            if col != "PID":
                right = pos_df[pos_df[col].astype(str).str.strip().ne("-")]
            merged = pd.merge(matrix_df, right, left_on=key_col, right_on=col)
            if not merged.empty:
                if col != "PID":
                    logger.warning("Gene positions for %s matched on column '%s' instead of 'PID'", key_col, col)
                return merged
    logger.warning("No gene of %s found in its .ptt file (PID/Synonym/Gene): no gene positions", key_col)
    return pd.DataFrame()


def init_dataframes(pathname):
    
    #directory = get_directory(pathname)
    directory = pathname

    myfile = directory+'/1.Orthologs_Cluster.txt'
    
    df_matrix = pd.read_csv(myfile, sep='\t')
    
    dprint("yeahhhh: "+str(df_matrix.size))

    df_matrix = df_matrix.replace(to_replace=':', value='', regex=True)
    df_matrix = df_matrix.replace(to_replace='\|', value='_', regex=True)

    
    df_matrix_init = df_matrix.copy()

    df_matrix_modified = df_matrix.replace(to_replace ='[\w\.,:]+', value = 1, regex = True)
    df = df_matrix_modified.replace(to_replace ='-', value = 0, regex = True)


    #df['ClutserID'].replace(to_replace ='\d', value ='CLUSTER',regex = True,inplace=True)
    df.to_csv(directory+"/1.Orthologs_Cluster.2.txt",sep='\t',index=False)

    
    df_ANI = pd.DataFrame()  
    if os.path.exists(directory + "/fastani.out.matrix.complete.xls") and os.path.getsize(directory + "/fastani.out.matrix.complete.xls") > 0:
        df_ANI = pd.read_csv(directory+'/fastani.out.matrix.complete.xls',sep='\t')

    list_species = []
    list_species_with_ptt = []
    for col in df.columns:
        if col != "ClutserID":
            list_species.append(col)
            if os.path.exists(directory+"/genomes/genomes/"+col+".ptt"):
                list_species_with_ptt.append(col)


    df_metadata = fix_metadata_years(pd.read_csv(directory+'/metadata.xls',sep='\t'))
    #df_metadata["Country"] = df_metadata["Country"].str.split(":", n=1).str[0].str.strip()
    df_metadata["Country"] = (
                            df_metadata["Country"]
                            .fillna("")
                            .astype(str)
                            .str.split(":", n=1)
                            .str[0]
                            .str.strip()
                        )
    if len(df_metadata.columns) == 6:
        df_metadata.loc[len(df_metadata.index)] = ['ClutserID', 'none','none','none','none','none'] 
    elif len(df_metadata.columns) == 4:
        df_metadata.loc[len(df_metadata.index)] = ['ClutserID', 'none','none','none'] 
    df_metadata3 = df_metadata[(df_metadata["Continent"] != "none")]
    list_continent = ["all"] + df_metadata3["Continent"].unique().tolist()
    list_organisms = ["all"] + df_metadata3["Organism"].unique().tolist()


    # Remove lines from ptt
    df_gene_positons = pd.DataFrame(columns=['block_id','Location','Strand','PID','Gene','Synonym','Code','COG'])
    df_gene_positons2 = pd.DataFrame(columns=['block_id','Location','Strand','PID','Gene','Synonym','Code','COG'])
    if os.path.exists(directory+"/genomes/genomes/"+list_species_with_ptt[0]+".ptt"):

        cmd_args = ["grep", "-P", "Location|^\d+\.\.", directory+"/genomes/genomes/"+list_species_with_ptt[0]+".ptt"]
        with open(directory+"/genomes/genomes/"+list_species_with_ptt[0]+".2.ptt", "w") as file:
            subprocess.run(cmd_args, stdout=file, stderr=subprocess.STDOUT, check=True)
        
        dprint("Species:"+list_species_with_ptt[0])
        

        df_gene_positons = pd.read_csv(directory+'/genomes/genomes/'+list_species_with_ptt[0]+'.2.ptt',sep='\t')
        df_gene_positons2 = pd.read_csv(directory+'/genomes/genomes/'+list_species_with_ptt[0]+'.2.ptt',sep='\t')
        dprint(df_gene_positons)
        df_gene_positons = df_gene_positons.replace(to_replace='\|', value='_', regex=True)
        df_gene_positons2 = df_gene_positons2.replace(to_replace='\|', value='_', regex=True)


        # WARNING, TO CHECK, must it be replaced by "_" or by ""
        # with "_" works for some situations
        df_gene_positons["PID"] = df_gene_positons["PID"].str.replace(":", "_", regex=False)
        df_gene_positons2["PID"] = df_gene_positons2["PID"].str.replace(":", "", regex=False)

        if 'block_id' not in df_gene_positons.columns:
            df_gene_positons.insert(0, 'block_id', 'chr1')
        if 'block_id' not in df_gene_positons2.columns:
            df_gene_positons2.insert(0, 'block_id', 'chr1')
        
    dprint("df_init")
    dprint(df_matrix_init)
    merged_with_positions = _merge_with_gene_positions(df_matrix_init, [df_gene_positons, df_gene_positons2], list_species_with_ptt[0])
    if merged_with_positions.empty:
        # no position available: keep the expected columns so that the rest of the app does not crash
        merged_with_positions = pd.DataFrame(columns=['ClutserID', 'block_id', 'Location', 'Strand'])

    dprint("df_gene_positions")
    dprint(df_gene_positons)
    # rename and reorganize columns
    merged_with_positions = merged_with_positions.rename(columns={'ClutserID': 'name'})
    if merged_with_positions.empty:
        merged_with_positions['start'] = pd.Series(dtype=int)
        merged_with_positions['end'] = pd.Series(dtype=int)
    else:
        merged_with_positions[['start', 'end']] = merged_with_positions['Location'].str.split('\.\.', n=1, expand=True)
    #merged_with_positions.insert(0, 'block_id', 'chr1')

    

    merged_with_positions.insert(0, 'color', 'black')
    merged_with_positions = merged_with_positions[['name','block_id','start', 'end','color','Strand']]
    merged_with_positions['start'] = merged_with_positions['start'].astype(int)
    gene_plus_df = merged_with_positions[merged_with_positions["Strand"] == "+"]
    gene_minus_df = merged_with_positions[merged_with_positions["Strand"] == "-"]
    gene_plus_df.to_csv(directory+"/merged_with_positions.csv",index=False,sep='\t')
    dict_list_gene_plus = gene_plus_df.to_dict('records')
    dict_list_gene_minus = gene_minus_df.to_dict('records')
    karyotype_df = merged_with_positions.groupby('block_id').max().reset_index()
    karyotype_df = karyotype_df.rename(columns={'block_id': 'id'})
    karyotype_df['label'] = karyotype_df.loc[:, 'id']
    karyotype_df = karyotype_df.rename(columns={'start': 'len'})
    karyotype_df = karyotype_df[['id','label','len','color']]
    karyotype_df.to_csv(directory+"/karyotype.csv",index=False,sep='\t')
    karyotype_dict_list = karyotype_df.to_dict('records')

    data_summary_filtered_md_template = 'Selected strains'
    data_summary_filtered_md = data_summary_filtered_md_template.format(len(df))


    
    return df,df_metadata,df_ANI,merged_with_positions,list_species,list_continent,list_organisms,karyotype_dict_list,dict_list_gene_plus,dict_list_gene_minus,df_matrix_init


###############################################
# return list of the same combination as a cluster given as argument
###############################################
def get_combination(cluster,pathname,list_of_strains):
    
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path


    df = pd.read_csv(directory+'/1.Orthologs_Cluster.2.txt',sep='\t')

    # convert cluster identifiers into string for filtering
    df = df.astype({'ClutserID': str})
    mini_df = df.loc[df['ClutserID'] == str(cluster)]
    
    # generate a new dataframe from a list of list
    list_of_list = []
    nb_presence = 0
    specific_to = []

    combination = []
    combination_opposite = []
    for item in mini_df.columns:
        
        if item != 'ClutserID' and item in list_of_strains:
            
            genes = mini_df[item]
            keep = True

            
            for gene in genes:
                if gene == 0:
                    combination.append("0")
                    combination_opposite.append("1")
                    keep = False
            if keep:
                list_genes = ','.join(map(str,genes)) 
                list = [cluster,item,list_genes]
                list_of_list.append(list)
                combination.append("1")
                combination_opposite.append("0")
                nb_presence+=1
                specific_to.append(str(item))
    sep = ""
    combinaison = sep.join(combination)
    combinaison_opposite = sep.join(combination_opposite)
    return specific_to,combinaison,combinaison_opposite

# Utility: create a session code for a project (admin)
def generate_session_code_for_project(project_id, hours_valid=24):
    code = uuid.uuid4().hex[:8].upper()
    expires = (datetime.now() + pd.to_timedelta(hours_valid, unit='h')).isoformat()
    execute_db("UPDATE projects SET session_code=?, session_expiration=? WHERE id=?", (code, expires, project_id))
    return code, expires

# Optional small admin Flask route to create a session code quickly (protected by basic login in this demo)
@server.route("/admin/generate_session/<int:project_id>")
@login_required
def admin_generate_session(project_id):
    # only owner or superuser allowed in prod — here any logged user can create for demo
    code, exp = generate_session_code_for_project(project_id, hours_valid=24)
    return f"Code: {code} (exp: {exp}) — URL: /?session={code}"

@server.route("/cgi-bin/<path:anything>")
def redirect_all_cgi(anything):
    return redirect("/", code=301)


def is_string_without_special_character(valeur):
    return isinstance(valeur, str) and re.fullmatch(r"[a-zA-Z0-9_-]+", valeur) is not None

def is_stringlist_without_special_character(valeur):
    return isinstance(valeur, str) and re.fullmatch(r"[a-zA-Z0-9, _-]+", valeur) is not None

def is_bed(valeur: str) -> bool:
    if not isinstance(valeur, str):
        return False

    # Découpe par tab ou espaces multiples
    champs = re.split(r"\s+", valeur.strip())

    # BED = au moins 3 colonnes
    if len(champs) < 3:
        return False

    chrom, start, end = champs[0], champs[1], champs[2]

    # chromosome valide (chr1, chrX, chrM, etc.)
    if not re.fullmatch(r"chr([1-9][0-9]?|X|Y|M)", chrom):
        return False

    # start / end entiers
    try:
        start = int(start)
        end = int(end)
    except ValueError:
        return False

    # règles BED
    if start < 0 or end < 0:
        return False
    if end <= start:
        return False

    return True

def parse_vcf(vcf_file, max_variants=2000, samples_subset=None):
    """
    Parse minimal VCF to extract GT matrix.
    - VCF file path
    - max_variants: stop after this many variants (to keep la mémoire raisonnable)
    - samples_subset: optional list of sample names to keep (None => all)
    Returns: DataFrame (variants rows, samples columns), index=CHROM:POS:ID or CHROM:POS
    """
    samples = []
    header_re = re.compile(r'^#CHROM')
    gt_index = None
    rows = []
    variant_ids = []
    
    with open(vcf_file, 'r') as file:
        # only the header and the first max_variants variants are read (the VCF of large
        # pangenomes has millions of variants)
        lines = []
        nb_variants_read = 0
        for line in file:
            lines.append(line)
            if not line.startswith('#'):
                nb_variants_read += 1
                if nb_variants_read > max_variants:
                    break

        for line in lines:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                cols = line.strip().split('\t')
                samples = cols[9:]
                if samples_subset is not None:
                    # keep only those present in samples
                    samples = [s for s in samples if s in samples_subset]
                continue
            if line.startswith('#') or line.strip() == '':
                continue

            parts = line.strip().split('\t')
            chrom, pos, vid, ref, alt, qual, filt, info, fmt = parts[:9]
            sample_fields = parts[9:]

            # find GT index in FORMAT
            fmt_keys = fmt.split(':')
            if gt_index is None:
                try:
                    gt_index = fmt_keys.index('GT')
                except ValueError:
                    gt_index = None

            # convert each sample's GT to numeric
            gts = []
            sample_names = parts[9:]  # values
            # iterate original sample names to maintain order and drop if not in subset
            original_sample_names = samples if samples else None

            for i, s_val in enumerate(parts[9:]):
                if samples_subset is not None:
                    # Need original sample name for position i
                    orig_name = None
                    # hack: when header parsed we saved 'samples' as subsetted; to map indices we need full header
                    # To avoid complexity, we assume we only subset by names existing earlier: use placeholder mapping:
                    # Simpler design: we will re-parse header to keep full_sample_names for correct mapping.
                    pass

            # Simpler approach: we will rework to store full sample names when parsing header.
            break

        # -- REWRITE using a single-pass with stored full sample list --
        
        full_samples = []
        gt_index = None
        rows = []
        variant_ids = []
        for line in lines:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                cols = line.strip().split('\t')
                full_samples = cols[9:]
                # build index map from full samples to kept samples
                if samples_subset is not None:
                    keep_mask = [s in samples_subset for s in full_samples]
                    kept_sample_names = [s for s, keep in zip(full_samples, keep_mask) if keep]
                else:
                    keep_mask = [True] * len(full_samples)
                    kept_sample_names = full_samples[:]
                try:
                    # find GT index in format
                    # we'll set per-line (safe) but usually same
                    pass
                except Exception:
                    pass
                continue
            if line.startswith('#') or line.strip() == '':
                continue

            parts = line.strip().split('\t')
            chrom, pos, vid, ref, alt, qual, filt, info, fmt = parts[:9]
            sample_values = parts[9:]

            fmt_keys = fmt.split(':')
            if 'GT' in fmt_keys:
                gt_index = fmt_keys.index('GT')
            else:
                gt_index = None

            # gather GTs for selected samples
            row = []
            for keep, sval in zip(keep_mask, sample_values):
                if not keep:
                    continue
                if gt_index is None:
                    row.append(np.nan)
                    continue
                fields = sval.split(':')
                if gt_index >= len(fields):
                    row.append(np.nan)
                    continue
                gt = fields[gt_index]
                # normalized representation: handle phased/unphased, multiple alleles
                if gt in ('.', './.', '.|.'):
                    row.append(np.nan)
                    continue
                # split on / or |
                alleles = re.split(r'[\/\|]', gt)
                # if any allele is '.' -> missing
                if any(a == '.' or a == '' for a in alleles):
                    row.append(np.nan)
                    continue
                try:
                    al_nums = [int(a) for a in alleles]
                except ValueError:
                    row.append(np.nan)
                    continue
                # simple coding: count of alt alleles (works for biallelic)
                alt_count = sum(1 for a in al_nums if a != 0)
                row.append(alt_count)
            # index label
            label = vid if vid != '.' and vid != '' else f"{chrom}:{pos}"
            variant_ids.append(f"{chrom}:{pos}")
            rows.append(row)
            if len(rows) >= max_variants:
                break
    df = pd.DataFrame(rows, index=variant_ids, columns=kept_sample_names)
    
    # reorder columns to match samples_subset if provided
    cols = df.columns.to_list()
    # keep columns if present in VCF (remove reference)
    samples_subset = [x for x in samples_subset if x in cols]
    df_ordered = df[samples_subset]
    
    return df_ordered


def _ani_project_directory(proj_title):
    """Directory of the project (same logic as the other callbacks)."""
    if not proj_title:
        return None
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    return row[0] if row else conf["session_dir"] + "/" + proj_title


@app.callback(
    Output("download-ani-matrix", "data"),
    Input("download_ani_matrix_btn", "n_clicks"),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_ani_matrix(n, proj_title):
    """Download the full ANI matrix (fastANI output, tab-separated text)."""
    directory = _ani_project_directory(proj_title)
    f = directory + "/fastani.out.matrix.complete.xls" if directory else None
    if not f or not os.path.exists(f) or os.path.getsize(f) == 0:
        logger.warning("ANI download: matrix file not found for project %s", proj_title)
        raise PreventUpdate
    return dcc.send_file(f, filename="ANI_matrix.tsv")


@app.callback(
    Output("download-ani-pairwise", "data"),
    Input("download_ani_pairwise_btn", "n_clicks"),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_ani_pairwise(n, proj_title):
    """Download pairwise ANI values as text.
    Uses the raw fastANI output (fastani.out) when present, otherwise
    converts the ANI matrix into a 3-column table (Genome1, Genome2, ANI)."""
    directory = _ani_project_directory(proj_title)
    if not directory:
        raise PreventUpdate
    raw = directory + "/fastani.out"
    if os.path.exists(raw) and os.path.getsize(raw) > 0:
        return dcc.send_file(raw, filename="fastANI_output.txt")
    f = directory + "/fastani.out.matrix.complete.xls"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        logger.warning("ANI download: no ANI output found for project %s", proj_title)
        raise PreventUpdate
    try:
        df = pd.read_csv(f, sep="\t")
        df["Genomes"] = df["Genomes"].astype(str)
        df = df.drop_duplicates(subset="Genomes").set_index("Genomes")
        df.index.name = "Genome1"
        long = df.stack().reset_index()
        long.columns = ["Genome1", "Genome2", "ANI"]
        long = long[long["Genome1"] != long["Genome2"].astype(str)]
    except Exception as e:
        logger.warning("ANI download: could not convert ANI matrix (%s)", e)
        raise PreventUpdate
    return dcc.send_data_frame(long.to_csv, "ANI_pairwise.tsv", sep="\t", index=False)


def build_ani_clustered_heatmap(df_ani, height=1200, width=1700):
    """Clustered heatmap of an ANI matrix (UPGMA on 100 - ANI), with:
       - the column dendrogram on top, the row dendrogram on the left,
       - the genome names on the left of the heatmap, facing the row dendrogram,
       - the genome names below the heatmap, the color legend on the right."""
    from scipy.cluster.hierarchy import linkage, dendrogram
    from scipy.spatial.distance import squareform

    names = [str(n) for n in df_ani.index]
    n = len(names)
    if n < 2:
        fig = go.Figure()
        fig.update_layout(title="At least 2 genomes are needed to display the ANI matrix")
        return fig

    m = df_ani.apply(pd.to_numeric, errors="coerce").values.astype(float)
    m = np.where(np.isnan(m), np.nanmin(m) if not np.all(np.isnan(m)) else 0, m)
    m = (m + m.T) / 2.0                         # fastANI is not strictly symmetric
    dist = np.clip(100.0 - m, 0, None)
    np.fill_diagonal(dist, 0)
    Z = linkage(squareform(dist, checks=False), method="average")
    dendro = dendrogram(Z, no_plot=True, labels=names)
    order = dendro["leaves"]                    # same order for rows and columns
    ordered_names = [names[i] for i in order]
    m_ordered = m[np.ix_(order, order)]
    positions = [10 * i + 5 for i in range(n)]   # leaf positions used by scipy
    axis_range = [0, 10 * n]

    # room for the labels, estimated from the width of the characters (pixels -> fraction of the
    # figure width), so that the longest label touches the row dendrogram
    font_size = 10 if n <= 60 else 8

    def text_px(t):
        w = 0.0
        for ch in str(t):
            if ch in "il.,:;|!'1jtfI()[] ":
                w += 0.30
            elif ch in "mwMW@%":
                w += 0.85
            elif ch.isupper() or ch in "_-=+#&":
                w += 0.65
            else:
                w += 0.55
        return w * font_size

    label_px = min(500, int(max(text_px(t) for t in names)) + 8)
    x_label_px = label_px + 10
    plot_width_px = width - 40 - 120              # minus left / right margins
    gap = min(0.45, label_px / max(plot_width_px, 1))

    fig = make_subplots(
        rows=2, cols=2,
        column_widths=[0.15, 0.85], row_heights=[0.15, 0.85],
        horizontal_spacing=gap, vertical_spacing=0,
        shared_xaxes="columns", shared_yaxes="rows",
    )

    line = dict(color="#444", width=1.5)
    # column dendrogram (top right)
    for xs, ys in zip(dendro["icoord"], dendro["dcoord"]):
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=line, hoverinfo="skip", showlegend=False),
                      row=1, col=2)
    # row dendrogram (bottom left), root on the left
    for xs, ys in zip(dendro["icoord"], dendro["dcoord"]):
        fig.add_trace(go.Scatter(x=[-y for y in ys], y=xs, mode="lines", line=line, hoverinfo="skip",
                                 showlegend=False), row=2, col=1)

    # heatmap
    hover = [[f"{ordered_names[i]}<br>{ordered_names[j]}<br>ANI: {m_ordered[i, j]:.2f}%" for j in range(n)]
             for i in range(n)]
    fig.add_trace(go.Heatmap(
        z=m_ordered, x=positions, y=positions,
        text=hover, hoverinfo="text",
        colorscale=[[0.0, "yellow"], [1.0, "red"]],
        colorbar=dict(title="ANI (%)", x=1.01, len=0.85, y=0.425, yanchor="middle"),
    ), row=2, col=2)

    tick_font = dict(size=font_size)
    # dendrograms glued to the heatmap: no padding between the leaves (height 0) and the heatmap
    max_height = max(max(d) for d in dendro["dcoord"]) or 1
    fig.update_xaxes(range=axis_range, showticklabels=False, showgrid=False, zeroline=False, row=1, col=2)
    fig.update_yaxes(range=[0, max_height * 1.02], showticklabels=False, showgrid=False, zeroline=False, row=1, col=2)
    fig.update_xaxes(range=[-max_height * 1.02, 0], showticklabels=False, showgrid=False, zeroline=False, row=2, col=1)
    fig.update_yaxes(range=axis_range, showticklabels=False, showgrid=False, zeroline=False, row=2, col=1)
    # genome names: on the left of the heatmap (facing the row dendrogram) and below it
    fig.update_yaxes(range=axis_range, tickmode="array", tickvals=positions, ticktext=ordered_names,
                     side="left", showticklabels=True, tickfont=tick_font, ticks="", ticklen=0,
                     showgrid=False, zeroline=False,
                     row=2, col=2)
    fig.update_xaxes(range=axis_range, tickmode="array", tickvals=positions, ticktext=ordered_names,
                     tickangle=-90, showticklabels=True, tickfont=tick_font, ticks="", ticklen=0,
                     showgrid=False, zeroline=False,
                     row=2, col=2)
    fig.update_layout(
        height=height, width=width,
        margin=dict(l=40, r=120, t=60, b=x_label_px),   # r: room for the color legend
        plot_bgcolor="white",
        title="Average Nucleotide Identity (ANI) between genomes, UPGMA clustering",
    )
    return fig


def generate_tree_html(newick, df_metadata, colorizing, html_file, color_map=None):

    concat_for_hash = ""
    df_metadata = df_metadata.copy()
    if colorizing not in df_metadata.columns and colorizing == "Population as defined by sNMF" and "Assigned_to_pop" in df_metadata.columns:
        colorizing = "Assigned_to_pop"
    if colorizing not in df_metadata.columns:
        df_metadata[colorizing] = None
    if colorizing == "Country":
        df_metadata[colorizing] = df_metadata[colorizing].map(clean_country)
    if color_map is None:
        if colorizing == "Assigned_to_pop":
            color_map = population_color_map(df_metadata[colorizing])
        else:
            color_map = category_color_map(df_metadata[colorizing])
    dict_colors = {str(k): v for k, v in color_map.items()}

    legend = ""
    legend += "<style>"
    legend += ".legend div{display:flex;align-items:center;margin:4px 0}"
    legend += ".legend span{width:16px;height:16px;margin-right:6px}"
    legend += "</style>"
    legend += "<div class=\"legend\">"
    present = sorted({str(v) for v in df_metadata[colorizing] if not is_missing_category(v)}, key=natural_key)
    for country in present:
        col = dict_colors.get(country, "black")
        legend = legend + "<div><span style=\"background:" + str(col) + "\"></span>" + str(country) + "</div>"
    legend += "</div>"

    dprint(dict_colors)

    for index, row in df_metadata.iterrows():
        color = "black"
        dprint(str(row[colorizing]))
        if str(row[colorizing]) in dict_colors:
            color = dict_colors[str(row[colorizing])]
        concat_for_hash = concat_for_hash + "hash_colors['" + str(row['Strain name']) + "'] = '" + color + "';\n"

    dprint(concat_for_hash)


    # remove last caracter
    newick = newick.rstrip(newick[-1])
    f = open(html_file, "w")
    template = open('assets/tree.html', 'r')
    for line in template:
        if re.search(r"NEWICK_TREE", line):
            f.write("var test_string = \""+newick+";\"\n")
        elif re.search(r"WEB_URL",line):
            f.write("<script src='"+ WEB_URL +"/assets/phylotree.js'></script>")
        elif re.search(r"HASH_COLORS", line):
            f.write(concat_for_hash+"\n")
        elif re.search(r"LEGEND", line):
            f.write(legend+"\n")
        else:
            f.write(line)
    template.close()
    f.close()

@app.callback(
    Output("download-dataframe", "data"),
    Input("btn-download", "n_clicks"),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,pathname):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path
    df = pd.read_csv(directory+'/export_mlva.tsv',sep='\t')
    return dcc.send_data_frame(df.to_csv, "matrix.csv")

@app.callback(
    Output("download-dataframe2", "data"),
    Input("download_table", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path
    df = pd.read_csv(tmp_dir+ "/"+str(session)+".merged_with_cog_final.csv",sep='\t')
    return dcc.send_data_frame(df.to_csv, "PAV_matrix.xls",sep='\t')

@app.callback(
    Output("download-dataframe4", "data"),
    Input("download_table_selected_clusters", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path
    df = pd.read_csv(tmp_dir+ "/"+str(session)+".selected_clusters.csv",sep='\t')
    return dcc.send_data_frame(df.to_csv, "selected_clusters.xls",sep='\t')


@app.callback(
    Output("download-dataframe3", "data"),
    Input("download_table_geneid", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path
    df = pd.read_csv(directory+ "/1.Orthologs_Cluster.txt",sep='\t')
    return dcc.send_data_frame(df.to_csv, "original_matrix.xls",sep='\t')



@app.callback(
    Output("download-dataframe5", "data"),
    Input("download_table_assignation", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    
    df = pd.read_csv(tmp_dir+ "/"+str(session)+".clusters.tsv",sep='\t')
    return dcc.send_data_frame(df.to_csv, "assignation.xls",sep='\t')

@app.callback(
    Output("download-dataframe6", "data"),
    Input("download_table_pav_segments", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname,reference):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    
    df = pd.read_csv(tmp_dir+ "/"+str(session)+ "." + reference + ".segments.node_pav.binary.csv")
    return dcc.send_data_frame(df.to_csv, "pav_segments.xls",sep='\t')

@app.callback(
    Output("download-dataframe7", "data"),
    Input("download_table_selection", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname,reference):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    
    df = pd.read_csv(tmp_dir+ "/"+str(session)+ ".selected_clusters.csv")
    return dcc.send_data_frame(df.to_csv, "selected_clusters.xls",sep='\t')

@app.callback(
    Output("download-dataframe8", "data"),
    Input("download_table_selection_opposite", "n_clicks"),
    State("current_session", 'value'),
    State('projets', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def download_matrix(n,session,pathname,reference):
    directory = ""
    if not pathname:
        return "No project."
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    
    df = pd.read_csv(tmp_dir+ "/"+str(session)+ ".selected_clusters_opposite.csv")
    return dcc.send_data_frame(df.to_csv, "selected_clusters_opposite.xls",sep='\t')


@app.callback(
    Output("table_coregenes", 'rowData', allow_duplicate=True),
    Output("nb_of_selected_clusters", 'children', allow_duplicate=True),
    Output("table_accessory", 'rowData', allow_duplicate=True),
    Output("nb_of_selected_clusters2", 'children', allow_duplicate=True),
    Output("my-dashbio-default-circos", "layout", allow_duplicate=True),
    Output("my-dashbio-default-circos", "tracks", allow_duplicate=True),
    Output("circos_legend", 'children', allow_duplicate=True),
    Output("circos_legend2", 'children', allow_duplicate=True),
    Input("graph_upset","clickData"),
    Input("graph_singletons","clickData"),
    State("current_session", 'value'),
    State("my-dashbio-default-circos", "layout"),
    State("my-dashbio-default-circos", "id"),
    prevent_initial_call=True
)
def show_cluster_with_combination(click_upset,click_singletons,session,current_layout,current_tracks):
    current_tracks = _genes_circos_tracks_from_server(session)

    # click on the upset plot or on the barplot of singletons per genome (Statistics view):
    # both carry the PAV combination (string of 0/1 in the column order of df_upset.csv)
    click = click_singletons if ctx.triggered_id == "graph_singletons" else click_upset
    if click is None:
        raise PreventUpdate

    upset_file = tmp_dir + "/" + str(session) + ".df_upset.csv"
    if not os.path.exists(upset_file):
        raise PreventUpdate

    df_upset = pd.read_csv(upset_file, index_col=0)
    df2 = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)

    combination = list(map(int, click["points"][0]["customdata"][0]))
    combination_opposite = [1 - b for b in combination]

    # clusters matching the clicked pattern
    mask = pd.Series(combination, index=df_upset.columns)
    selected = (df_upset == mask).all(axis=1)
    df_selected = df2[selected]
    df_selected.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters.csv")
    _set_default_gene_selection(session, False)
    dictionary_selected = gene_table_records(df_selected)

    # clusters matching the opposite (inverse) pattern
    mask_opposite = pd.Series(combination_opposite, index=df_upset.columns)
    selected_opposite = (df_upset == mask_opposite).all(axis=1)
    df_selected_opposite = df2[selected_opposite]
    df_selected_opposite.to_csv(tmp_dir + "/" + str(session) + ".selected_clusters_opposite.csv")
    dictionary_selected_opposite = gene_table_records(df_selected_opposite)

    ##########################################
    # update circos (meme principe que le clic sur la heatmap :
    # rouge = pattern selectionne, violet = pattern oppose)
    ##########################################
    df_merged_with_positions = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv", index_col=0)

    merged_with_positions = pd.merge(df_selected, df_merged_with_positions, left_on='ClutserID', right_on='name')
    merged_with_positions = merged_with_positions[['name', 'block_id', 'start', 'end', 'color', 'Strand']]
    current_tracks[2].update(data=merged_with_positions.to_dict('records'), type="HIGHLIGHT", config=highlight_config3)

    merged_with_positions = pd.merge(df_selected_opposite, df_merged_with_positions, left_on='ClutserID', right_on='name')
    merged_with_positions = merged_with_positions[['name', 'block_id', 'start', 'end', 'color', 'Strand']]
    current_tracks[3].update(data=merged_with_positions.to_dict('records'), type="HIGHLIGHT", config=highlight_config4)

    return (
        dictionary_selected,
        "Clusters respecting PAV pattern: " + str(len(dictionary_selected)) + " clusters",
        dictionary_selected_opposite,
        "Clusters respecting opposite PAV pattern: " + str(len(dictionary_selected_opposite)) + " clusters",
        *_genes_circos_display(session, current_layout, current_tracks),
        ["Clusters respecting opposite PAV pattern"],
        ["Clusters respecting PAV pattern"],
    )

@app.callback(
    Output('graph_singletons', 'figure'),
    Input('display_type', 'value'),
    Input('current_session', 'value'),
    prevent_initial_call=True
)
def update_singletons_barplot(display_type, session):
    """Barplot of the number of singletons (clusters present in only one genome) per genome.
    Computed only when the Statistics view is displayed, from df_upset.csv (written by the main
    update), so it does not slow down the main update."""
    if display_type != 'Statistics' or not session or not validate_session_id(session):
        raise PreventUpdate
    upset_file = tmp_dir + "/" + str(session) + ".df_upset.csv"
    if not os.path.exists(upset_file):
        raise PreventUpdate
    df_upset = pd.read_csv(upset_file, index_col=0)
    genomes = list(df_upset.columns)
    presence = df_upset.values > 0
    singletons = presence[presence.sum(axis=1) == 1]
    counts = singletons.sum(axis=0)

    df_bar = pd.DataFrame({"Genome": genomes, "Singletons": counts})
    # PAV combination "present only in this genome" (same format as the upset plot customdata)
    df_bar["combination"] = ["".join("1" if j == i else "0" for j in range(len(genomes))) for i in range(len(genomes))]
    df_bar = df_bar.sort_values("Singletons", ascending=False)

    fig = go.Figure(go.Bar(
        x=df_bar["Genome"], y=df_bar["Singletons"],
        customdata=df_bar[["combination"]].values,
        marker_color="#8B5CF6",
        hovertemplate="%{x}: %{y} singletons<br>(click to select them)<extra></extra>",
    ))
    fig.update_layout(
        title="Number of singletons (strain-specific clusters) per genome - click on a bar to select them",
        xaxis_title="Genome", yaxis_title="Number of singleton clusters",
        xaxis_tickangle=-45, clickmode="event",
    )
    return fig


def compute_map_bounds(lats, lons, min_span=10):
    """Bounds [[south, west], [north, east]] enclosing all points, used by the map to adjust its
    view on the countries: a box of at least min_span degrees (country scale) when the points are
    in a single country / region, up to a world view when they are spread over the globe."""
    lats = [float(x) for x in lats if x is not None and not pd.isna(x)]
    lons = [float(x) for x in lons if x is not None and not pd.isna(x)]
    if not lats or not lons:
        return [[-60, -170], [75, 170]]
    south, north = min(lats), max(lats)
    west, east = min(lons), max(lons)
    if north - south < min_span:
        mid = (north + south) / 2
        south, north = mid - min_span / 2, mid + min_span / 2
    if east - west < min_span:
        mid = (east + west) / 2
        west, east = mid - min_span / 2, mid + min_span / 2
    return [[max(south, -85), max(west, -180)], [min(north, 85), min(east, 180)]]


@app.callback(
    Output("country-markers", "children"),
    Output("map_of_samples", "bounds"),
    Input('metadata_table','selectedRows'),
    Input('map_location_mode', 'value'),
    State('metadata_table','rowData'),
)
def update_markers(value, mode, row_data):
    """One marker per country (mode 'country') or per GPS location (mode 'gps', genomes without
    coordinates at the centre of their country, blue outline): size = number of selected genomes,
    grey when none is selected. Clicking a marker deselects (or selects again) all its genomes."""
    rows = row_data or value or []
    if not rows:
        return [], no_update
    mode = mode or MAP_MODE_COUNTRY
    selected = {str(r.get("Strain name")) for r in (value or [])}
    groups = {}
    for r in rows:
        loc = map_location(r, mode)
        if not loc:
            continue
        key, label, lat, lon, exact = loc
        g = groups.setdefault(key, {"label": label, "lat": lat, "lon": lon, "exact": exact, "total": 0, "count": 0})
        g["total"] += 1
        if str(r.get("Strain name")) in selected:
            g["count"] += 1
    if not groups:
        return [], no_update
    max_strains = max(max(g["total"] for g in groups.values()), 1)

    markers = []
    for key, g in groups.items():
        n_sel, total = g["count"], g["total"]
        radius = 5 + 20 * (max(n_sel, 1) / max_strains) ** 0.5
        action = "deselect" if n_sel else "select"
        markers.append(
            dl.CircleMarker(
                # the state is part of the id: the marker is re-created (and its color updated) when it changes
                id={"type": "country-marker", "index": f"{key}|{1 if n_sel else 0}"},
                center=[g["lat"], g["lon"]],
                radius=radius if n_sel else 5,
                children=[dl.Tooltip(f"{g['label']}: {n_sel} / {total} genomes selected (click to {action} them)")],
                color="black" if g["exact"] else "#1f77b4",
                fillColor="red" if n_sel else "#bbbbbb",
                fillOpacity=0.7 if n_sel else 0.5,
                weight=1 if g["exact"] else 3,
            )
        )
    return markers, compute_map_bounds([g["lat"] for g in groups.values()], [g["lon"] for g in groups.values()])


@app.callback(
    Output("metadata_table", "selectedRows", allow_duplicate=True),
    Input({"type": "country-marker", "index": ALL}, "n_clicks"),
    State("metadata_table", "selectedRows"),
    State("metadata_table", "rowData"),
    State("map_location_mode", "value"),
    prevent_initial_call=True
)
def toggle_country_genomes(n_clicks, selected_rows, row_data, mode=None):
    """Click on a marker of the map (country or GPS location): deselect all its genomes
    (or select them if none is selected)."""
    trig = ctx.triggered_id
    if not trig or not ctx.triggered or not ctx.triggered[0].get("value"):
        raise PreventUpdate   # markers re-created (n_clicks = None)
    key = str(trig["index"]).rsplit("|", 1)[0]
    mode = mode or MAP_MODE_COUNTRY
    row_data = row_data or []
    in_country = {str(r.get("Strain name")) for r in row_data
                  if (map_location(r, mode) or (None,))[0] == key}
    selected = {str(r.get("Strain name")) for r in (selected_rows or [])}
    if selected & in_country:
        new_selected = selected - in_country
    else:
        new_selected = selected | in_country
    return [r for r in row_data if str(r.get("Strain name")) in new_selected]


# Dimensions (en pixels) de l'upset plot, voir _compact_upset_layout
UPSET_BAR_HEIGHT = 220        # barplot "Intersection Size"
UPSET_SET_SIZE_WIDTH = 130    # barplot "Set Size"
UPSET_COLUMN_WIDTH = 38       # largeur d'une intersection
UPSET_MIN_MATRIX_WIDTH = 450


def _upset_row_height(nb_genomes):
    """Hauteur (px) d'une ligne de points : genereuse pour peu de genomes,
    plus serree au-dela, sans descendre sous une taille de nom lisible."""
    for max_genomes, row_height in ((10, 30), (20, 26), (40, 22), (80, 18)):
        if nb_genomes <= max_genomes:
            return row_height
    return 15


def _compact_upset_layout(fig, df_binary):
    """Recale les 3 panneaux de l'upset plot en pixels. plotly_upset repartit
    l'espace en fractions fixes (la moitie de la largeur pour "Set Size", une
    matrice de points ecrasee quand il y a beaucoup de genomes) : ici la hauteur
    de la figure suit le nombre de genomes, le reste garde une taille fixe.
    Axes : x2/y2 = intersections, x3/y3 = set size, x4/y4 = matrice de points."""
    names = [str(c) for c in df_binary.columns]
    nb_genomes = max(1, len(names))
    row_height = _upset_row_height(nb_genomes)
    font_size = min(13, row_height - 4)
    marker_size = min(15, round(row_height * 0.6))

    intersections = [t for t in fig.data if t.type == "bar" and t.xaxis == "x2"]
    set_sizes = [t for t in fig.data if t.type == "bar" and t.xaxis == "x3"]
    nb_columns = max([len(t.x) for t in intersections] or [1])
    max_intersection = max([int(max(t.y)) for t in intersections if len(t.y)] or [1]) or 1
    max_set_size = max([int(max(t.x)) for t in set_sizes if len(t.x)] or [1]) or 1

    # largeurs
    names_width = max(75, int(max(len(n) for n in names or [""]) * font_size * 0.6) + 20)
    matrix_width = max(UPSET_MIN_MATRIX_WIDTH, nb_columns * UPSET_COLUMN_WIDTH)
    margin_left, margin_right = 30 + 8 * len(str(max_set_size)), 30
    plot_width = UPSET_SET_SIZE_WIDTH + names_width + matrix_width
    x_split = UPSET_SET_SIZE_WIDTH / plot_width
    x_matrix = (UPSET_SET_SIZE_WIDTH + names_width) / plot_width

    # hauteurs
    gap, margin_top, margin_bottom = 15, 70, 25
    matrix_height = nb_genomes * row_height
    plot_height = UPSET_BAR_HEIGHT + gap + matrix_height
    y_matrix = matrix_height / plot_height
    y_bars = (matrix_height + gap) / plot_height

    # place au-dessus de la plus haute barre pour sa valeur, ecrite verticalement
    label_height = 8 * len(str(max_intersection)) + 12
    y_max = max_intersection * UPSET_BAR_HEIGHT / (UPSET_BAR_HEIGHT - label_height)

    fig.update_layout(
        width=margin_left + plot_width + margin_right,
        height=margin_top + plot_height + margin_bottom,
        margin=dict(l=margin_left, r=margin_right, t=margin_top, b=margin_bottom),
        title=dict(x=0, xref="container", xanchor="left", y=1, yref="container", yanchor="top",
                   pad=dict(l=20, t=20), font_size=16),
        xaxis2=dict(domain=[x_matrix, 1]),
        xaxis4=dict(domain=[x_matrix, 1], range=[-0.5, nb_columns - 0.5]),
        yaxis2=dict(domain=[y_bars, 1], range=[0, y_max], nticks=6),
        xaxis3=dict(domain=[0, x_split], autorange=False, range=[max_set_size, 0], nticks=4,
                    tickfont_size=10),
        yaxis3=dict(domain=[0, y_matrix], autorange=False, range=[nb_genomes - 0.5, -0.5]),
        yaxis4=dict(domain=[0, y_matrix], autorange=False, range=[nb_genomes - 0.5, -0.5],
                    tickmode="array", tickvals=list(range(nb_genomes)), ticktext=names,
                    tickfont_size=font_size, automargin=False),
    )
    fig.update_traces(marker_size=marker_size, selector=dict(type="scatter", mode="markers"))
    for trace in set_sizes:
        trace.update(textfont_size=min(11, font_size), width=0.75)
    return fig


def build_upset_plot(df_binary, title,feature):
    """Construit un upset plot a partir d'une matrice binaire (0/1) dont les
    colonnes sont les souches/genomes. Fonction commune, utilisee a la fois
    pour l'upset plot des genes et celui des segments (pangenome graph)."""
    upset_plot = plotly_upset.plotting.plot_upset(
        dataframes=[df_binary],
        exclude_zeros=True,
        sorted_x=None,
        sorted_y=None,
        max_intersections=30,
        legendgroups=[feature],
        marker_size=11,
    )
    upset_plot.update_layout(title_text=title)
    return _compact_upset_layout(upset_plot, df_binary)


def build_geo_pie_clusters(session, clusters_path=None, map_id="geo_pie_clusters_map",
                           df_clusters=None, group_color_map=None, group_word="cluster", location_mode=None):
    """Carte Leaflet (comme celle du haut de page) avec, pour chaque pays,
    un camembert (mini pie chart en CSS, sous forme d'icone HTML) montrant
    la proportion des clusters (HierarchicalClustering) parmi les souches
    de ce pays. Le diametre du camembert est proportionnel (en surface)
    au nombre de souches presentes dans le pays.
    Reutilisee pour les populations sNMF : df_clusters (colonnes strain /
    HierarchicalClustering) passe directement, group_color_map = fonction
    de couleurs (category_color_map par defaut), group_word = libelle."""

    metadata_path = tmp_dir + "/" + str(session) + ".df_metadata3.csv"
    if clusters_path is None:
        clusters_path = tmp_dir + "/" + str(session) + ".clusters.tsv"

    if not os.path.exists(metadata_path) or (df_clusters is None and not os.path.exists(clusters_path)):
        return html.Div("No data available yet.", style={"padding": "20px"})

    df_metadata = fix_metadata_years(pd.read_csv(metadata_path))
    if df_clusters is None:
        df_clusters = pd.read_csv(clusters_path, sep="\t")

    if location_mode is None:
        location_mode = MAP_MODE_GPS if has_gps_coordinates(df_metadata.to_dict("records")) else MAP_MODE_COUNTRY
    if "Country" not in df_metadata.columns and not (location_mode == MAP_MODE_GPS and has_gps_coordinates(df_metadata.to_dict("records"))):
        return html.Div("No 'Country' column found in metadata.", style={"padding": "20px"})

    df_merged = pd.merge(df_metadata, df_clusters, how="inner", left_on="Strain name", right_on="strain")
    df_merged = df_merged.dropna(subset=["HierarchicalClustering"])

    if df_merged.empty:
        return html.Div("No data available yet.", style={"padding": "20px"})

    df_merged["HierarchicalClustering"] = df_merged["HierarchicalClustering"].astype(str)
    all_clusters = sorted(df_merged["HierarchicalClustering"].unique(), key=natural_key)
    cluster_colors = (group_color_map or category_color_map)(all_clusters)

    # location of each genome: GPS coordinates or country (choice of the project page map)
    locations = [map_location(r, location_mode) for r in df_merged.to_dict("records")]
    df_merged = df_merged.assign(
        _loc_key=[l[0] if l else None for l in locations],
        _loc_label=[l[1] if l else None for l in locations],
        _loc_lat=[l[2] if l else None for l in locations],
        _loc_lon=[l[3] if l else None for l in locations],
    ).dropna(subset=["_loc_key"])
    counts_per_country = (df_merged.groupby(["_loc_key", "HierarchicalClustering"]).size()
                          .reset_index(name="n").rename(columns={"_loc_key": "Country"}))
    totals_per_country = (df_merged.groupby("_loc_key")
                          .agg(total=("_loc_key", "size"), label=("_loc_label", "first"),
                               lat=("_loc_lat", "first"), lon=("_loc_lon", "first"))
                          .reset_index().rename(columns={"_loc_key": "Country"}))
    if totals_per_country.empty:
        return html.Div("Could not locate any of the countries found in the metadata.", style={"padding": "20px"})

    max_total = totals_per_country["total"].max()
    #size_min, size_max = 24, 70
    size_min, size_max = 20, 60

    markers = []
    for _, row in totals_per_country.iterrows():
        country = row["Country"]
        total = row["total"]
        sub = counts_per_country[counts_per_country["Country"] == country]

        # formula to decide
        # option 1
        #size = size_min + (size_max - size_min) * ((total / max_total) ** 0.5)
        #size = size_min + (size_max - size_min) * (total / max_total) ** 0.8

        # option 2
        ratio = total / max_total
        size = size_min + (size_max - size_min) * ratio ** 1.2

        dprint("size")
        dprint(str(size))

        # degrade conique CSS (mini camembert) represantant la proportion des clusters
        segments = []
        cumulative = 0.0
        for _, r in sub.iterrows():
            frac = r["n"] / total
            start_pct = cumulative * 100
            cumulative += frac
            end_pct = cumulative * 100
            color = cluster_colors[r["HierarchicalClustering"]]
            segments.append(f"{color} {start_pct:.2f}% {end_pct:.2f}%")
        gradient = "conic-gradient(" + ", ".join(segments) + ")"

        icon_html = (
            f'<div style="width:{size}px;height:{size}px;border-radius:50%;'
            f'background:{gradient};border:2px solid white;'
            f'box-shadow:0 2px 6px rgba(0,0,0,0.4);"></div>'
        )

        strain_word = "strain" if total == 1 else "strains"
        tooltip_text = str(row.get("label") or country) + ": " + str(total) + " " + strain_word + " - " + ", ".join(
            (group_word + " " if group_word else "") + r["HierarchicalClustering"] + " (" + str(r["n"]) + ")"
            for _, r in sub.iterrows()
        )

        markers.append(
            dl.DivMarker(
                position=[row["lat"], row["lon"]],
                iconOptions=dict(
                    html=icon_html,
                    iconSize=[size, size],
                    className="",
                ),
                children=[dl.Tooltip(tooltip_text)],
            )
        )

    geo_map = dl.Map(
        id=map_id,
        children=[
            dl.TileLayer(),
            dl.LayerGroup(markers, id=map_id + "-markers"),
        ],
        center=[20, 0],
        zoom=2,
        style={"width": "100%", "height": "600px"},
    )

    legend_items = [
        html.Div([
            html.Span(style={
                "display": "inline-block", "width": "12px", "height": "12px",
                "borderRadius": "50%", "backgroundColor": cluster_colors[c],
                "marginRight": "6px",
            }),
            html.Span((group_word.capitalize() + " " if group_word else "") + c, style={"marginRight": "14px", "fontWeight": "600"}),
        ], style={"display": "inline-flex", "alignItems": "center"})
        for c in all_clusters
    ]

    # choice Countries / GPS coordinates also above this map (synchronized with the project map)
    mode_control = ""
    if has_gps_coordinates(df_metadata.to_dict("records")):
        mode_control = html.Div([
            html.Small("Locate genomes by: ", style={"color": "grey", "marginRight": "6px"}),
            dcc.RadioItems(
                id={"type": "pie_map_location_mode", "index": map_id},
                options=[{"label": " Countries", "value": MAP_MODE_COUNTRY},
                         {"label": " GPS coordinates", "value": MAP_MODE_GPS}],
                value=location_mode, inline=True,
                labelStyle={"marginRight": "14px", "fontSize": "0.9em"},
            ),
            html.Small(" (genomes without GPS coordinates: centre of their country)" if location_mode == MAP_MODE_GPS else "",
                       style={"color": "grey"}),
        ], style={"display": "flex", "alignItems": "center", "justifyContent": "center", "marginBottom": "6px"})

    return html.Div([
        mode_control,
        geo_map,
        html.Div(legend_items, style={"marginTop": "10px", "display": "flex", "flexWrap": "wrap", "gap": "4px", "justifyContent": "center"}),
    ])


@app.callback(
    Output("map_location_mode", "value", allow_duplicate=True),
    Input({"type": "pie_map_location_mode", "index": ALL}, "value"),
    State("map_location_mode", "value"),
    prevent_initial_call=True
)
def sync_pie_map_location_mode(values, current):
    """Choice Countries / GPS made above a pie-chart map (genes, segments, SNPs tabs): applied to all
    the maps through the radio buttons of the project map (which redraws every map)."""
    if not ctx.triggered_id or not ctx.triggered:
        raise PreventUpdate
    value = ctx.triggered[0].get("value")
    if value not in (MAP_MODE_COUNTRY, MAP_MODE_GPS) or value == current:
        raise PreventUpdate   # map re-drawn with the current choice
    return value



@app.callback(
    Output('pcoa', 'figure', allow_duplicate=True),
    Output('table_clustering_assignation', 'rowData', allow_duplicate=True),
    Output('iframe-content', 'src', allow_duplicate=True),
    Output('genes-clustering-results', 'style', allow_duplicate=True),
    Output('genes-clustering-header', 'children'),
    Output('run-clustering-genes-status', 'children'),
    Output('genes-cog-results', 'style', allow_duplicate=True),
    Output('genes-pangwas-results', 'style', allow_duplicate=True),
    Input("run-clustering-genes", "n_clicks"),
    Input("recalculate-clustering", "n_clicks"),
    State("table_pangenes-light", "data"),
    State("clustering-method", "value"),
    State("clustering-parameter", "value"),
    State('current_session', 'value'),
    State('colorizing_tree1', 'value'),
    prevent_initial_call=True
)
def update_clustering(n_run, n_recalc, light, method, parameter, session, colorizing_tree):
    v1, r1 = light_table_rows(light)
    return (*_update_clustering_impl(n_run, n_recalc, v1, r1, method, parameter, session, colorizing_tree),
            {'display': 'none'}, {'display': 'none'})


def _update_clustering_impl(n_run, n_recalc, v1, r1, method, parameter, session, colorizing_tree):
    """Hierarchical clustering of the genomes, on demand, based on the genes (rows) currently
    displayed in the selected table, i.e. after the filters applied in the table."""
    if not session or not (n_run or n_recalc):
        raise PreventUpdate
    shown = {'display': 'block', 'paddingLeft': '15px'}
    rows = table_rows(v1, r1)
    label = "filtered pangenes" if r1 and len(rows) < len(r1) else "all pangenes"
    ids = list(dict.fromkeys(str(r.get("ClutserID")) for r in rows if r.get("ClutserID") is not None))

    matrix_file = tmp_dir + "/" + str(session) + ".matrix01.tsv"
    if not ids or not os.path.exists(matrix_file):
        return message_figure("No gene to analyse"), [], "", shown, "No gene in the selected table (check the filters).", ""

    matrix = pd.read_csv(matrix_file, sep="\t", index_col=0)
    matrix.columns = matrix.columns.astype(str)
    cols = [c for c in ids if c in matrix.columns]
    sub = matrix[cols]
    sub = sub.loc[:, (sub.fillna(0) != 0).sum(axis=0) > 0]
    if sub.shape[0] < 3 or sub.shape[1] < 1:
        return message_figure("At least 3 genomes and 1 gene are required"), [], "", shown, \
            f"Clustering not possible: {sub.shape[1]} informative genes x {sub.shape[0]} genomes.", ""
    filtered_file = tmp_dir + "/" + str(session) + ".matrix01.filtered.tsv"
    sub.to_csv(filtered_file, sep="\t")

    method = method or "maxclust"
    if parameter is None:
        parameter = 2 if method == "maxclust" else 0.20
    if method == "maxclust":
        parameter = max(2, min(int(parameter), sub.shape[0]))

    prefix = tmp_dir + "/" + str(session)
    try:
        analyze_pav_matrix(input_file=filtered_file, distance_output=prefix + ".genome_distance.tsv",
                           cluster_output=prefix + ".clusters.tsv", pcoa_output=prefix + ".pcoa_coordinates.tsv",
                           newick_output=prefix + ".pav_jaccard_tree.nwk", pcoa_plot=None,
                           dendrogram_plot=None, cluster_distance_threshold=parameter,  # PDF not used (matplotlib: several s)
                           clustering_method="average", criterion=method,
                           # same method as the PanExplorer workflow (R/heatmap.R): Manhattan distance +
                           # hclust "ward.D"; leaves in the order of the genomes of the PAV matrix
                           r_hclust_method=GENES_TREE_HCLUST_METHOD, tree_metric=GENES_TREE_METRIC,
                           relative_threshold=True)
    except Exception as e:
        return message_figure("Clustering failed"), [], "", shown, f"Clustering failed: {e}", ""

    df_clustering_assignation = pd.read_csv(prefix + ".clusters.tsv", sep="\t")
    table_clustering_assignation = df_clustering_assignation.to_dict('records')

    pcoa = build_colored_pcoa(prefix + ".pcoa_coordinates.tsv", session, colorizing_tree, GENES_ORDINATION_TITLE)

    colorizing_tree = colorizing_tree or "HierarchicalClustering"
    with open(prefix + ".pav_jaccard_tree.nwk") as fp:
        newick = fp.read()
    list_selected = pd.read_csv(prefix + ".selected_genomes.txt", header=None)[0].tolist()
    df_metadata = fix_metadata_years(pd.read_csv(prefix + ".df_metadata3.csv"))
    df_metadata_selected = df_metadata[df_metadata['Strain name'].isin(list_selected)]
    df_metadata_selected2 = pd.merge(df_metadata_selected, df_clustering_assignation, how="right", left_on='Strain name', right_on='strain')
    html_file = "assets/tree." + str(session) + "." + colorizing_tree + ".html"
    generate_tree_html(newick, df_metadata_selected2, colorizing_tree, html_file)

    header = (f"Hierarchical clustering (Manhattan distance, Ward \"{GENES_TREE_HCLUST_METHOD}\", as in the "
              f"PanExplorer workflow) computed on {sub.shape[1]} genes ({label}) x {sub.shape[0]} genomes")
    return pcoa, table_clustering_assignation, html_file + "?t=" + str(int(time_module.time() * 1000)), shown, header, ""




@app.callback(
    Output("clustering-parameter-label", "children"),
    Output("clustering-parameter", "type"),
    Output("clustering-parameter", "value"),
    Output("clustering-parameter", "min"),
    Output("clustering-parameter", "max"),
    Output("clustering-parameter", "step"),
    Output("clustering-parameter-help", "children"),
    Input("clustering-method", "value"),
)
def update_clustering_parameter(method):

    if method == "distance":
        return (
            "Threshold",
            "number",
            0.20,
            0,
            1,
            0.01,
            "Height at which the tree is cut, as a fraction of the tree height (0-1).",
        )

    else:
        return (
            "Number of clusters",
            "number",
            2,
            2,
            None,
            1,
            "Number of clusters to generate.",
        )


@app.callback(
    Output("table_pangwas",'rowData'),
    Output("pangwas_figure","figure"),
    Output("genes-pangwas-results", "style", allow_duplicate=True),
    Output("genes-pangwas-header", "children"),
    Output("pangwas-status", "children"),
    Output('genes-clustering-results', 'style', allow_duplicate=True),
    Output('genes-cog-results', 'style', allow_duplicate=True),
    Input("pangwas","n_clicks"),
    State("current_session", 'value'),
    State('specific_to','value'),
    State("projets",'value'),
    prevent_initial_call=True
)
def pangwas(*args):
    return (*_pangwas_impl(*args), {'display': 'none'}, {'display': 'none'})


def _pangwas_impl(click,session,specific_to,pathname):
    if not click or not session:
        raise PreventUpdate
    shown = {'display': 'block'}
    if not specific_to:
        return [], message_figure("No group of genomes selected"), shown, "Select a group of genomes first (PAV pattern).", ""

    scoary_table = []
    scoary_output_file = tmp_dir + "/" + str(session) + ".scoary_results.txt"

    directory = ""
    if not pathname:
        return [], message_figure("No project"), shown, "No project.", ""
    row = query_db("SELECT path FROM projects WHERE title = ?", (pathname,), one=True)
    path = ""
    if not row:
        path = conf["session_dir"] + "/" + pathname
    else:
        path = row[0]
    directory = path

    df = pd.read_csv(directory+"/1.Orthologs_Cluster.2.txt",sep='\t')

    list_selected = pd.read_csv(tmp_dir + "/" + str(session) + ".selected_genomes.txt", header=None)[0].tolist()
    dprint(list_selected)

    if specific_to is not None and len(specific_to) > 0:

        dprint("TO BE MOVED")
        # write traits file for Scoary
        with open(tmp_dir + "/" + str(session) + ".traits.csv", "w") as f:
            f.write(",Trait1\n")
            for strain in list_selected:
                if strain != "ClutserID":
                    f.write(str(strain))
                    f.write(",")
                    if strain in specific_to:
                        f.write("1\n")
                    else:
                        f.write("0\n")

        # write input file for Scoary
        with open(tmp_dir + "/" + str(session) + ".scoary_input.csv", "a") as i:
            df_for_scoary = pd.read_csv(directory+'/1.Orthologs_Cluster.2.txt',sep='\t')
            col_position = df.columns.get_loc("ClutserID") + 1
            df_for_scoary.insert(col_position, "Non-unique Gene name", None)
            df_for_scoary.insert(col_position + 1, "Annotation", None)
            df_for_scoary.insert(col_position + 2, "No. isolates", None)
            df_for_scoary.insert(col_position + 3, "No. sequences", None)
            df_for_scoary.insert(col_position + 4, "Avg sequences per isolate", None)
            df_for_scoary.insert(col_position + 5, "Genome Fragment", None)
            df_for_scoary.insert(col_position + 6, "Order within Fragment", None)
            df_for_scoary.insert(col_position + 7, "Accessory Fragment", None)
            df_for_scoary.insert(col_position + 8, "Accessory Order with Fragment", None)
            df_for_scoary.insert(col_position + 9, "QC", None)
            df_for_scoary.insert(col_position + 10, "Min group size nuc", None)
            df_for_scoary.insert(col_position + 11, "Max group size nuc", None)
            df_for_scoary.insert(col_position + 12, "Avg group size nuc", None)
            df_for_scoary.rename(columns={'ClutserID': 'Gene'}, inplace=True)
            df_for_scoary.to_csv(tmp_dir + "/" + str(session) + ".scoary_input.csv",index=False)

        #cmd = scoary_exe + " " + tmp_dir + "/" + str(session) + ".scoary_input.csv " + tmp_dir + "/" + str(session) + ".traits.csv " + tmp_dir + "/" + str(session) + "_scoary_output --trait-data-type binary --gene-data-type gene-list"
        if validate_session_id(session):
            subprocess.run(
                [scoary_exe , "-g", tmp_dir + "/" + str(session) + ".scoary_input.csv", "-t", tmp_dir + "/" + str(session) + ".traits.csv", "-o", tmp_dir + "/" + str(session) + "_scoary_output"],
                check=True
            )

            src_pattern = f"{tmp_dir}/{session}_scoary_output/*results.csv"
            src_files = glob.glob(src_pattern)
            if src_files:
                dst = f"{tmp_dir}/{session}.scoary_results.txt"
                shutil.copy(src_files[0], dst)
                
        #merged_with_positions_scoary = pd.DataFrame(columns=["Gene","fisher_p","odds_ratio","log_pval","start"])
        #df_scoary_results = pd.DataFrame(columns=["Gene","fisher_p","odds_ratio"])

        merged_with_positions_scoary = pd.DataFrame(columns=["Gene","Naive_p","Bonferroni_p","Odds_ratio","log_pval","start","Number_pos_present_in","Number_pos_present_in","Number_pos_not_present_in","Number_neg_not_present_in"])
        df_scoary_results = pd.DataFrame(columns=["Gene","Naive_p","Bonferroni_p","Odds_ratio","Number_pos_present_in","Number_pos_present_in","Number_pos_not_present_in","Number_neg_not_present_in"])

        merged_with_positions = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")

        if os.path.exists(scoary_output_file):

            df_scoary_results = pd.read_csv(scoary_output_file)

            merged_with_positions_scoary = pd.merge(df_scoary_results, merged_with_positions, left_on='Gene', right_on='name')

            #merged_with_positions_scoary["log_pval"] = -np.log10(merged_with_positions_scoary["fisher_p"])
            merged_with_positions_scoary["log_pval"] = -np.log10(merged_with_positions_scoary["Naive_p"])

        scoary_table = df_scoary_results.to_dict('records')


    fig = px.scatter(merged_with_positions_scoary, 
                          x='start', 
                          y='log_pval', 
                          hover_name="name", 
                          hover_data=["Gene_x","Product","COG",'Odds_ratio', 'Naive_p', 'Bonferroni_p'],
                          #color="Clusters",
                          title="Manhattan plot showing association with trait (pvalues are plotted against reference genome if cluster is present)", 
                          #category_orders={
                          #      "Clusters": [str(x) for x in categories]
                          #  },
                        )
    fig.update_traces(marker=dict(size=12))
    dprint(scoary_table)
    header = (f"Pan-GWAS (Scoary): association between genes and the {len(specific_to)} selected genomes "
              f"(trait = 1) vs the other genomes (trait = 0) - {len(scoary_table)} associated genes")
    return scoary_table, fig, shown, header, ""



 
@app.callback(
    Output("graph_COG_selected", "figure", allow_duplicate=True),
    Output("graph_COG_enrichment", "figure", allow_duplicate=True),
    Output("genes-cog-results", "style", allow_duplicate=True),
    Output("genes-cog-header", "children"),
    Output("run-cog-genes-status", "children"),
    Output('genes-clustering-results', 'style', allow_duplicate=True),
    Output('genes-pangwas-results', 'style', allow_duplicate=True),
    Input("run-cog-genes", "n_clicks"),
    State("cog-comparison", "value"),
    State("table_pangenes-light", "data"),
    State("table_coregenes-light", "data"),
    State("table_accessory-light", "data"),
    State("current_session", 'value'),
    prevent_initial_call=True
)
def show_cog_enrichment(n_run, comparison, light1, light2, light3, session):
    v1, r1 = light_table_rows(light1)
    v2, r2 = light_table_rows(light2)
    v3, r3 = light_table_rows(light3)
    return (*_show_cog_enrichment_impl(n_run, comparison, v1, r1, v2, r2, v3, r3, session),
            {'display': 'none'}, {'display': 'none'})


def _show_cog_enrichment_impl(n_run, comparison, v1, r1, v2, r2, v3, r3, session):
    """COG composition of a set of genes and COG enrichment compared to another set of genes
    (core vs accessory, core vs strain-specific, or the sub-selection vs the rest / opposite pattern)."""
    if not session or not n_run:
        raise PreventUpdate
    shown = {'display': 'block'}
    subset, background, sub_label, bg_label = cog_gene_sets(comparison, session, v1, r1, v2, r2, v3, r3)
    background = background - subset
    if not subset or not background:
        msg = (f"COG enrichment not possible: {len(subset)} {sub_label} vs {len(background)} {bg_label}.")
        return message_figure("Nothing to compare"), message_figure("Nothing to compare"), shown, msg, ""
    universe = subset | background
    df_all = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)
    df = df_all[df_all["ClutserID"].astype(str).isin(subset)]
    cog_header = (f"COG enrichment of {len(subset)} {sub_label} compared to {len(background)} {bg_label}")


    cog_order = [
        "J", "A", "K", "L", "B",
        "D", "Y", "V", "T", "M", "N", "Z", "W", "U", "O", "X",
        "C", "E", "F", "G", "H", "I", "P", "Q", "R", "S"
    ]
    cog_groups = {
        "Information storage and processing": [
            "J", "A", "K", "L", "B"
        ],

        "Cellular processes and signaling": [
            "D", "Y", "V", "T", "M", "N", "Z", "W", "U", "O", "X"
        ],

        "Metabolism": [
            "C", "E", "F", "G", "H", "I", "P", "Q"
        ],

        "Poorly characterized": [
            "R", "S"
        ]
    }
    df_cog = df.copy()

    df_cog["COGcat"] = (
        df_cog["COG term"]
        .astype(str)
        .str.extract(r"\[([A-Z]+)\]", expand=False)
        .str.findall(r"[A-Z]")
    )

    df_cog = df_cog.explode("COGcat")

    cog_counts = (
        df_cog["COGcat"]
        .value_counts()
        .reindex(cog_order, fill_value=0)
        .rename_axis("COGcat")
        .reset_index(name="count")
    )    

    cat_to_group = {
        cat: group
        for group, cats in cog_groups.items()
        for cat in cats
    }

    cog_counts["COGgroup"] = cog_counts["COGcat"].map(cat_to_group)


    cog_counts["COGterm"] = cog_counts["COGcat"].map(
        lambda x: f"{x} — {cog_labels.get(x, 'Unknown')}"
    )
    group_colors = {
        "Information storage and processing": "#4C78A8",
        "Cellular processes and signaling": "#F58518",
        "Metabolism": "#54A24B",
        "Poorly characterized": "#B279A2"
    }
    category_order = [
        f"{x} — {cog_labels.get(x, 'Unknown')}"
        for x in cog_order
    ]

    fig = px.bar(
        cog_counts,
        x="count",
        y="COGterm",
        orientation="h",
        color="COGgroup",
        text="count",
        title='COG composition of the ' + sub_label,
        color_discrete_map=group_colors,
        category_orders={
            "COGterm": category_order
        }
    )

    fig.update_traces(
        textposition="outside"
    )

    fig.update_layout(
        height=600,
        showlegend=True,
        legend_title="COG functional class",
        xaxis_title="Number of genes",
        yaxis_title="COG categories"
    )

    ####################################################
    # calculate enrichment (odds ratios and pvalues)
    ####################################################
    df_selected_clusters = df["ClutserID"]
    selected_clusters_file = tmp_dir + "/" + str(session) + ".selected_clusters.txt"
    df_selected_clusters.astype(str).drop_duplicates().to_csv(selected_clusters_file,sep='\t',index=False,header=False)

    # get COGcat of pangenes
    annotation_file = tmp_dir + "/" + str(session) + ".annotations.txt"
    df_pangenes = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)
    # the enrichment test compares the subset with the other genes of the annotation file:
    # restrict it to subset + background
    df_pangenes = df_pangenes[df_pangenes["ClutserID"].astype(str).isin(universe)]
    
    df_pangenes["COGcat"] = (
            df_pangenes["COG term"]
            .astype(str)
            .str.extract(r"\[([A-Z]+)\]", expand=False)
            .str.findall(r"[A-Z]")
    )
    
    df_pangenes = df_pangenes.explode("COGcat")
    df_pangenes_reduced = df_pangenes[['ClutserID', 'COGcat']]
    df_pangenes_reduced.dropna().to_csv(annotation_file,sep='\t',index=False,header=False)
    
    enrichment_file = tmp_dir + "/" + str(session) + ".enrichment.txt"
    if os.path.exists(enrichment_file):
        os.remove(enrichment_file)
    cmd_args = ["python", "enrichment.py", "--subsetA",selected_clusters_file, "--annotations", annotation_file, "--out", enrichment_file]
    with open(f"{tmp_dir}/{session}.enrichment.log", "a") as log_file:
        subprocess.run(cmd_args, stdout=log_file, stderr=subprocess.STDOUT)

    try:
        df_enrichment = pd.read_csv(enrichment_file, sep="\t", dtype={"term": str})
        df_enrichment = df_enrichment.drop(df_enrichment.index[df_enrichment['term'] == 'COGcat'])
        if df_enrichment.empty:
            fig_enrichment = message_figure("No COG category could be tested (no COG annotation in one of the groups)")
        else:
            fig_enrichment = plot_cog_enrichment(df_enrichment, cog_labels, cog_order[::-1],
                                                 title=f"COG enrichment: {sub_label} vs {bg_label}")
    except Exception as e:
        print("COG enrichment failed:", e)
        fig_enrichment = message_figure(f"COG enrichment failed: {e}")
    
    return fig, fig_enrichment, {'display': 'block'}, cog_header, ""

def plot_cog_enrichment(df, cog_labels, category_order, title="COG enrichment relative to the pangenome"):

    df = df.copy()

    # =========================================================
    # 1. Labels complets des catégories COG
    # =========================================================

    df["term"] = df["term"].astype(str)
    # categories found in the results but absent from the expected order (e.g. X, W, Z): put them first
    category_order = [t for t in sorted(df["term"].unique()) if t not in category_order] + list(category_order)

    df["label"] = df["term"].map(
        lambda x: f"{x} — {cog_labels.get(x, x)}"
    )

    # Toutes les catégories de category_order, y compris les absentes
    enrichment_category_order = [
        f"{x} — {cog_labels.get(x, x)}"
        for x in category_order
    ]

    # Ajouter les catégories manquantes avec des valeurs nulles
    existing_terms = set(df["term"].astype(str))
    for x in category_order:
        if x not in existing_terms:
            new_row = pd.DataFrame([{
                "term": x,
                "label": f"{x} — {cog_labels.get(x, x)}",
                "odds_ratio": np.nan,
                "FDR": np.nan,
            }])
            # Recopier les colonnes restantes si elles existent
            for col in df.columns:
                if col not in new_row.columns:
                    new_row[col] = np.nan
            df = pd.concat([df, new_row], ignore_index=True)

    df["label"] = pd.Categorical(
        df["label"],
        categories=enrichment_category_order,
        ordered=True
    )

    df = df.sort_values("label")

    # =========================================================
    # 2. Calcul log2(Odds Ratio)
    # =========================================================

    # OR = 0  -> -inf
    # OR = inf -> +inf

    df["log2_OR"] = np.where(
        df["odds_ratio"] > 0,
        np.log2(df["odds_ratio"]),
        -np.inf
    )

    # =========================================================
    # 3. Significativité
    # =========================================================

    df["neg_log10_FDR"] = -np.log10(
        df["FDR"].clip(lower=1e-300)
    )

    # =========================================================
    # 4. Déterminer les limites du graphique
    # =========================================================

    finite_df = df[np.isfinite(df["log2_OR"])].copy()

    if not finite_df.empty:

        xmin = finite_df["log2_OR"].min()
        xmax = finite_df["log2_OR"].max()

        # Cas où toutes les valeurs sont identiques
        if xmin == xmax:
            xmin -= 1
            xmax += 1

        span = xmax - xmin

        # Marge suffisamment grande pour les labels
        margin = max(span * 0.25, 1)

        xmin_plot = xmin - margin
        xmax_plot = xmax + margin

    else:

        xmin_plot = -2
        xmax_plot = 2

    # =========================================================
    # 5. Position des valeurs infinies
    # =========================================================

    plot_span = xmax_plot - xmin_plot

    left_inf = xmin_plot + 0.08 * plot_span
    right_inf = xmax_plot - 0.08 * plot_span

    # =========================================================
    # 6. Figure
    # =========================================================

    fig = go.Figure()

    # =========================================================
    # 7. Points avec OR fini
    # =========================================================

    finite_points = df[np.isfinite(df["log2_OR"])].copy()

    if not finite_points.empty:

        fig.add_trace(
            go.Scatter(
                x=finite_points["log2_OR"],
                y=finite_points["label"].astype(str).tolist(),
                mode="markers",

                marker=dict(
                    size=12,
                    color=finite_points["neg_log10_FDR"],
                    colorscale="Viridis",
                    showscale=True,
                    colorbar=dict(
                        title="-log₁₀(FDR)"
                    ),
                    line=dict(
                        width=1
                    )
                ),

                customdata=np.stack(
                    [
                        finite_points["odds_ratio"],
                        finite_points["p_value"],
                        finite_points["FDR"],
                        finite_points["a"],
                        finite_points["b"],
                        finite_points["c"],
                        finite_points["d"],
                    ],
                    axis=-1
                ),

                hovertemplate=(
                    "<b>%{y}</b><br>"
                    "Odds ratio: %{customdata[0]:.3g}<br>"
                    "log₂(OR): %{x:.2f}<br>"
                    "Clusters: %{customdata[3]}<br>"
                    "p-value: %{customdata[1]:.3g}<br>"
                    "FDR: %{customdata[2]:.3g}"
                    "<br><br>"
                    "a = %{customdata[3]}<br>"
                    "b = %{customdata[4]}<br>"
                    "c = %{customdata[5]}<br>"
                    "d = %{customdata[6]}"
                    "<extra></extra>"
                ),

                name="COG categories"
            )
        )

    # =========================================================
    # 8. OR = +inf
    # =========================================================

    inf_points = df[
        np.isposinf(df["log2_OR"])
    ].copy()

    if not inf_points.empty:

        fig.add_trace(
            go.Scatter(
                x=[right_inf] * len(inf_points),
                y=inf_points["label"].astype(str).tolist(),
                mode="markers+text",

                marker=dict(
                    size=13,
                    symbol="diamond",
                    color=inf_points["neg_log10_FDR"],
                    colorscale="Viridis",
                    showscale=False,
                    line=dict(
                        width=1
                    )
                ),

                text=["+∞"] * len(inf_points),
                textposition="middle right",

                customdata=np.stack(
                    [
                        inf_points["p_value"],
                        inf_points["FDR"],
                        inf_points["a"],
                    ],
                    axis=-1
                ),

                hovertemplate=(
                    "<b>%{y}</b><br>"
                    "Odds ratio: ∞<br>"
                    "log₂(OR): +∞<br>"
                    "Clusters: %{customdata[2]}<br>"
                    "p-value: %{customdata[0]:.3g}<br>"
                    "FDR: %{customdata[1]:.3g}"
                    "<extra></extra>"
                ),

                name="OR = ∞"
            )
        )

    # =========================================================
    # 9. OR = 0
    # =========================================================

    zero_points = df[
        df["odds_ratio"] == 0
    ].copy()

    if not zero_points.empty:

        fig.add_trace(
            go.Scatter(
                x=[left_inf] * len(zero_points),
                y=zero_points["label"].astype(str).tolist(),
                mode="markers+text",

                marker=dict(
                    size=13,
                    symbol="diamond",
                    color=zero_points["neg_log10_FDR"],
                    colorscale="Viridis",
                    showscale=False,
                    line=dict(
                        width=1
                    )
                ),

                text=["−∞"] * len(zero_points),
                textposition="middle left",

                customdata=np.stack(
                    [
                        zero_points["p_value"],
                        zero_points["FDR"],
                        zero_points["a"],
                    ],
                    axis=-1
                ),

                hovertemplate=(
                    "<b>%{y}</b><br>"
                    "Odds ratio: 0<br>"
                    "log₂(OR): −∞<br>"
                    "Clusters: %{customdata[2]}<br>"
                    "p-value: %{customdata[0]:.3g}<br>"
                    "FDR: %{customdata[1]:.3g}"
                    "<extra></extra>"
                ),

                name="OR = 0"
            )
        )

    # =========================================================
    # 10. Ligne de référence : OR = 1
    # =========================================================

    fig.add_vline(
        x=0,
        line_dash="dash",
        line_width=1
    )

    # =========================================================
    # 11. Annotations
    # =========================================================

    fig.add_annotation(
        x=xmin_plot + 0.22 * (0 - xmin_plot),
        y=1.08,
        xref="x",
        yref="paper",
        text="<b>Underrepresented</b>",
        showarrow=False,
        xanchor="center",
        font=dict(size=13)
    )

    fig.add_annotation(
        x=0,
        y=1.08,
        xref="x",
        yref="paper",
        text="No enrichment",
        showarrow=False,
        xanchor="center",
        font=dict(size=11)
    )

    fig.add_annotation(
        x=xmax_plot - 0.22 * (xmax_plot - 0),
        y=1.08,
        xref="x",
        yref="paper",
        text="<b>Enriched</b>",
        showarrow=False,
        xanchor="center",
        font=dict(size=13)
    )

    # =========================================================
    # 12. Layout
    # =========================================================

    fig.update_layout(

        template="plotly_white",

        title=dict(
            text=title,
            x=0.5
        ),
        
        xaxis=dict(
            title="log₂(Odds ratio)",
            range=[
                xmin_plot,
                xmax_plot
            ],
            zeroline=False
        ),

        yaxis=dict(
            title=None,
            categoryorder="array",
            categoryarray=enrichment_category_order
        ),

        showlegend=False,

        margin=dict(
            l=350,
            r=100,
            t=100,
            b=60
        ),

        height=600
    )

    return fig

def fullscreen_graph(graph_id, height="600px"):
    return html.Div(
        [
            html.Button(
                "⛶",
                className="fullscreen-button",
                title="Full screen mode",
            ),

            dcc.Graph(
                id=graph_id,
                className="dash-graph",
                style={
                    "width": "100%",
                    "height": height,
                },
            ),
        ],
        id=f"fullscreen-container-{graph_id}",
        className="fullscreen-container",
        style={
            "height": height,
        },
    )


def orthogroups_to_copy_number(input_file, output_file=None):
    """
    Convert an OrthoFinder Orthogroups.tsv file into a gene copy-number matrix.

    Empty cells, NaN values and '-' are interpreted as 0 copies.

    Parameters
    ----------
    input_file : str
        Path to the OrthoFinder Orthogroups.tsv file.

    output_file : str, optional
        Path to save the resulting copy-number matrix.

    Returns
    -------
    copy_number_matrix : pandas.DataFrame
        Matrix containing the number of gene representatives
        for each orthogroup and strain.

    max_copy_number : int
        Maximum number of gene copies found in the matrix.
    """

    # Read OrthoFinder table
    df = pd.read_csv(input_file, sep="\t")

    # First column contains orthogroup IDs
    orthogroup_column = df.columns[0]

    # Process each genome/strain column
    for column in df.columns[1:]:

        df[column] = (
            df[column]
            .fillna("")
            .astype(str)
            .apply(
                lambda x: (
                    0
                    if x.strip() in ["", "-"]
                    else len([gene for gene in x.split(",") if gene.strip()])
                )
            )
        )

    # Use orthogroup as row index
    copy_number_matrix = df.set_index(orthogroup_column)

    # Calculate maximum copy number
    max_copy_number = copy_number_matrix.max().max()

    # Save matrix if requested
    if output_file is not None:
        copy_number_matrix.to_csv(output_file, sep="\t")

    return copy_number_matrix, max_copy_number




def get_clusters_respecting_combination(session,combination):
    df_upset = pd.read_csv(tmp_dir + "/" + str(session) + ".df_upset.csv", index_col=0)
    df2 = pd.read_csv(tmp_dir + "/" + str(session) + ".merged_with_cog.csv", index_col=0)
    mask = pd.Series(
        list(map(int, combination)),
        index=df_upset.columns
    )
    selected = (df_upset == mask).all(axis=1)
    df_selected = df_upset.loc[selected]
    df_selected = df2[selected]

    return df_selected


def empty_figure():
    fig = go.Figure()
    fig.update_layout(
            xaxis={"visible": False},
            yaxis={"visible": False},
            annotations=[
                dict(
                    text="No data",
                    x=0.5,
                    y=0.5,
                    xref="paper",
                    yref="paper",
                    showarrow=False,
                    font=dict(size=18)
                )
            ],
            plot_bgcolor="white",
            paper_bgcolor="white"
    )
    return fig


def matplotlib_to_svg(fig):
    buffer = io.BytesIO()
    fig.savefig(
        buffer,
        format="svg",
        bbox_inches="tight"
    )
    buffer.seek(0)
    svg = buffer.getvalue().decode("utf-8")
    return svg

def _metadata_cell(value):
    """Value of metadata.xls shown in the genome table (None if empty)."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    value = str(value).strip()
    return value if value and value.lower() not in ("nan", "none") else None


def _metadata_extra_column_defs(df, records):
    """Columns of the genome table for the metadata read in the GenBank source features by submit_genomes.py
    (Host, Isolation_source, Collection_year, Latitude / Longitude -> 'GPS coordinates'). Only the columns
    with at least one value are shown. Fills the fields of the records."""
    defs = []
    for col, header, width in (("Host", "Host", 160), ("Isolation_source", "Isolation source", 180), ("Collection_year", "Collection year", 130),
                               ("Collection_date", "Collection date", 140)):
        if col not in df.columns:
            continue
        for r in records:
            r[col] = _metadata_cell(r.get(col))
        if any(r[col] for r in records):
            defs.append({"field": col, "headerName": header, "filter": "agTextColumnFilter", "minWidth": width,
                         "tooltipField": col})
    if "Latitude" in df.columns and "Longitude" in df.columns:
        for r in records:
            lat, lon = _metadata_cell(r.get("Latitude")), _metadata_cell(r.get("Longitude"))
            r["GPS_coordinates_display"] = f"{lat}, {lon}" if lat and lon else None
        if any(r["GPS_coordinates_display"] for r in records):
            defs.append({"field": "GPS_coordinates_display", "headerName": "GPS coordinates",
                         "filter": "agTextColumnFilter", "minWidth": 160,
                         "headerTooltip": "Latitude, longitude (/lat_lon of the GenBank file or BioSample)"})
    return defs


def get_lat(country):
    try:
        return CountryInfo(country).latlng()[0]
    except:
        return None

def get_lon(country):
    try:
        return CountryInfo(country).latlng()[1]
    except:
        return None
    
# Register dashboard callbacks

submit_genomes.register_callbacks(app)

# ---------- Main ----------

#############################################################################################
# Hierarchical clustering of genomes based on the PAV matrix of segments (pangenome graph)
# Same procedure as for the gene PAV: Manhattan + hclust "ward.D" tree and clusters, PCA, Newick tree
#############################################################################################

def strain_color_values(strains, session, color_by):
    """Value used to color each strain: cluster number (HierarchicalClustering) is handled by the caller,
    otherwise the metadata column (Country cleaned). Missing values -> 'Unknown'."""
    df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
    mapping = {}
    if color_by in df_metadata.columns:
        mapping = dict(zip(df_metadata["Strain name"].astype(str), df_metadata[color_by]))
    values = [mapping.get(str(s)) for s in strains]
    if color_by == "Country":
        values = [clean_country(v) for v in values]
    return values


def build_colored_pcoa(pcoa_file, session, color_by, title):
    """PCoA colored by cluster or by a metadata column, with the same colors as the tree and the network."""
    df_pcoa = pd.read_csv(pcoa_file, sep="\t")
    df_pcoa["Clusters"] = df_pcoa["HierarchicalClustering"].astype(str)
    if not color_by or color_by == "HierarchicalClustering":
        col = "Clusters"
        cmap = category_color_map(df_pcoa[col])
    else:
        col = str(color_by)
        raw = strain_color_values(df_pcoa["strain"], session, color_by)
        cmap = category_color_map(raw)
        cmap["Unknown"] = "#7f7f7f"
        df_pcoa[col] = ["Unknown" if is_missing_category(v) else str(v) for v in raw]
    fig = px.scatter(df_pcoa, x='PCoA1', y='PCoA2', color=col, hover_name="strain",
                     hover_data=["HierarchicalClustering"], title=title,
                     labels=PCA_AXIS_LABELS if str(title).startswith("PCA") else None,
                     category_orders={col: sorted(df_pcoa[col].unique(), key=natural_key)},
                     color_discrete_map=cmap)
    fig.update_traces(marker=dict(size=12))
    fig.update_layout(legend_title_text="Cluster" if col == "Clusters" else col)
    return fig


def build_cluster_tree_html(newick_file, clusters_file, session, colorizing_tree, html_prefix):
    """Tree (phylotree) of a clustering, colored by cluster or by a metadata column."""
    with open(newick_file) as fp:
        newick = fp.read()
    df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
    df_strains_clusters = pd.read_csv(clusters_file, sep="\t")
    df_tree = pd.merge(df_metadata, df_strains_clusters, how="right", left_on='Strain name', right_on='strain')
    df_tree['Strain name'] = df_tree['Strain name'].fillna(df_tree['strain'])
    if colorizing_tree not in df_tree.columns:
        colorizing_tree = "HierarchicalClustering"
    html_file = html_prefix + "." + str(colorizing_tree).replace(" ", "_") + ".html"
    generate_tree_html(newick, df_tree, colorizing_tree, html_file)
    return html_file + "?t=" + str(int(time_module.time() * 1000))


def segments_clustering_prefix(session, reference):
    return tmp_dir + "/" + str(session) + "." + str(reference) + ".segments"


def build_segments_tree_html(session, reference, colorizing_tree):
    """Build the tree HTML (phylotree) for the segment-based clustering, colored by metadata."""
    prefix = segments_clustering_prefix(session, reference)
    with open(prefix + ".pav_jaccard_tree.nwk") as fp:
        newick = fp.read()
    df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
    if "Country" in df_metadata.columns:
        df_metadata["Country"] = (
            df_metadata["Country"].fillna("").astype(str)
            .str.split(":", n=1).str[0].str.strip()
        )
    df_strains_clusters = pd.read_csv(prefix + ".clusters.tsv", sep="\t")
    df_metadata_selected2 = pd.merge(df_metadata, df_strains_clusters, how="right", left_on='Strain name', right_on='strain')
    # strains absent from metadata: keep their name so that they still get a color
    df_metadata_selected2['Strain name'] = df_metadata_selected2['Strain name'].fillna(df_metadata_selected2['strain'])
    if colorizing_tree not in df_metadata_selected2.columns:
        colorizing_tree = "HierarchicalClustering"
    html_file = "assets/tree_segments." + str(session) + "." + str(colorizing_tree) + ".html"
    generate_tree_html(newick, df_metadata_selected2, colorizing_tree, html_file)
    # timestamp to force the iframe to reload after a recalculation
    return html_file + "?t=" + str(int(time_module.time() * 1000))


def build_segments_pcoa_figure(session, reference, color_by=None):
    return build_colored_pcoa(segments_clustering_prefix(session, reference) + ".pcoa_coordinates.tsv", session, color_by,
                              SEGMENTS_ORDINATION_TITLE)


def _old_build_segments_pcoa_figure(session, reference):
    prefix = segments_clustering_prefix(session, reference)
    df_pcoa = pd.read_csv(prefix + ".pcoa_coordinates.tsv", sep="\t")
    categories = sorted(df_pcoa["HierarchicalClustering"].dropna().unique())
    df_pcoa["Clusters"] = df_pcoa["HierarchicalClustering"].astype(str)
    pcoa_fig = px.scatter(df_pcoa,
                          x='PCoA1',
                          y='PCoA2',
                          color="Clusters",
                          hover_name="strain",
                          hover_data=["HierarchicalClustering"],
                          labels=PCA_AXIS_LABELS,
                          title=SEGMENTS_ORDINATION_TITLE,
                          category_orders={"Clusters": [str(x) for x in categories]},
                          color_discrete_map=category_color_map(df_pcoa["Clusters"]),
                          )
    pcoa_fig.update_traces(marker=dict(size=12))
    return pcoa_fig


@app.callback(
    Output('pcoa-segments', 'figure'),
    Output('table_clustering_assignation-segments', 'rowData'),
    Output('iframe-content-segments', 'src'),
    Output('colorizing_tree1-segments', 'options'),
    Output('segments-clustering-results', 'style', allow_duplicate=True),
    Output('segments-clustering-header', 'children'),
    Output('run-clustering-segments-status', 'children'),
    Output('segments-pangwas-results', 'style', allow_duplicate=True),
    Input('run-clustering-segments', 'n_clicks'),
    Input('recalculate-clustering-segments', 'n_clicks'),
    State('table_segments_list-light', 'data'),
    State('clustering-method-segments', 'value'),
    State('clustering-parameter-segments', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
    State('colorizing_tree1-segments', 'value'),
    prevent_initial_call=True
)
def update_clustering_segments(n_run, n_recalc, light, *args):
    v1, r1 = light_table_rows(light)
    return (*_update_clustering_segments_impl(n_run, n_recalc, v1, r1, *args), {'display': 'none'})


def _update_clustering_segments_impl(n_run, n_recalc, v1, r1, method, parameter, session, reference, colorizing_tree):
    """Hierarchical clustering of the genomes, on demand, based on the segments currently
    displayed in the selected table (after the filters applied in the table)."""
    if not session or not reference or not (n_run or n_recalc):
        raise PreventUpdate
    shown = {'display': 'block', 'paddingLeft': '15px'}
    prefix = segments_clustering_prefix(session, reference)
    binary_file = prefix + ".node_pav.binary.csv"
    if not os.path.exists(binary_file) or os.path.getsize(binary_file) == 0:
        return message_figure("No segment PAV matrix"), [], "", dash.no_update, shown, "No segment PAV matrix available.", ""

    rows = table_rows(v1, r1)
    label = "filtered segments" if r1 and len(rows) < len(r1) else "all segments"
    ids = list(dict.fromkeys(str(r.get("Node")) for r in rows if r.get("Node") is not None))
    if not ids:
        return message_figure("No segment to analyse"), [], "", dash.no_update, shown, "No segment in the selected table (check the filters).", ""

    method = method or "maxclust"
    if parameter is None:
        parameter = 2 if method == "maxclust" else 0.20

    # Segment PAV: rows = segments, columns = genomes  ->  keep the selected segments, transpose to rows = genomes
    df_segments = pd.read_csv(binary_file, index_col=0)
    df_segments.index = df_segments.index.astype(str)
    df_segments = df_segments.loc[:, ~df_segments.columns.duplicated()]
    df_segments = df_segments[df_segments.index.isin(set(ids))]
    matrix01_segments = df_segments.transpose()
    matrix01_segments.index.name = "strain"
    # remove segments absent from all genomes (no information)
    matrix01_segments = matrix01_segments.loc[:, matrix01_segments.sum(axis=0) > 0]
    matrix01_file = prefix + ".matrix01.tsv"
    matrix01_segments.to_csv(matrix01_file, sep="\t")

    if matrix01_segments.shape[0] < 3 or matrix01_segments.shape[1] < 1:
        return message_figure("At least 3 genomes and 1 segment are required"), [], "", dash.no_update, shown, \
            f"Clustering not possible: {matrix01_segments.shape[1]} informative segments x {matrix01_segments.shape[0]} genomes.", ""
    if method == "maxclust":
        parameter = max(2, min(int(parameter), matrix01_segments.shape[0]))

    try:
        analyze_pav_matrix(
            input_file=matrix01_file,
            distance_output=prefix + ".genome_distance.tsv",
            cluster_output=prefix + ".clusters.tsv",
            pcoa_output=prefix + ".pcoa_coordinates.tsv",
            newick_output=prefix + ".pav_jaccard_tree.nwk",
            pcoa_plot=None,          # PDF not used (matplotlib: several s)
            dendrogram_plot=None,
            cluster_distance_threshold=parameter,
            clustering_method="average",
            criterion=method,
            # same method as for the genes (and the PanExplorer workflow): Manhattan + hclust "ward.D"
            r_hclust_method=GENES_TREE_HCLUST_METHOD,
            tree_metric=GENES_TREE_METRIC,
            relative_threshold=True
        )
    except Exception as e:
        return message_figure("Clustering failed"), [], "", dash.no_update, shown, f"Clustering failed: {e}", ""

    df_clustering_assignation = pd.read_csv(prefix + ".clusters.tsv", sep="\t")
    table_clustering_assignation = df_clustering_assignation.to_dict('records')

    pcoa_fig = build_segments_pcoa_figure(session, reference, colorizing_tree)

    # metadata columns available to colorize the tree (same as for the gene-based tree)
    options = dash.no_update
    try:
        df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv", nrows=1))
        options = [c for c in df_metadata.columns.tolist() if c not in ("Strain name",) and not c.startswith("Unnamed")]
        options.append("HierarchicalClustering")
    except Exception as e:
        print("Could not read metadata for segments tree:", e)

    tree_src = build_segments_tree_html(session, reference, colorizing_tree or "HierarchicalClustering")
    header = (f"Hierarchical clustering (Manhattan distance, Ward \"{GENES_TREE_HCLUST_METHOD}\", as for the genes) "
              f"computed on {matrix01_segments.shape[1]} segments ({label}) x {matrix01_segments.shape[0]} genomes")
    return pcoa_fig, table_clustering_assignation, tree_src, options, shown, header, ""




# Recolor the segment-based tree according to the selected metadata
@app.callback(
    Output('iframe-content-segments', 'src', allow_duplicate=True),
    Input('colorizing_tree1-segments', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def tree_segments(colorizing_tree, session, reference):
    prefix = segments_clustering_prefix(session, reference)
    if not os.path.exists(prefix + ".pav_jaccard_tree.nwk") or not os.path.exists(prefix + ".clusters.tsv"):
        raise PreventUpdate
    return build_segments_tree_html(session, reference, colorizing_tree)


# Switch between "distance threshold" and "number of clusters"
@app.callback(
    Output("clustering-parameter-label-segments", "children"),
    Output("clustering-parameter-segments", "type"),
    Output("clustering-parameter-segments", "value"),
    Output("clustering-parameter-segments", "min"),
    Output("clustering-parameter-segments", "max"),
    Output("clustering-parameter-segments", "step"),
    Output("clustering-parameter-help-segments", "children"),
    Input("clustering-method-segments", "value"),
    prevent_initial_call=True
)
def update_clustering_parameter_segments(method):
    return update_clustering_parameter(method)


# Geographic distribution of the segment-based clusters
@app.callback(
    Output('geo_pie_clusters-segments', 'children'),
    Input('table_clustering_assignation-segments', 'rowData'),
    Input('tab2bis', 'value'),
    Input('map_location_mode', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
)
def update_geo_pie_clusters_segments(rowData, tab_value, location_mode, session, reference):
    if not rowData:
        return html.Div("Clustering not computed yet.", style={"padding": "20px"})
    return build_geo_pie_clusters(
        session,
        clusters_path=segments_clustering_prefix(session, reference) + ".clusters.tsv",
        map_id="geo_pie_clusters_segments_map",
        location_mode=location_mode,
    )


# Download the strain-to-cluster assignation (segments)
@app.callback(
    Output("download-dataframe5-segments", "data"),
    Input("download_table_assignation-segments", "n_clicks"),
    State("current_session", 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def download_assignation_segments(n, session, reference):
    clusters_file = segments_clustering_prefix(session, reference) + ".clusters.tsv"
    if not os.path.exists(clusters_file):
        raise PreventUpdate
    df = pd.read_csv(clusters_file, sep='\t')
    return dcc.send_data_frame(df.to_csv, "assignation_segments.xls", sep='\t')




#############################################################################################
# Table of segments/nodes: size and category (core / dispensable / strain-specific)
#############################################################################################

def get_segment_from_cell(cell):
    """Return the segment name of a clicked row of 'table_segments_list'.
    rowId is used (getRowId = Node) so that it works with sorting, filters and pagination."""
    if not cell:
        return ""
    segment = cell.get("rowId")
    if not segment and cell.get("colId") == "Node":
        segment = cell.get("value")
    return str(segment) if segment else ""


def build_segments_list(session, reference):
    """Build the table of segments from the segment PAV matrix (node_pav.tsv).
    Values of node_pav.tsv are the segment size (signed by orientation), 0 = absent."""
    prefix = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments"
    df_pav_node = pd.read_csv(prefix + ".node_pav.tsv", sep="\t", dtype={"Node": str})
    list_strains = [c for c in df_pav_node.columns if c != "Node"]
    values = df_pav_node[list_strains].apply(pd.to_numeric, errors="coerce").fillna(0).abs()
    nb_genomes = len(list_strains)

    df_list = pd.DataFrame({"Node": df_pav_node["Node"].astype(str)})
    df_list["Size"] = values.max(axis=1).astype(int)
    presence = values > 0
    df_list["Nb_genomes"] = presence.sum(axis=1).astype(int)

    # same rules as for genes
    df_list["Type"] = "Dispensable-segment"
    df_list.loc[df_list["Nb_genomes"] == nb_genomes, "Type"] = "Core-segment"
    df_list.loc[df_list["Nb_genomes"] == 1, "Type"] = "Strain-specific"
    df_list.loc[df_list["Nb_genomes"] == 0, "Type"] = "Absent"

    # genome carrying the strain-specific segments
    strains_array = np.array(list_strains)
    df_list["Genomes"] = [
        ", ".join(strains_array[row]) if 0 < row.sum() <= 1 else ""
        for row in presence.values
    ]

    # position on the reference genome, when available
    pos_file = prefix + ".node_positions.tsv"
    if os.path.exists(pos_file) and os.path.getsize(pos_file) > 0:
        df_pos = pd.read_csv(pos_file, sep="\t", dtype={"Node": str})
        if {"Node", "Start", "End"}.issubset(df_pos.columns):
            cols = ["Node", "Start", "End"] + (["Chrom"] if "Chrom" in df_pos.columns else [])
            df_pos = df_pos.drop_duplicates(subset="Node")[cols]
            df_list = df_list.merge(df_pos, on="Node", how="left")
    if "Start" not in df_list.columns:
        df_list["Start"] = None
        df_list["End"] = None
    if "Chrom" not in df_list.columns:
        df_list["Chrom"] = None   # positions computed by an older version of generateNodePAVfromGFA.pl

    # orientation of the segment in the reference path (sign of the value in node_pav.tsv)
    df_list["Strand"] = ""
    if str(reference) in df_pav_node.columns:
        ref_values = df_pav_node[str(reference)].astype(str).str.strip()
        df_list.loc[ref_values.str.startswith("-").values, "Strand"] = "-"
        df_list.loc[(ref_values.str.startswith("+") | ref_values.str.match(r"^[1-9]")).values, "Strand"] = "+"

    df_list = df_list[["Node", "Size", "Type", "Nb_genomes", "Chrom", "Start", "End", "Strand", "Genomes"]]
    df_list.to_csv(prefix + ".segments_list.tsv", sep="\t", index=False)
    return df_list, nb_genomes, presence, list_strains


def get_segment_from_trigger(triggered, cell_list, cell_core, cell_specific, event_circos):
    if triggered == "table_segments_list":
        return get_segment_from_cell(cell_list)
    if triggered == "table_segments_core":
        return get_segment_from_cell(cell_core)
    if triggered == "table_segments_specific":
        return get_segment_from_cell(cell_specific)
    if triggered == "circos-segments" and event_circos:
        return str(event_circos.get("name", ""))
    return ""


def segments_to_records(df):
    return df.astype(object).where(pd.notnull(df), None).to_dict("records")


def segments_to_circos(df):
    """HIGHLIGHT track data for dash_bio.Circos (segments positioned on the reference path)."""
    df_pos = df.dropna(subset=["Start", "End"])
    if df_pos.empty:
        return []
    has_chrom = "Chrom" in df_pos.columns and df_pos["Chrom"].notna().any()
    return [
        {"block_id": str(r.Chrom) if has_chrom else "reference", "start": int(r.Start), "end": int(r.End), "name": str(r.Node)}
        for r in df_pos.itertuples()
    ]


def compute_segments_stats(session, reference):
    """Statistics of segments (same as the Statistics of genes): counts per type, frequency
    distribution (nb of genomes carrying each segment) and rarefaction curve (pan / core segments).
    Fast: numpy only, rarefaction computed incrementally on 3 random genome orders
    (O(3 x segments x genomes)). The result is cached in a small json file, recomputed only
    when node_pav.tsv changes."""
    prefix = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments"
    pav_file = prefix + ".node_pav.tsv"
    cache_file = prefix + ".stats.json"
    mtime = os.path.getmtime(pav_file)
    if os.path.exists(cache_file):
        try:
            with open(cache_file) as fh:
                cached = json.load(fh)
            if cached.get("mtime") == mtime:
                return cached
        except (OSError, ValueError):
            pass

    df_pav_node = pd.read_csv(pav_file, sep="\t", dtype={"Node": str})
    list_strains = [c for c in df_pav_node.columns if c != "Node"]
    values = df_pav_node[list_strains].apply(pd.to_numeric, errors="coerce").fillna(0).abs().values
    presence = values > 0
    presence = presence[presence.any(axis=1)]
    sizes = values.max(axis=1)[values.max(axis=1) > 0]
    n = presence.shape[1]
    nb_genomes = presence.sum(axis=1)

    is_core = nb_genomes == n
    is_specific = nb_genomes == 1
    is_disp = ~is_core & ~is_specific
    types = {
        "Strain-specific": [int(is_specific.sum()), int(sizes[is_specific].sum())],
        "Core segments": [int(is_core.sum()), int(sizes[is_core].sum())],
        "Dispensable segments": [int(is_disp.sum()), int(sizes[is_disp].sum())],
    }
    freq = np.bincount(nb_genomes, minlength=n + 1)[1:]

    rng = np.random.default_rng(0)
    rare = {"k": [], "value": [], "type": []}
    for _ in range(3):
        order = rng.permutation(n)
        pan = np.zeros(presence.shape[0], dtype=bool)
        core = np.ones(presence.shape[0], dtype=bool)
        for k, col in enumerate(order, start=1):
            pan |= presence[:, col]
            core &= presence[:, col]
            rare["k"] += [k, k]
            rare["value"] += [int(pan.sum()), int(core.sum())]
            rare["type"] += ["Pan-segments", "Core-segments"]

    result = {"mtime": mtime, "types": types, "freq": freq.tolist(), "rarefaction": rare}
    try:
        with open(cache_file, "w") as fh:
            json.dump(result, fh)
    except OSError:
        pass
    return result


@app.callback(
    Output('graph_pie_segments', 'figure'),
    Output('graph_freq_segments', 'figure'),
    Output('rarefaction_segments', 'figure'),
    Input('display_type_segments', 'value'),
    Input("segments_version", "data"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def update_segments_stats(display_type, nb_segments, session, reference):
    # computed only when the "Statistics" view is displayed (no cost for the main update)
    if display_type != 'Statistics' or not session or not reference:
        raise PreventUpdate
    pav_file = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.node_pav.tsv"
    if not os.path.exists(pav_file) or os.path.getsize(pav_file) == 0:
        raise PreventUpdate
    stats = compute_segments_stats(session, reference)

    names = list(stats["types"].keys())
    fig_pie = go.Figure(go.Pie(
        labels=names,
        values=[stats["types"][t][0] for t in names],
        customdata=[stats["types"][t][1] for t in names],
        hovertemplate="%{label}: %{value} segments (%{customdata:,} bp)<extra></extra>",
    ))
    fig_pie.update_layout(title='Distribution of core and dispensable segments')

    freq = stats["freq"]
    fig_freq = px.bar(x=list(range(1, len(freq) + 1)), y=freq,
                      labels={"x": "Number of genomes", "y": "Number of segments"},
                      title='Segments frequency distribution')

    rare = stats["rarefaction"]
    fig_rare = px.box(pd.DataFrame({"Number strains": rare["k"], "Number segments": rare["value"], "Type": rare["type"]}),
                      title="Rarefaction curve", x="Number strains", y="Number segments", color="Type")
    return fig_pie, fig_freq, fig_rare


@app.callback(
    Output("table_segments_list", "rowData"),
    Output("segments_list_summary", "children"),
    Output("table_segments_core", "rowData"),
    Output("table_segments_specific", "rowData"),
    Output("nb_of_segments_all", "children"),
    Output("nb_of_segments_core", "children"),
    Output("nb_of_segments_specific", "children"),
    Output("circos-segments", "layout"),
    Output("circos-segments", "tracks"),
    Output("circos_segments_legend_core", "children"),
    Output("circos_segments_legend_specific", "children"),
    Output("ref_genome_segments", "children"),
    Input("segments_version", "data"),
    State("current_session", "value"),
    State("reference", "value"),
    State("specific_to", "value"),
    prevent_initial_call=True
)
def update_segments_list(nb_segments, session, reference, specific_to):
    return compute_segments_view(session, reference, specific_to)


# Click on a bar of the segments upset plot: the clicked combination becomes the selection
# (dropdown "Search for clusters specific to these genomes") and the tables / circos only
# show the segments respecting this PAV pattern (red) and the opposite pattern (purple),
# as for the upset plot of genes.
@app.callback(
    Output("table_segments_list", "rowData", allow_duplicate=True),
    Output("segments_list_summary", "children", allow_duplicate=True),
    Output("table_segments_core", "rowData", allow_duplicate=True),
    Output("table_segments_specific", "rowData", allow_duplicate=True),
    Output("nb_of_segments_all", "children", allow_duplicate=True),
    Output("nb_of_segments_core", "children", allow_duplicate=True),
    Output("nb_of_segments_specific", "children", allow_duplicate=True),
    Output("circos-segments", "layout", allow_duplicate=True),
    Output("circos-segments", "tracks", allow_duplicate=True),
    Output("circos_segments_legend_core", "children", allow_duplicate=True),
    Output("circos_segments_legend_specific", "children", allow_duplicate=True),
    Output("ref_genome_segments", "children", allow_duplicate=True),
    Output("specific_to", "value", allow_duplicate=True),
    Input("graph_upset_segments", "clickData"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def show_segments_with_combination(click, session, reference):
    if not click or not session or not reference:
        raise PreventUpdate
    point = click["points"][0]
    combination = point.get("customdata")
    if isinstance(combination, (list, tuple)):
        combination = combination[0] if combination else None
    if combination is None:
        combination = point.get("x")
    combination = str(combination)
    if not combination or set(combination) - {"0", "1"}:
        # click outside the intersection bars (e.g. on the set-size bars or the dot matrix)
        raise PreventUpdate

    # the combination string follows the column order of the binary matrix used for the upset plot
    binary_file = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.node_pav.binary.csv"
    if not os.path.exists(binary_file):
        raise PreventUpdate
    genomes = pd.read_csv(binary_file, index_col=0, nrows=0).columns.tolist()
    if len(genomes) != len(combination):
        raise PreventUpdate
    selection = [g for g, bit in zip(genomes, combination) if bit == "1"]
    if not selection:
        raise PreventUpdate

    return compute_segments_view(session, reference, selection) + (selection,)




# Chromosome displayed on the circos of genes (shown only if the reference has several chromosomes)
@app.callback(
    Output('genes_circos_chromosome', 'options'),
    Output('genes_circos_chromosome', 'value'),
    Output('genes_circos_chromosome_container', 'style'),
    Output('genes_circos_mode', 'children'),
    Input('my-dashbio-default-circos', 'layout'),
    State('current_session', 'value'),
    State('genes_circos_chromosome', 'value'),
    prevent_initial_call=True
)
def sync_genes_circos_chromosome(circos_layout, session, current_value=None):
    state = _load_genes_circos_state(session) if session else {}
    if not state or not state.get("show"):
        return [], (None if current_value is not None else no_update), {'display': 'none'}, ""
    options = [{"label": "All chromosomes", "value": "all"}] + [{"label": c, "value": c} for c in state.get("chromosomes", [])]
    mode = ""
    if state.get("density"):
        mode = f"Density of genes per window of {int(state.get('window') or 0) / 1000:,.0f} kb"
        mode += (" (select a chromosome to see the genes)." if state.get("chromosome", "all") == "all"
                 else " (chromosome too long to draw each gene).")
    # Do not rewrite an unchanged value: Dash would trigger heatmap_PAV_callback a second time while the
    # first one (started by the user's choice) is still computing; the second call ends at once
    # (PreventUpdate, chromosome already recorded) and Dash then DISCARDS the answer of the first one,
    # so the heatmap stayed on the previous chromosome (e.g. back to "All chromosomes").
    value = state.get("chromosome", "all")
    if value == current_value:
        value = no_update
    return options, value, {'display': 'inline-block', 'margin-right': '10px', 'width': '260px'}, mode


# "Order gene clusters by": the physical position is disabled above PAV_HEATMAP_BLOCKS_MIN_CLUSTERS clusters
# (the heatmap is then drawn as blocks of identical adjacent patterns, in the hierarchical order).
@app.callback(
    Output('ordering', 'options'),
    Output('ordering', 'value', allow_duplicate=True),
    Input('nb_of_pangenes', 'children'),
    State('ordering', 'value'),
    prevent_initial_call=True
)
def limit_pav_ordering(nb_pangenes, current_ordering):
    try:
        n = int(str(nb_pangenes).replace(",", "").replace(" ", ""))
    except (TypeError, ValueError):
        n = 0
    too_many = n > PAV_HEATMAP_BLOCKS_MIN_CLUSTERS
    label = 'Physical position in ref genome'
    if too_many:
        label += f' (not available above {PAV_HEATMAP_BLOCKS_MIN_CLUSTERS:,} clusters)'
    options = [{'label': 'Hierarchical clustering', 'value': 'Hierarchical clustering'},
               {'label': label, 'value': 'Physical position in ref genome', 'disabled': too_many}]
    # only change the value if needed: rewriting it would redraw the heatmap a second time
    value = 'Hierarchical clustering' if (too_many and current_ordering != 'Hierarchical clustering') else no_update
    return options, value


def _genes_chromosome_counts(session, chromosome):
    """(clusters with a gene of the reference on <chromosome>, clusters of the reference, all clusters)."""
    df_pos = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".merged_with_positions2.csv")
    df_all = _pav_read_csv_safe(tmp_dir + "/" + str(session) + ".df2.csv", usecols=["ClutserID"])
    n_all = 0 if df_all is None else len(df_all)
    if df_pos is None or df_pos.empty or "name" not in df_pos.columns or "block_id" not in df_pos.columns:
        return 0, 0, n_all
    ids = _pav_cluster_ids(df_pos["name"])
    on_chrom = ids[df_pos["block_id"].astype(str) == str(chromosome)].dropna().nunique()
    return int(on_chrom), int(ids.dropna().nunique()), n_all


@app.callback(
    Output('genes_chromosome_warning', 'children'),
    Input('genes_circos_chromosome', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def genes_chromosome_warning(chromosome, session):
    """Warning shown when the PAV matrix / circos of genes are restricted to a chromosome of the reference:
    clusters absent from the reference genome are then hidden."""
    if not chromosome or chromosome == "all" or not session:
        return None
    try:
        on_chrom, in_ref, n_all = _genes_chromosome_counts(session, chromosome)
    except Exception as e:
        logger.warning("Could not count the gene clusters of chromosome %s: %s", chromosome, e)
        on_chrom, in_ref, n_all = 0, 0, 0
    absent = max(n_all - in_ref, 0)
    return dbc.Alert([
        html.B(f"Chromosome {chromosome} of the reference genome: "),
        f"only the {on_chrom:,} gene clusters (out of {n_all:,}) having a gene of the reference genome on this "
        f"chromosome are shown in the PAV matrix and the circos. ",
        html.B(f"{absent:,} clusters absent from the reference genome are hidden"),
        " (they have no position on the reference). Select \"All chromosomes\" to see them.",
    ], color="warning", style={"padding": "6px 12px", "marginBottom": "6px", "fontSize": "13px"})


@app.callback(
    Output('my-dashbio-default-circos', 'layout', allow_duplicate=True),
    Output('my-dashbio-default-circos', 'tracks', allow_duplicate=True),
    Input('genes_circos_chromosome', 'value'),
    State('current_session', 'value'),
    State('my-dashbio-default-circos', 'id'),
    prevent_initial_call=True
)
def change_genes_circos_chromosome(chromosome, session, current_tracks):
    if not chromosome or not session:
        raise PreventUpdate
    state = _load_genes_circos_state(session)
    if not state or state.get("chromosome") == chromosome:
        raise PreventUpdate
    current_tracks = _genes_circos_tracks_from_server(session)
    return _genes_circos_display(session, None, current_tracks or [], chromosome)

@app.callback(
    Output('segments_version', 'data', allow_duplicate=True),
    Input('nb_of_segments', 'children'),
    prevent_initial_call=True
)
def segments_computed_by_display(nb_segments):
    return time_module.time()


# Chromosome of the reference used for the segments: the dropdown is filled after each computation
# of the segments (only shown if the reference has several chromosomes)
@app.callback(
    Output('segments_chromosome', 'options'),
    Output('segments_chromosome', 'value'),
    Output('segments_chromosome_container', 'style'),
    Output('circos_segments_title', 'children'),
    Output('segments_min_length', 'value'),
    Output('segments_min_length_info', 'children'),
    Input('segments_version', 'data'),
    State('current_session', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def sync_segments_chromosome_dropdown(nb_segments, session, reference):
    choice = _load_segments_chromosome_choice(session, reference) if session and reference else None
    hidden = {'display': 'none'}
    title = "Pangenome Segment Projection onto the Reference Genome"
    if not choice:
        return [], None, hidden, title, no_update, ""
    chrom = choice.get("value")
    info = ""
    if choice.get("min_length_mode") == "auto" and choice.get("min_length"):
        info = f"set automatically ({choice['min_length']:,} bp) from the number of segments"
    scope = _segments_scope_text(choice, chrom)
    if scope:
        title += f" ({scope})"
    # slider = size used (automatic or chosen)
    slider = SEGMENTS_MIN_LENGTH_STEPS.index(choice["min_length"]) if choice.get("min_length") in SEGMENTS_MIN_LENGTH_STEPS else no_update
    if not choice.get("show"):
        return [], None, hidden, title, slider, info
    return choice["options"], chrom, {"display": "flex", "alignItems": "center"}, title, slider, info



# Another chromosome selected: segments recomputed on this chromosome only (PAV matrix, upset plot;
# the tables, circos and statistics follow through nb_of_segments)
@app.callback(
    Output('segments_version', 'data', allow_duplicate=True),
    Output('graph_gfa2', 'figure', allow_duplicate=True),
    Output('pav-node-names-store', 'data', allow_duplicate=True),
    Output('graph_upset_segments', 'figure', allow_duplicate=True),
    Output('segments_min_length_user', 'data'),
    Input('segments_chromosome', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
    State('projets', 'value'),
    State('specific_to', 'value'),
    Input('segments_min_length', 'value'),
    running=[(Output('segments_chromosome', 'disabled'), True, False)],
    background=True,
    prevent_initial_call=True
)
def change_segments_chromosome(chromosome, session, reference, proj_title, specific_to, min_length=None):
    if not session or not reference or not proj_title or not validate_session_id(session):
        raise PreventUpdate
    choice = _load_segments_chromosome_choice(session, reference)
    if not choice:
        raise PreventUpdate
    chromosome = chromosome or choice.get("value")
    min_length = _segments_min_length_from_controls(min_length)
    if choice.get("value") == chromosome and (
            choice.get("min_length_request") == min_length
            or (min_length != "auto" and choice.get("min_length") == int(min_length))):
        raise PreventUpdate   # already computed on this chromosome with this minimal size
        # (the slider is also moved by sync_segments_chromosome_dropdown to show the size used)
    row = query_db("SELECT path FROM projects WHERE title = ?", (proj_title,), one=True)
    directory = row[0] if row else conf["session_dir"] + "/" + str(proj_title)
    list_sp2 = choice.get("genomes") or []
    if not list_sp2:
        raise PreventUpdate
    # size different from the one used (automatic or not): moved by the user -> kept for this project / reference
    user_choice = no_update
    if min_length != "auto" and choice.get("min_length") != int(min_length):
        user_choice = {"project": proj_title, "reference": reference, "size": int(min_length)}
    _, node_names, graph_gfa2, upset_plot_segments, nb_segments, nb_links = _build_segments_outputs(
        directory, session, reference, list_sp2, specific_to, chromosome, min_length)
    return time_module.time(), graph_gfa2, node_names, upset_plot_segments, user_choice


# Mode of the segments heatmap (ordered / physical): redrawn from the files of the segments
# (generateNodePAVfromGFA.pl not run). Also after each computation of the segments (pav-node-names-store),
# only if the mode drawn is not the one chosen.
@app.callback(
    Output('graph_gfa2', 'figure', allow_duplicate=True),
    Input('segments_heatmap_mode', 'value'),
    Input('pav-node-names-store', 'data'),
    State('current_session', 'value'),
    State('reference', 'value'),
    State('specific_to', 'value'),
    prevent_initial_call=True
)
def change_segments_heatmap_mode(mode, _node_names, session, reference, specific_to):
    if not session or not reference or not validate_session_id(session):
        raise PreventUpdate
    mode = SEGMENTS_HEATMAP_ORDERED if mode == SEGMENTS_HEATMAP_ORDERED else SEGMENTS_HEATMAP_PHYSICAL
    try:
        with open(_segments_requested_mode_file(session), "w") as fh:
            fh.write(mode)
    except Exception:
        pass
    if _segments_drawn_mode(session, reference) == mode:
        raise PreventUpdate
    prefix = f"{tmp_dir}/{session}.{reference}.segments"
    choice = _load_segments_chromosome_choice(session, reference)
    if not choice or not choice.get("genomes") or not os.path.exists(prefix + ".node_pav.tsv"):
        raise PreventUpdate
    seg_scope = _segments_scope_text(choice, choice.get("value"))
    seg_scope = " (" + seg_scope + ")" if seg_scope else ""
    timer = _StepTimer("Segments heatmap (" + mode + ")")
    fig, _ = _segments_heatmap_figure(session, reference, choice["genomes"], specific_to, seg_scope, mode)
    timer.step("figure")
    timer.done()
    return fig


def compute_segments_view(session, reference, specific_to):
    if not session or not reference:
        raise PreventUpdate
    prefix = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments"
    pav_file = prefix + ".node_pav.tsv"
    if not os.path.exists(pav_file) or os.path.getsize(pav_file) == 0:
        raise PreventUpdate

    df_list, nb_genomes, presence, list_strains = build_segments_list(session, reference)

    def badge(label, df_sub, color):
        size = int(pd.to_numeric(df_sub["Size"], errors="coerce").fillna(0).sum())
        return html.Span(
            f"{label}: {len(df_sub)} segments ({size:,} bp)",
            style={"backgroundColor": color, "color": "white", "borderRadius": "12px",
                   "padding": "3px 10px", "marginRight": "8px", "fontSize": "0.9em"}
        )

    # default: same colors as the tables below (core = red, strain-specific = purple);
    # with a genome selection, the red/purple tables show the PAV patterns, so other colors are used
    if specific_to:
        core_color, specific_color = "#F59E0B", "#6B7280"
    else:
        core_color, specific_color = "#EF4444", "#8B5CF6"
    summary = html.Div([
        badge("Core-segments", df_list[df_list["Type"] == "Core-segment"], core_color),
        badge("Dispensable", df_list[df_list["Type"] == "Dispensable-segment"], "#3B82F6"),
        badge("Strain-specific", df_list[df_list["Type"] == "Strain-specific"], specific_color),
        html.Span(f"({nb_genomes} genomes)", style={"color": "grey"}),
    ])

    # ----- table 2 and 3: core / strain-specific, or selection pattern / opposite pattern -----
    selection = [s for s in (specific_to or []) if s in list_strains]
    if selection:
        # same as for genes: present in all selected genomes and absent from all the others
        mask = np.array([s in selection for s in list_strains])
        pattern = (presence.values == mask).all(axis=1)
        opposite = (presence.values == ~mask).all(axis=1)
        df_table2 = df_list[pattern]
        df_table3 = df_list[opposite]
        title2 = f"Segments respecting PAV pattern: {len(df_table2)} segments"
        title3 = f"Segments respecting opposite PAV pattern: {len(df_table3)} segments"
        legend2 = "Segments respecting PAV pattern"
        legend3 = "Segments respecting opposite PAV pattern"
    else:
        df_table2 = df_list[df_list["Type"] == "Core-segment"]
        df_table3 = df_list[df_list["Type"] == "Strain-specific"]
        title2 = f"Core-segments: {len(df_table2)} segments"
        title3 = f"Strain-specific segments: {len(df_table3)} segments"
        legend2 = "Core-segments"
        legend3 = "Strain-specific segments"
    title1 = f"All segments: {len(df_list)} segments"

    df_table2.to_csv(prefix + ".segments_table2.tsv", sep="\t", index=False)
    df_table3.to_csv(prefix + ".segments_table3.tsv", sep="\t", index=False)

    # ----- circos: positions of segments along the reference path -----
    df_on_ref = df_list.dropna(subset=["Start", "End"])
    circos_layout = []
    if not df_on_ref.empty:
        if df_on_ref["Chrom"].notna().any():
            ends = (df_on_ref.assign(_end=pd.to_numeric(df_on_ref["End"], errors="coerce"))
                    .groupby(df_on_ref["Chrom"].astype(str))["_end"].max())
            circos_layout = [{"id": chrom, "label": chrom, "len": int(ends[chrom]), "color": "#4d4d4d"}
                             for chrom in sorted(ends.index, key=_chrom_sort_key)]
        else:
            ref_len = int(pd.to_numeric(df_on_ref["End"]).max())
            circos_layout = [{"id": "reference", "label": str(reference), "len": ref_len, "color": "#4d4d4d"}]
    tracks = [
        {"type": "HIGHLIGHT", "data": segments_to_circos(df_on_ref[df_on_ref["Strand"] != "-"]), "config": highlight_config1},
        {"type": "HIGHLIGHT", "data": segments_to_circos(df_on_ref[df_on_ref["Strand"] == "-"]), "config": highlight_config2},
        {"type": "HIGHLIGHT", "data": segments_to_circos(df_table2), "config": highlight_config3},
        {"type": "HIGHLIGHT", "data": segments_to_circos(df_table3), "config": highlight_config4},
    ]

    return (segments_to_records(df_list), summary,
            segments_to_records(df_table2), segments_to_records(df_table3),
            title1, title2, title3,
            circos_layout, tracks, legend2, legend3, str(reference))


@app.callback(
    Output("download-segments-core", "data"),
    Input("download_table_segments_core", "n_clicks"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def download_segments_core(n, session, reference):
    f = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.segments_table2.tsv"
    if not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_data_frame(pd.read_csv(f, sep="\t").to_csv, "segments_core_or_pattern.xls", sep="\t", index=False)


@app.callback(
    Output("download-segments-specific", "data"),
    Input("download_table_segments_specific", "n_clicks"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def download_segments_specific(n, session, reference):
    f = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.segments_table3.tsv"
    if not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_data_frame(pd.read_csv(f, sep="\t").to_csv, "segments_specific_or_opposite_pattern.xls", sep="\t", index=False)


@app.callback(
    Output("download-segments-list", "data"),
    Input("download_table_segments_list", "n_clicks"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def download_segments_list(n, session, reference):
    list_file = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments.segments_list.tsv"
    if not os.path.exists(list_file):
        raise PreventUpdate
    df = pd.read_csv(list_file, sep="\t")
    return dcc.send_data_frame(df.to_csv, "segments_list.xls", sep="\t", index=False)



#############################################################################################
# Gene tables: same rendering as the segment tables
#############################################################################################

GENE_TABLE_COLUMNS = ["ClutserID", "type", "Product", "COG term"]

def gene_table_records(df):
    """rowData of the gene tables: only the displayed columns (columnDefs3). Sending the whole
    dataframe (one PAV column per genome) made the JSON 10-100x bigger and very slow on the server."""
    cols = [c for c in GENE_TABLE_COLUMNS if c in df.columns]
    return df[cols].to_dict('records')


def get_cluster_from_trigger(triggered, cell1, cell2, cell3, cell4, event_circos, event_pav):
    """Cluster id of the clicked element. Gene tables use getRowId (ClutserID / Gene), so the
    cellClicked event is enough: the whole rowData of the tables is no longer sent to the server."""
    try:
        if triggered in ("table_pangenes", "table_coregenes", "table_accessory", "table_pangwas"):
            cell = {"table_pangenes": cell1, "table_coregenes": cell2,
                    "table_accessory": cell3, "table_pangwas": cell4}[triggered]
            if not cell:
                return ""
            if cell.get("rowId") is not None:
                return str(cell["rowId"])
            if cell.get("colId") in ("ClutserID", "Gene"):
                return str(cell.get("value") or "")
            return ""
        if triggered == "PAV_graph" and event_pav:
            point = event_pav['points'][0]
            if point.get('customdata') is not None:   # block of identical patterns: its first cluster
                cluster = str(point['customdata'])
            else:
                cluster = str(point['x'])
            # physical order: x label is "block_id:start:ClutserID"
            return cluster.rsplit(":", 1)[-1] if ":" in cluster else cluster
        if triggered == "my-dashbio-default-circos" and event_circos:
            return str(event_circos['name'])
    except (KeyError, IndexError, TypeError):
        pass
    return ""


def get_row_from_cell(cell, row_data):
    """Return the clicked row, robust to sorting / filtering / pagination (rowId = original index);
    rowIndex is kept as a fallback."""
    if not cell or not row_data:
        return {}
    # Without getRowId, AG Grid uses the index of the row in the original rowData as rowId:
    # it does not change when the table is sorted, filtered or paginated.
    row_id = cell.get("rowId")
    if row_id is not None and str(row_id).isdigit() and int(row_id) < len(row_data):
        return row_data[int(row_id)]
    row_index = cell.get("rowIndex")
    if row_index is not None and 0 <= row_index < len(row_data):
        return row_data[row_index]
    return {}


@app.callback(
    Output("genes_list_summary", "children"),
    Input("current_session", "value"),
    State("specific_to", "value"),
    prevent_initial_call=True
)
def update_genes_list_summary(session, specific_to=None):
    # computed from the file written by the main update (instead of Input rowData, which made the
    # browser send the whole table back to the server)
    f = tmp_dir + "/" + str(session) + ".merged_with_cog_final.csv"
    if not session or not validate_session_id(session) or not os.path.exists(f):
        return ""
    try:
        types = pd.read_csv(f, sep="\t", usecols=["type"])["type"]
    except (ValueError, KeyError):
        return ""

    def badge(label, n, color):
        return html.Span(
            f"{label}: {n} clusters",
            style={"backgroundColor": color, "color": "white", "borderRadius": "12px",
                   "padding": "3px 10px", "marginRight": "8px", "fontSize": "0.9em"}
        )

    # default: same colors as the tables below (core = red, singletons = purple);
    # with a genome selection, the red/purple tables show the PAV patterns, so other colors are used
    if specific_to:
        core_color, specific_color = "#F59E0B", "#6B7280"
    else:
        core_color, specific_color = "#EF4444", "#8B5CF6"

    return html.Div([
        badge("Core-genes", int((types == "Core-gene").sum()), core_color),
        badge("Dispensable", int((types == "Dispensable-gene").sum()), "#3B82F6"),
        badge("Strain-specific", int((types == "Strain-specific").sum()), specific_color),
    ])



#############################################################################################
# Segment popup: "Close and highlight segments sharing the same PAV pattern"
# Same as the 2nd button of the gene popup: the genomes carrying the clicked segment become
# the selection (dropdown "Search for clusters specific to these genomes"), the tables / circos
# show the segments respecting this pattern (red) and the opposite pattern (purple), and these
# segments are highlighted on the heatmap of segments.
#############################################################################################

def segment_columns_to_shapes(indices, color):
    """Rectangles over heatmap columns; consecutive columns are merged in a single rectangle."""
    shapes = []
    indices = sorted(set(indices))
    start = prev = None
    for i in indices + [None]:
        if start is None:
            start = prev = i
            continue
        if i is not None and i == prev + 1:
            prev = i
            continue
        shapes.append(dict(type='rect', xref='x', yref='paper',
                           x0=start - 0.5, x1=prev + 0.5, y0=0, y1=1,
                           fillcolor=color, opacity=0.35, line=dict(width=0), layer='above'))
        start = prev = i
    return shapes


def _highlight_item(z, x, y, meta, color, label):
    """Overlay heatmap (cells = 1 drawn in `color`, None transparent) + its legend entry."""
    return {
        "heatmap": go.Heatmap(z=z, x=x, y=y, meta=meta, colorscale=[[0, color], [1, color]], zmin=0, zmax=1,
                              showscale=False, hoverinfo="skip", hoverongaps=False).to_plotly_json(),
        "legend": go.Scatter(x=[None], y=[None], mode="markers", meta=meta, name=label,
                             marker=dict(symbol="square", size=12, color=color), showlegend=True,
                             hoverinfo="skip").to_plotly_json(),
    }


# Merges the highlight overlays computed by the server into the figure displayed in the browser:
# removes the previous highlight (traces with the same meta), keeps (filter_displayed) only the columns
# drawn in the heatmap, adds the 2nd legend. The (large) figure never travels to the server.
HEATMAP_HIGHLIGHT_JS = """
function(h, fig) {
    const dc = window.dash_clientside;
    if (!h || !fig) { return dc.no_update; }
    const removeNames = h.remove_names || [];
    let data = (fig.data || []).filter(t => t.meta !== h.meta && !removeNames.includes(t.name));
    if (h.hide_scatter_legend) {
        data = data.map(t => (t.type === "scatter") ? Object.assign({}, t, {showlegend: false}) : t);
    }
    const layout = Object.assign({}, fig.layout || {});
    if (h.clear_shapes) { layout.shapes = []; }
    let displayed = null;
    if (h.filter_displayed) {
        displayed = new Set();
        for (const t of data) {
            if (t.type === "heatmap" && t.x) { for (const x of t.x) { displayed.add(String(x)); } }
        }
    }
    let added = false;
    // physical view of the segments: columns = positions (layout.meta), not segment names
    const physMeta = (fig.layout && fig.layout.meta) || {};
    const physCols = physMeta.segment_columns;
    for (const it of (h.items || [])) {
        let hm = it.heatmap;
        if (displayed) {
            const keep = [];
            (hm.x || []).forEach((x, i) => { if (displayed.has(String(x))) { keep.push(i); } });
            if (!keep.length) { continue; }
            hm = Object.assign({}, hm, {x: keep.map(i => hm.x[i]),
                                        z: (hm.z || []).map(row => keep.map(i => row[i]))});
        }
        if (physCols && hm.x && hm.x.length && typeof hm.x[0] === "string") {
            const pos = new Map();
            hm.x.forEach((x, i) => pos.set(String(x), i));
            const map = physCols.map(n => (n !== null && n !== undefined && pos.has(String(n))) ? pos.get(String(n)) : -1);
            hm = Object.assign({}, hm, {x: physMeta.segment_edges,
                                        z: (hm.z || []).map(row => map.map(i => i < 0 ? null : row[i]))});
        }
        data.push(hm);
        data.push(it.legend);
        added = true;
    }
    layout.showlegend = added;
    if (added) {
        layout.legend = {orientation: "h", yanchor: "bottom", y: 1.0, xanchor: "right", x: 1,
                         title: {text: "Selection: "}};
    }
    return Object.assign({}, fig, {data: data, layout: layout});
}
"""
for _graph in ("graph_gfa2", "VCF_graph"):
    app.clientside_callback(
        HEATMAP_HIGHLIGHT_JS,
        Output(_graph, "figure", allow_duplicate=True),
        Input(_graph + "-highlight", "data"),
        State(_graph, "figure"),
        prevent_initial_call=True
    )


@app.callback(
    Output("detail-modal-segment", "is_open", allow_duplicate=True),
    Output("table_segments_list", "rowData", allow_duplicate=True),
    Output("segments_list_summary", "children", allow_duplicate=True),
    Output("table_segments_core", "rowData", allow_duplicate=True),
    Output("table_segments_specific", "rowData", allow_duplicate=True),
    Output("nb_of_segments_all", "children", allow_duplicate=True),
    Output("nb_of_segments_core", "children", allow_duplicate=True),
    Output("nb_of_segments_specific", "children", allow_duplicate=True),
    Output("circos-segments", "layout", allow_duplicate=True),
    Output("circos-segments", "tracks", allow_duplicate=True),
    Output("circos_segments_legend_core", "children", allow_duplicate=True),
    Output("circos_segments_legend_specific", "children", allow_duplicate=True),
    Output("ref_genome_segments", "children", allow_duplicate=True),
    Output("specific_to", "value", allow_duplicate=True),
    Output("graph_gfa2-highlight", "data"),
    Input("activate_pattern_segment", "n_clicks"),
    State("selected-cell-segment", "data"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def apply_selection_in_PAV_segments(n_clicks, selected_cell, session, reference):
    if not n_clicks or not selected_cell or not session or not reference:
        raise PreventUpdate
    segment = str(selected_cell.get("value") or "")
    if not segment:
        raise PreventUpdate

    prefix = tmp_dir + "/" + str(session) + "." + str(reference) + ".segments"
    pav_file = prefix + ".node_pav.tsv"
    if not os.path.exists(pav_file):
        raise PreventUpdate
    df_pav_node = pd.read_csv(pav_file, sep="\t", dtype={"Node": str})
    list_strains = [c for c in df_pav_node.columns if c != "Node"]
    row = df_pav_node[df_pav_node["Node"] == segment]
    if row.empty:
        raise PreventUpdate

    # genomes carrying the clicked segment = PAV pattern of the segment
    values = pd.to_numeric(row[list_strains].iloc[0], errors="coerce").fillna(0).abs()
    selection = [s for s in list_strains if values[s] > 0]
    if not selection:
        raise PreventUpdate

    view = compute_segments_view(session, reference, selection)

    # highlight on the heatmap, only on the cells where the segment is PRESENT
    # (absent cells stay white): one transparent overlay heatmap per pattern
    # highlight on the heatmap, merged into the displayed figure in the browser (heatmap_highlight_js):
    # the figure is no longer sent to the server
    presence_all = df_pav_node[list_strains].apply(pd.to_numeric, errors="coerce").fillna(0).abs() > 0
    node_names_all = df_pav_node["Node"].tolist()
    items = []
    for records, color, label in ((view[2], "#e31a1a", f"Selected segments (same PAV pattern as {segment})"),
                                  (view[3], "#7e099b", "Segments with the opposite PAV pattern")):
        nodes = {r["Node"] for r in records}
        if not nodes:
            continue
        in_pattern = df_pav_node["Node"].isin(nodes).values
        # z: rows = genomes, columns = segments; 1 = selected AND present, None = transparent
        # (absent cells stay white)
        mask = presence_all.values & in_pattern[:, None]
        z = [[1 if mask[j, i] else None for j in range(len(node_names_all))]
             for i in range(len(list_strains))]
        items.append(_highlight_item(z, node_names_all, list_strains, "segment_highlight", color, label))
    fig_out = {"meta": "segment_highlight", "remove_names": ["pattern_segments", "opposite_pattern_segments"],
               "hide_scatter_legend": True, "clear_shapes": True, "filter_displayed": False, "items": items}

    return (False,) + tuple(view) + (selection, fig_out)



#############################################################################################
# SNPs: table of SNPs (variation, type, MAF), popup and selection of SNPs sharing the same
# genotype pattern (same principle as for genes and segments)
#############################################################################################

TRANSITIONS = {frozenset("AG"), frozenset("CT")}


def snps_files(session):
    prefix = tmp_dir + "/" + str(session)
    return prefix + ".selected_genomes.vcf", prefix + ".snps_list.tsv", prefix + ".snps_alt.tsv"


def _parse_snps_vcf_fast(vcf_file):
    """Vectorised (pandas) version of the parsing of build_snps_tables: same columns and values,
    about 10 x faster on the VCF of large pangenomes (millions of variants)."""
    n_meta = 0
    with open(vcf_file) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            n_meta += 1
    df = pd.read_csv(vcf_file, sep="\t", skiprows=n_meta, dtype=str, keep_default_na=False,
                     quoting=3, engine="c")
    if df.shape[1] < 10 or df.columns[0] != "#CHROM":
        raise ValueError("unexpected VCF header")
    samples = list(df.columns[9:])
    ref = df["REF"]
    alt = df["ALT"]
    n = len(df)
    alt_values = np.full((n, len(samples)), np.nan)
    nb_alt_alleles = np.zeros(n)
    nb_ref_alleles = np.zeros(n)
    fmt = df["FORMAT"]
    gt_first = bool(fmt.str.startswith("GT").all())
    for j, sample in enumerate(samples):
        col = df[sample]
        if not gt_first:
            raise ValueError("GT is not the first field of FORMAT")
        gt = col.str.split(":", n=1).str[0] if col.str.contains(":", regex=False).any() else col
        gt = gt.str.replace("|", "/", regex=False)
        alleles = gt.str.split("/", expand=True)
        missing = (alleles.isin([".", ""]) ).any(axis=1).values | gt.eq("").values
        present = alleles.notna()
        nb_all = present.sum(axis=1).values
        nb_zero = (alleles == "0").sum(axis=1).values
        nb_alt = nb_all - nb_zero
        ok = ~missing
        nb_alt_alleles += np.where(ok, nb_alt, 0)
        nb_ref_alleles += np.where(ok, nb_zero, 0)
        alt_values[:, j] = np.where(ok, (nb_alt > 0).astype(float), np.nan)
    total = nb_ref_alleles + nb_alt_alleles
    with np.errstate(invalid="ignore", divide="ignore"):
        af = nb_alt_alleles / total
    maf = np.where(total > 0, np.minimum(af, 1 - af), np.nan)
    is_alt = alt_values == 1
    is_ref = alt_values == 0
    n_alt = is_alt.sum(axis=1)
    n_ref = is_ref.sum(axis=1)
    minor_mask = np.where((n_alt <= n_ref)[:, None], is_alt, is_ref)
    n_minor = minor_mask.sum(axis=1)
    minor = np.full(n, "", dtype=object)
    for j, sample in enumerate(samples):
        minor = np.where(minor_mask[:, j], np.where(minor == "", sample, minor + ", " + sample), minor)
    minor = np.where((n_minor > 0) & (n_minor <= 5), minor, "")
    single = (ref.str.len() == 1) & (alt.str.len() == 1)
    pair = ref.str.upper() + alt.str.upper()
    var_type = np.where(~single, "Indel/Complex",
                        np.where(pair.isin(["AG", "GA", "CT", "TC"]), "Transition", "Transversion"))
    chrom = df["#CHROM"]
    pos = df["POS"]
    df_list = pd.DataFrame({
        "SNP": (chrom + ":" + pos).values, "Chrom": chrom.values, "Position": pos.astype(int).values,
        "Ref": ref.values, "Alt": alt.values, "Variation": (ref + "/" + alt).values, "Type": var_type,
        "MAF": np.where(total > 0, np.round(maf.astype(float), 4), np.nan),
        "Nb_alt": n_alt, "Nb_missing": np.isnan(alt_values).sum(axis=1).astype(int),
        "Minor_allele_in": minor,
    })
    df_alt = pd.DataFrame(alt_values, index=df_list["SNP"].values, columns=samples)
    return df_list, df_alt


def build_snps_tables(session):
    """Parse the VCF of the selected genomes.
    Returns (df_list, df_alt): df_list = one row per SNP, df_alt = 1 if the genome carries the
    Alt allele, 0 if Ref, NaN if missing (rows = SNPs, columns = genomes). Cached in tmp files."""
    vcf_file, list_file, alt_file = snps_files(session)
    if not os.path.exists(vcf_file):
        return None, None
    if (os.path.exists(list_file) and os.path.exists(alt_file)
            and os.path.getmtime(list_file) >= os.path.getmtime(vcf_file)):
        df_list = pd.read_csv(list_file, sep="\t", dtype={"SNP": str, "Chrom": str})
        df_alt = pd.read_csv(alt_file, sep="\t", index_col=0)
        df_alt.index = df_alt.index.astype(str)
        return df_list, df_alt

    snp_cache_key = _vcf_cache_key(vcf_file, "snps_tables_v1")
    if snp_cache_key and _shared_cache_restore(snp_cache_key, tmp_dir + "/" + str(session)):
        try:
            df_list = pd.read_csv(list_file, sep="\t", dtype={"SNP": str, "Chrom": str})
            df_alt = pd.read_csv(alt_file, sep="\t", index_col=0)
            df_alt.index = df_alt.index.astype(str)
            return df_list, df_alt
        except Exception as e:
            logger.warning("SNP tables of the shared cache not readable (%s): recomputed", e)

    df_list = df_alt = None
    try:
        df_list, df_alt = _parse_snps_vcf_fast(vcf_file)
    except Exception as e:
        logger.warning("Fast parsing of %s not possible (%s), line by line parsing", vcf_file, e)
        df_list = df_alt = None
    if df_list is None:
        samples = []
        records = []
        alt_rows = []
        with open(vcf_file) as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 10:
                    continue
                chrom, pos, vid, ref, alt, qual, filt, info, fmt = parts[:9]
                fmt_keys = fmt.split(":")
                gt_i = fmt_keys.index("GT") if "GT" in fmt_keys else 0
                nb_ref_alleles = nb_alt_alleles = 0
                alt_row = []
                for val in parts[9:]:
                    fields = val.split(":")
                    gt = fields[gt_i] if gt_i < len(fields) else "."
                    alleles = re.split(r"[/|]", gt)
                    if any(a in (".", "") for a in alleles):
                        alt_row.append(np.nan)
                        continue
                    nb_alt = sum(1 for a in alleles if a != "0")
                    nb_alt_alleles += nb_alt
                    nb_ref_alleles += len(alleles) - nb_alt
                    alt_row.append(1 if nb_alt > 0 else 0)
                total = nb_ref_alleles + nb_alt_alleles
                af = nb_alt_alleles / total if total else np.nan
                maf = min(af, 1 - af) if total else np.nan
                snp_id = f"{chrom}:{pos}"
                alt_arr = np.array(alt_row, dtype=float)
                carriers_alt = [s for s, v in zip(samples, alt_arr) if v == 1]
                carriers_ref = [s for s, v in zip(samples, alt_arr) if v == 0]
                minor = carriers_alt if len(carriers_alt) <= len(carriers_ref) else carriers_ref
                if len(ref) == 1 and len(alt) == 1:
                    var_type = "Transition" if frozenset((ref.upper() + alt.upper())) in TRANSITIONS else "Transversion"
                else:
                    var_type = "Indel/Complex"
                records.append({
                    "SNP": snp_id, "Chrom": chrom, "Position": int(pos), "Ref": ref, "Alt": alt,
                    "Variation": f"{ref}/{alt}", "Type": var_type,
                    "MAF": round(float(maf), 4) if total else None,
                    "Nb_alt": len(carriers_alt), "Nb_missing": int(np.isnan(alt_arr).sum()),
                    "Minor_allele_in": ", ".join(minor) if 0 < len(minor) <= 5 else "",
                })
                alt_rows.append(alt_arr)

        df_list = pd.DataFrame(records)
        df_alt = pd.DataFrame(alt_rows, index=[r["SNP"] for r in records], columns=samples)
    # drop possible duplicated positions (keep first)
    keep = ~df_alt.index.duplicated()
    df_alt = df_alt[keep]
    df_list = df_list[keep].reset_index(drop=True)
    _unlink_quiet(list_file)   # may be hard links to the shared cache: never rewritten in place
    _unlink_quiet(alt_file)
    df_list.to_csv(list_file, sep="\t", index=False)
    df_alt.to_csv(alt_file, sep="\t")
    if snp_cache_key:
        _shared_cache_store(snp_cache_key, tmp_dir + "/" + str(session), [".snps_list.tsv", ".snps_alt.tsv"])
    return df_list, df_alt


def snps_pattern_masks(df_alt, selection):
    """SNPs whose Alt allele is carried exactly by the selected genomes (pattern) and SNPs whose Alt
    allele is carried exactly by the other genomes (opposite pattern). Missing data = no match."""
    sel = np.array([s in selection for s in df_alt.columns])
    values = df_alt.values
    complete = ~np.isnan(values).any(axis=1)
    pattern = complete & (values == sel.astype(float)).all(axis=1)
    opposite = complete & (values == (~sel).astype(float)).all(axis=1)
    return pattern, opposite


# maximum number of variants sent to the browser in each table of the tab SNPs
SNP_TABLE_MAX_ROWS = 20000


def compute_snps_view(session, specific_to):
    df_list, df_alt = build_snps_tables(session)
    if df_list is None or df_list.empty:
        raise PreventUpdate

    def badge(label, n, color):
        return html.Span(f"{label}: {n} SNPs",
                         style={"backgroundColor": color, "color": "white", "borderRadius": "12px",
                                "padding": "3px 10px", "marginRight": "8px", "fontSize": "0.9em"})

    is_snp = df_list["Type"].isin(["Transition", "Transversion"])
    df_snps, df_indels = df_list[is_snp], df_list[~is_snp]
    n_ts = int((df_list["Type"] == "Transition").sum())
    n_tv = int((df_list["Type"] == "Transversion").sum())
    minor = df_snps["Minor_allele_in"].fillna("").astype(str)
    n_single = int(((minor != "") & (~minor.str.contains(","))).sum())
    def tag(label, n, color):
        return html.Span(f"{label}: {n}",
                         style={"backgroundColor": color, "color": "white", "borderRadius": "12px",
                                "padding": "3px 10px", "marginRight": "8px", "fontSize": "0.9em", "fontWeight": "600"})

    summary = html.Div([
        tag("SNPs", len(df_snps), "#10B981"),
        tag("Insertions / deletions", len(df_indels), "#8B5CF6"),
        badge("Transitions", n_ts, "#34D399"),
        badge("Transversions", n_tv, "#3B82F6"),
        badge("Singletons (minor allele in 1 genome)", n_single, "#EF4444"),
        html.Span(f"Ts/Tv = {n_ts / n_tv:.2f}" if n_tv else "", style={"color": "grey"}),
    ])

    selection = [s for s in (specific_to or []) if s in df_alt.columns]
    if selection:
        pattern, opposite = snps_pattern_masks(df_alt, selection)
        df2, df3 = df_list[pattern], df_list[opposite]
        title2 = f"Variants respecting genotype pattern (Alt allele in the selected genomes): {variant_counts_text(df2)}"
        title3 = f"Variants respecting opposite pattern (Alt allele in the other genomes): {variant_counts_text(df3)}"
    else:
        nb_alt = df_alt.sum(axis=1, skipna=True).values
        complete = ~np.isnan(df_alt.values).any(axis=1)
        n = df_alt.shape[1]
        df2 = df_list[complete & (nb_alt == 1)]
        df3 = df_list[complete & (nb_alt == n - 1)]
        title2 = f"Strain-specific variants (Alt allele in a single genome): {variant_counts_text(df2)}"
        title3 = f"Variants where a single genome carries the Ref allele: {variant_counts_text(df3)}"
    title1 = f"All variants: {len(df_list)} variants"

    prefix = tmp_dir + "/" + str(session)
    df2.to_csv(prefix + ".snps_table2.tsv", sep="\t", index=False)
    df3.to_csv(prefix + ".snps_table3.tsv", sep="\t", index=False)

    # large pangenomes (millions of variants): only the first rows are sent to the browser,
    # the "Download table" buttons give the full tables
    def shown(title, df_sub):
        if len(df_sub) <= SNP_TABLE_MAX_ROWS:
            return title
        return f"{title} (first {SNP_TABLE_MAX_ROWS:,} displayed, 'Download table' for the full list)"

    return (segments_to_records(df_list.head(SNP_TABLE_MAX_ROWS)), summary,
            segments_to_records(df2.head(SNP_TABLE_MAX_ROWS)), segments_to_records(df3.head(SNP_TABLE_MAX_ROWS)),
            shown(title1, df_list), shown(title2, df2), shown(title3, df3), str(len(df_indels)))


def variant_counts_text(df):
    n_snp = int(df["Type"].isin(["Transition", "Transversion"]).sum())
    return f"{n_snp} SNPs, {len(df) - n_snp} indels"


def vcf_variant_counts(vcf_file):
    """(number of SNPs, number of indels/complex variants) of a VCF, duplicated positions counted once
    (same rules as the tables of the SNP tab). Cached between sessions (reading the VCF of a large
    pangenome takes several seconds)."""
    cache_key = _vcf_cache_key(vcf_file, "variant_counts_v1")
    if cache_key:
        cached = _shared_cache_get_json(cache_key)
        if isinstance(cached, list) and len(cached) == 2:
            return int(cached[0]), int(cached[1])
    counts = _vcf_variant_counts_uncached(vcf_file)
    if cache_key:
        _shared_cache_put_json(cache_key, list(counts))
    return counts


def _vcf_variant_counts_uncached(vcf_file):
    seen = set()
    n_snp = n_indel = 0
    with open(vcf_file) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 5)
            if len(parts) < 5:
                continue
            key = (parts[0], parts[1])
            if key in seen:
                continue
            seen.add(key)
            ref, alt = parts[3], parts[4]
            if len(ref) == 1 and all(len(a) == 1 and a not in ("*", ".") for a in alt.split(",")):
                n_snp += 1
            else:
                n_indel += 1
    return n_snp, n_indel


SNP_OUTPUTS = ["table_snps_list.rowData", "snps_list_summary.children", "table_snps_pattern.rowData",
               "table_snps_opposite.rowData", "nb_of_snps_all.children", "nb_of_snps_pattern.children",
               "nb_of_snps_opposite.children", "nb_of_indels.children"]


@app.callback(
    *[Output(o.split(".")[0], o.split(".")[1]) for o in SNP_OUTPUTS],
    Input("nb_of_snps", "children"),
    State("current_session", "value"),
    State("specific_to", "value"),
    prevent_initial_call=True
)
def update_snps_tables(nb_snps, session, specific_to):
    if not session:
        raise PreventUpdate
    return compute_snps_view(session, specific_to)


def get_snp_from_trigger(triggered, click_vcf, cell1, cell2, cell3, cell4=None):
    if triggered == "VCF_graph" and click_vcf:
        return str(click_vcf["points"][0].get("x", ""))
    cell = {"table_snps_list": cell1, "table_snps_pattern": cell2, "table_snps_opposite": cell3}.get(triggered)
    return get_segment_from_cell(cell)


# Popup of a SNP: opened in the browser (clientside), details filled by update_detail_snp.
app.clientside_callback(
    """
    function(click, c1, c2, c3) {
        const dc = window.dash_clientside;
        const trig = ((dc.callback_context.triggered || [])[0] || {}).prop_id || "";
        const id = trig.split(".")[0];
        const cells = {table_snps_list: c1, table_snps_pattern: c2, table_snps_opposite: c3};
        let snp = "";
        if (id === "VCF_graph" && click && click.points && click.points.length) {
            snp = String(click.points[0].x === undefined ? "" : click.points[0].x);
        } else if (id in cells) {
            const c = cells[id];
            if (c) {
                if (c.rowId !== undefined && c.rowId !== null && c.rowId !== "") { snp = String(c.rowId); }
                else if (c.colId === "SNP" || c.colId === "Node") { snp = String(c.value || ""); }
            }
        }
        if (!snp) { throw dc.PreventUpdate; }
        return [true, "Details for SNP : " + snp, {value: snp}];
    }
    """,
    Output("detail-modal-snp", "is_open"),
    Output("detail-title-snp", "children"),
    Output("selected-cell-snp", "data"),
    Input("VCF_graph", "clickData"),
    Input("table_snps_list", "cellClicked"),
    Input("table_snps_pattern", "cellClicked"),
    Input("table_snps_opposite", "cellClicked"),
    prevent_initial_call=True
)


@app.callback(
    Output("detail-table-container-snp", "children"),
    Input("VCF_graph", "clickData"),
    Input("table_snps_list", "cellClicked"),
    Input("table_snps_pattern", "cellClicked"),
    Input("table_snps_opposite", "cellClicked"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_detail_snp(click_vcf, cell1, cell2, cell3, session):
    snp = get_snp_from_trigger(ctx.triggered_id, click_vcf, cell1, cell2, cell3)
    if not snp:
        raise PreventUpdate
    df_list, df_alt = build_snps_tables(session)
    if df_list is None or snp not in df_alt.index:
        return html.Div("No details found for this SNP.")
    info = df_list[df_list["SNP"] == snp].iloc[0]

    # genotype of each genome, with metadata when available
    alt_row = df_alt.loc[snp]
    df_gt = pd.DataFrame({
        "Genome": alt_row.index,
        "Allele": [info["Alt"] if v == 1 else (info["Ref"] if v == 0 else "missing") for v in alt_row.values],
        "Genotype": ["Alt" if v == 1 else ("Ref" if v == 0 else "missing") for v in alt_row.values],
    })
    try:
        df_meta = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
        meta_cols = [c for c in ("Country", "Organism", "Continent") if c in df_meta.columns]
        if meta_cols:
            df_gt = df_gt.merge(df_meta[["Strain name"] + meta_cols].drop_duplicates("Strain name"),
                                left_on="Genome", right_on="Strain name", how="left").drop(columns="Strain name")
    except Exception as e:
        print("No metadata for SNP popup:", e)

    details = html.Div([
        html.Div([
            html.B("Position: "), f"{info['Chrom']}:{info['Position']}", html.Br(),
            html.B("Variation (Ref/Alt): "), str(info["Variation"]), f"  ({info['Type']})", html.Br(),
            html.B("MAF: "), str(info["MAF"]), html.Br(),
            html.B("Genomes carrying the Alt allele: "), f"{int(info['Nb_alt'])} / {df_alt.shape[1]}",
            f"  (missing: {int(info['Nb_missing'])})",
        ], style={"marginBottom": "10px"}),
        dag.AgGrid(
            id="detail-grid-snp",
            rowData=df_gt.astype(object).where(pd.notnull(df_gt), None).to_dict("records"),
            columnDefs=[{"field": c} for c in df_gt.columns],
            defaultColDef={"sortable": True, "filter": True, "resizable": True},
            getRowStyle={"styleConditions": [
                {"condition": "params.data.Genotype == 'Alt'", "style": {"backgroundColor": "#fde2e2"}}]},
            style={"height": "400px"},
        ),
    ])
    return details


@app.callback(
    Output("detail-modal-snp", "is_open", allow_duplicate=True),
    *[Output(o.split(".")[0], o.split(".")[1], allow_duplicate=True) for o in SNP_OUTPUTS],
    Output("specific_to", "value", allow_duplicate=True),
    Output("VCF_graph-highlight", "data"),
    Input("activate_pattern_snp", "n_clicks"),
    State("selected-cell-snp", "data"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def apply_selection_in_snps(n_clicks, selected_cell, session):
    if not n_clicks or not selected_cell or not session:
        raise PreventUpdate
    snp = str(selected_cell.get("value") or "")
    df_list, df_alt = build_snps_tables(session)
    if df_list is None or snp not in df_alt.index:
        raise PreventUpdate

    # genomes carrying the Alt allele of the clicked SNP = genotype pattern
    selection = [s for s, v in df_alt.loc[snp].items() if v == 1]
    if not selection:
        raise PreventUpdate
    view = compute_snps_view(session, selection)

    # highlight on the genotyping matrix: only the cells carrying the Alt allele, + a 2nd legend.
    # Merged into the displayed figure in the browser (heatmap_highlight_js), which keeps only the
    # SNPs drawn in the heatmap: the figure is no longer sent to the server
    items = []
    for records, color, label in ((view[2], "#e31a1a", f"SNPs with the same genotype pattern as {snp}"),
                                  (view[3], "#7e099b", "SNPs with the opposite genotype pattern")):
        snps = [r["SNP"] for r in records if r["SNP"] in df_alt.index]
        if not snps:
            continue
        sub = df_alt.loc[snps]
        # rows = genomes, columns = SNPs; 1 = Alt allele (highlighted), None = transparent
        z = [[1 if v == 1 else None for v in sub[g].values] for g in sub.columns]
        items.append(_highlight_item(z, snps, list(sub.columns), "snp_highlight", color, label))
    fig_out = {"meta": "snp_highlight", "remove_names": [], "hide_scatter_legend": False,
               "clear_shapes": False, "filter_displayed": True, "items": items}

    return (False,) + tuple(view) + (selection, fig_out)


def _download_snps(session, suffix, name):
    f = tmp_dir + "/" + str(session) + suffix
    if not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_data_frame(pd.read_csv(f, sep="\t").to_csv, name, sep="\t", index=False)


@app.callback(Output("download-snps-list", "data"), Input("download_table_snps_list", "n_clicks"),
              State("current_session", "value"), prevent_initial_call=True)
def download_snps_list(n, session):
    return _download_snps(session, ".snps_list.tsv", "variants_list.xls")


@app.callback(Output("download-snps-pattern", "data"), Input("download_table_snps_pattern", "n_clicks"),
              State("current_session", "value"), prevent_initial_call=True)
def download_snps_pattern(n, session):
    return _download_snps(session, ".snps_table2.tsv", "snps_pattern.xls")


@app.callback(Output("download-snps-opposite", "data"), Input("download_table_snps_opposite", "n_clicks"),
              State("current_session", "value"), prevent_initial_call=True)
def download_snps_opposite(n, session):
    return _download_snps(session, ".snps_table3.tsv", "snps_opposite_pattern.xls")



#############################################################################################
# Circos: tick spacing adapted to the genome size (bacteria ~ Mb, rice chromosomes ~ 400 Mb)
#############################################################################################

def compute_snmf(session, vcf_file, list_selected, max_K=5):
    """Run sNMF for K = 2..max_K on vcf_file (code moved from trigger_heavy_update).
    Returns (dfsnmf, df_crossentropy, previous_qmat)."""
    individual_order = []
    #################################################################
    # Population structure with sNMF
    #################################################################
    if len(list_selected) < max_K:
        max_K = len(list_selected)

    cmd_args = [vcf2geno_exe, vcf_file, f"{tmp_dir}/{session}.variants.geno"]
    subprocess.run(cmd_args, capture_output=True)

    result = subprocess.run(
        ["grep", "#CHROM", vcf_file],
        capture_output=True,
        text=True,
        check=True
    )
    list_sp3 = result.stdout.strip().split("\t")[9:]



    results = []
    list_entropy = []

    snmf_failure = 0
    # Launch sNMF for K from 2 to max_K
    for K in range(2, max_K+1):
        cmd = snmf_exe + " -x " + tmp_dir + "/" + str(session) + ".variants.geno" + " -c -K " + str(K)
        returned_value = os.popen(cmd).read()
        match = re.search(r"Cross-Entropy \(masked data\):\s*([0-9]+(?:\.[0-9]+)?)", returned_value)
        if match:
            valeur = float(match.group(1))
            list_entropy.append(valeur)
        else:
            list_entropy.append(None)
            snmf_failure = 1

    previous_qmat = pd.DataFrame(columns=['Individual', 'Assigned_to_pop', 'max_prop'])
    if snmf_failure == 0:
        # get the assignation of individuals to populations
        previous_dict_groups = {}

        for K in range(2, max_K+1):
            ancestry_cols = [f"Pop_{i+1}" for i in range(K)]
            qmat = pd.read_csv(tmp_dir + "/" + str(session) + ".variants."+str(K)+".Q", sep=" ", header=None, names=ancestry_cols)
            qmat['Individual'] = list_sp3
            qmat['Assigned_to_pop'] = qmat[ancestry_cols].idxmax(axis=1)
            qmat['max_prop'] = qmat[ancestry_cols].max(axis=1)

            #print("\n\n")

            groups = qmat.groupby("Assigned_to_pop")["Individual"].agg(concat=lambda x: ", ".join(sorted(x)),size="count").reset_index().sort_values("size", ascending=False)
            #print(groups)
            #print(str(K))
            dict_groups = {}
            dict_renaming = {}
            dict_renaming2 = {}
            dict_done = {}
            dict_splitted = {}


            # first assignment for population with exact same individuals
            for row in groups.itertuples():
                pop_name = row[1]
                individuals = row[2]
                dict_groups[individuals] = pop_name
                #print(pop_name + " : " + individuals)
                # keep the same name of population if it exists in previous dict
                if individuals in previous_dict_groups:
                    previous_pop_name = previous_dict_groups[individuals]
                    dict_renaming[pop_name] = previous_pop_name
                    dict_done[previous_pop_name] = 1
                    #print("same as previous" + previous_pop_name)

            for row in groups.itertuples():
                pop_name = row[1]
                individuals = row[2]
                dict_groups[individuals] = pop_name
                #print(pop_name + " : " + individuals)
                # keep the same name of population if it exists in previous dict
                if individuals in previous_dict_groups:
                    dprint("do nothing here")
                # else it means that the pop has been splitted into two populations
                else:
                    if len(previous_dict_groups) > 0:
                        individuals_list = individuals.split(", ")
                        dict_of_pop_in_previous = {}
                        for ind in individuals_list:
                            # get the pop in previous qmat
                            pop = previous_qmat.loc[previous_qmat["Individual"] == ind, "Assigned_to_pop"].iloc[0]

                            if pop not in dict_of_pop_in_previous:
                                dict_of_pop_in_previous[pop] = 1
                            else:
                                dict_of_pop_in_previous[pop] += 1
                            if pop not in dict_splitted:
                                dict_splitted[pop] = pop_name
                            else:
                                dict_splitted[pop] += ","+pop_name



                        dprint("splitted")



                        # renaming for all except the last one
                        if len(dict_of_pop_in_previous) > 1:
                            #dict_renaming[pop_name] = list(dict_of_pop_in_previous)[0]+","+list(dict_of_pop_in_previous)[1]
                            if dict_of_pop_in_previous[list(dict_of_pop_in_previous)[0]] >= dict_of_pop_in_previous[list(dict_of_pop_in_previous)[1]] and list(dict_of_pop_in_previous)[0] not in dict_done:
                                dict_renaming[pop_name] = list(dict_of_pop_in_previous)[0]
                                dict_done[list(dict_of_pop_in_previous)[0]] = 1
                            elif dict_of_pop_in_previous[list(dict_of_pop_in_previous)[1]] >= dict_of_pop_in_previous[list(dict_of_pop_in_previous)[0]] and list(dict_of_pop_in_previous)[1] not in dict_done:
                                dict_renaming[pop_name] = list(dict_of_pop_in_previous)[1]
                                dict_done[list(dict_of_pop_in_previous)[1]] = 1

                        else:
                            if list(dict_of_pop_in_previous)[0] not in dict_done:
                                dict_renaming[pop_name] = list(dict_of_pop_in_previous)[0]
                                dict_done[list(dict_of_pop_in_previous)[0]] = 1
                            else:
                                new_pop_name = "Pop_" + str(K)
                                if len(dict_of_pop_in_previous) > 1:
                                    dict_renaming[list(dict_of_pop_in_previous)[0]+","+list(dict_of_pop_in_previous)[1]] = new_pop_name
                                else:
                                    dict_renaming[pop_name] = new_pop_name
                                    dict_done[new_pop_name] = 1

                        #print(dict_of_pop_in_previous.keys())
                        #print(list(dict_of_pop_in_previous)[0])
                    else:
                        dprint("do nothing")

            #print("Dict renaming before adjustment")
            #print(dict_renaming)
            #print("Dict renaming after adjustment")
            #print(dict_renaming2)
            #print("Dict splitted")
            for key, value in dict_splitted.items():
                listvalue = value.split(",")
                dict_splitted[key] = list(dict.fromkeys(listvalue))

            #print(dict_splitted)
            list_keys_to_removed = []
            for key in dict_renaming.keys():
                value = dict_renaming[key]
                list_values = value.split(",")

                if len(list_values) > 1:
                    has_been_adjusted = 0
                    for val in list_values:
                        dprint("val: " + val)
                        if val not in dict_done:
                            has_been_adjusted = 1
                            dict_renaming[key] = val
                    if has_been_adjusted == 0:
                        new_pop_name = "Pop_" + str(K)
                        dict_renaming[key] = new_pop_name


            #print(dict_renaming)
            # rename pop for keeping the same as previously
            #qmat = qmat.rename(columns=dict_renaming)
            #qmat2 = qmat.drop('Assigned_to_pop', axis=1)
            #qmat = qmat
            #qmat["Assigned_to_pop"] = qmat[ancestry_cols].idxmax(axis=1)
            #print(qmat)
            #qmat['Assigned_to_pop'] = qmat[ancestry_cols].idxmax(axis=1)

            previous_dict_groups = dict_groups
            previous_qmat = qmat
            #print(dict_groups)
            #print(previous_dict_groups)

            qmat_sorted = qmat.sort_values(
                by=['Assigned_to_pop', 'max_prop'],
                ascending=[True, False]
            )

            individual_order = qmat_sorted['Individual'].tolist()

            qmat['Individual'] = pd.Categorical(
                qmat['Individual'],
                categories=individual_order,
                ordered=True
            )

            qmat_long = qmat.melt(id_vars=['Individual'],
                        value_vars=ancestry_cols,
                        var_name='Cluster', value_name='Ancestry')

            qmat_long['K'] = K
            results.append(qmat_long)
    else:
        results = []


    if results:
        dfsnmf = pd.concat(results)
    else:
        dfsnmf = pd.DataFrame(columns=['Individual','Ancestry','Cluster','K'])

    dict_cross_entropy = {'K': range(2, max_K+1),'Cross-entropy': list_entropy}
    dprint(dict_cross_entropy)
    df_crossentropy = pd.DataFrame.from_dict(dict_cross_entropy)
    return dfsnmf, df_crossentropy, previous_qmat


##############################################################################################
# On-demand analyses launched from the buttons under the tables (genes, segments, SNPs).
# They use the rows currently displayed in the chosen table (AG Grid virtualRowData = rows
# after filtering and sorting), so that the analysis takes the table filters into account.
##############################################################################################

def message_figure(text):
    fig = empty_figure()
    fig.update_layout(annotations=[dict(text=text, x=0.5, y=0.5, xref="paper", yref="paper",
                                        showarrow=False, font=dict(size=16))])
    return fig



def analysis_level(level, title, subtitle, children):
    """Visual block grouping a level of analyses (2 = analyses launched from the tables, 3 = analyses
    launched from the results of level 2...): tinted background + colored vertical band
    (classes pe-level / pe-level<N> of assets/custom.css). className is never modified by the
    callbacks (which only toggle the style of the results), so the decoration is always kept."""
    header = html.Div([
        html.Span(str(level), className="pe-level-badge"),
        html.Span(title, className="pe-level-title"),
        html.Small(subtitle, className="pe-level-subtitle") if subtitle else None,
    ], className="pe-level-header")
    return html.Div([header, *children], className=f"pe-level pe-level{level}")


def analysis_bar(prefix, buttons, extra=None):
    """Zone of secondary analyses under the tables: blue buttons + number of rows analysed."""
    status = [dcc.Loading(html.Div(id=b.id + "-status"), type="circle") for b in buttons if isinstance(b, html.Button)]
    return html.Div([
        html.Div([*buttons, *(extra or []), *status],
                 style={"display": "flex", "alignItems": "center", "gap": "10px", "flexWrap": "wrap"}),
        html.Small(id=prefix + "-analysis-count", style={"color": "grey"}),
    ], style={"marginTop": "5px"})


def analysis_bar_genes():
    return analysis_bar("genes", [
        html.Button("Hierarchical clustering", id="run-clustering-genes", className="pe-btn-cta", n_clicks=0),
        html.Button("COG enrichment", id="run-cog-genes", className="pe-btn-cta", n_clicks=0),
        dcc.Dropdown(id="cog-comparison", options=COG_COMPARISONS_DEFAULT + COG_COMPARISONS_CONTRAST, value="core_vs_all",
                     clearable=False, style={"width": "420px"}),
        html.Button("Pan-GWAS", id="pangwas", className="pe-btn-cta", n_clicks=0, disabled=True,
                    title="Select a group of genomes first (PAV pattern)"),
    ])


def analysis_bar_segments():
    return analysis_bar("segments", [
        html.Button("Hierarchical clustering", id="run-clustering-segments", className="pe-btn-cta", n_clicks=0),
        html.Button("Pan-GWAS", id="pangwas-segments", className="pe-btn-cta", n_clicks=0, disabled=True,
                    title="Select a group of genomes first (PAV pattern)"),
    ])


def analysis_bar_snps():
    return analysis_bar("snps", [
        html.Button("Population structure", id="run-snmf", className="pe-btn-cta", n_clicks=0),
    ], extra=[
        html.Span("K max:", style={"marginLeft": "4px"}),
        dcc.Input(id="snmf-max-k", type="number", value=5, min=2, max=15, step=1, style={"width": "70px"}),
    ])


def table_rows(virtual_rows, rows):
    """Rows displayed in an AG Grid after filtering (virtualRowData), or all rows."""
    if virtual_rows is not None:
        return virtual_rows
    return rows or []


# The gene tables can hold tens of thousands of rows (62,783 x 21 columns for 13 rice genomes =
# ~37 MB of JSON): sending rowData + virtualRowData to the server at each click took minutes on a
# remote server and froze the browser. The browser now keeps only the cluster ids of the displayed
# rows and the number of rows (~0.5 MB), and the server callbacks receive this light copy.
def _light_rows_js(fields, displayed=True, with_flag=False):
    """JavaScript (clientside callback) building a light copy of an AG Grid table: only `fields`,
    stored by column, for the displayed rows (virtualRowData, after the filters) or for all the rows,
    + the number of displayed rows and of rows. with_flag: also returns the "table is filtered" flag."""
    rows_expr = ("(v !== undefined && v !== null) ? v : (r || [])" if displayed else "(r || [])")
    ret = "[light, Boolean(total && rows.length < total)]" if with_flag else "light"
    return """
function(v, r) {
    const rows = %s;
    const fields = %s;
    const cols = {};
    for (const f of fields) { cols[f] = new Array(rows.length); }
    for (let i = 0; i < rows.length; i++) {
        const x = rows[i] || {};
        for (const f of fields) { const val = x[f]; cols[f][i] = (val === undefined) ? null : val; }
    }
    const total = (r || []).length;
    const light = {cols: cols, n: rows.length, total: total};
    return %s;
}
""" % (rows_expr, json.dumps(list(fields)), ret)


def _register_light_rows(table, store, fields, displayed=True, flag_store=None, prevent_initial_call=False):
    outputs = [Output(store, "data")] + ([Output(flag_store, "data")] if flag_store else [])
    app.clientside_callback(
        _light_rows_js(fields, displayed, with_flag=bool(flag_store)),
        *outputs,
        Input(table, "virtualRowData"),
        Input(table, "rowData"),
        prevent_initial_call=prevent_initial_call,
    )


# The tables can hold tens of thousands of rows (62,783 x 21 columns for 13 rice genomes = ~37 MB of
# JSON): sending rowData + virtualRowData to the server at each click took minutes on a remote server
# and froze the browser. The browser keeps a light copy (the columns needed by the server) and the
# server callbacks receive it instead of the tables.
_register_light_rows("table_pangenes", "table_pangenes-light", ["ClutserID"], flag_store="table_pangenes-filtered")
_register_light_rows("table_coregenes", "table_coregenes-light", ["ClutserID"])
_register_light_rows("table_accessory", "table_accessory-light", ["ClutserID"])
_register_light_rows("table_segments_list", "table_segments_list-light", ["Node"])
_register_light_rows("table_snps_list", "table_snps_list-light", ["SNP"])
# Circos of the SNPs: all the rows of the 3 tables, only the columns drawn
for _t in ("table_snps_list", "table_snps_pattern", "table_snps_opposite"):
    _register_light_rows(_t, _t + "-circos", ["SNP", "Chrom", "Position", "Type"], displayed=False,
                         prevent_initial_call=True)


def light_rows(light):
    """Rows (list of dicts) of a light copy."""
    if not light:
        return []
    cols = light.get("cols")
    if cols is None:                          # old format: {"ids": [...]}
        return [{"ClutserID": i} for i in light.get("ids") or []]
    n = int(light.get("n") or 0)
    names = list(cols)
    return [{f: cols[f][i] for f in names} for i in range(n)]


def light_table_rows(light):
    """(virtual rows, all rows) rebuilt from a light copy of a table: the displayed rows with only the
    columns kept, and a list of all rows that only has the right length."""
    if not light:
        return None, None
    v = light_rows(light)
    r = [{}] * int(light.get("total") or 0)
    return v, r


def _register_count_callback(prefix, table, unit):
    # computed in the browser: a server callback received the whole table at each filter change
    app.clientside_callback(
        """
        function(v, r) {
            const n = (v !== undefined && v !== null) ? v.length : (r || []).length;
            const total = (r || []).length;
            let txt = "Analyses use the " + n + " %s displayed in the table above";
            if (total && n < total) { txt += " (filtered from " + total + ")"; }
            return txt;
        }
        """ % unit,
        Output(prefix + "-analysis-count", "children"),
        Input(table, "virtualRowData"),
        State(table, "rowData"),
        prevent_initial_call=True
    )


_register_count_callback("genes", "table_pangenes", "genes")
_register_count_callback("segments", "table_segments_list", "segments")


# ---------- Pan-GWAS on the segments of the pangenome graph (Scoary, same principle as for genes) ----------
SEGMENTS_PANGWAS_MAX_ROWS = 20000      # rows sent to the table (complete results: 'Download results')
SCOARY_ROARY_COLUMNS = ["Non-unique Gene name", "Annotation", "No. isolates", "No. sequences",
                        "Avg sequences per isolate", "Genome Fragment", "Order within Fragment",
                        "Accessory Fragment", "Accessory Order with Fragment", "QC", "Min group size nuc",
                        "Max group size nuc", "Avg group size nuc"]


def _segments_pangwas_compute(session, reference, specific_to, node_ids=None):
    """Scoary on the segment PAV matrix (<prefix>.node_pav.binary.csv) with trait = 1 for the genomes of
    specific_to. Segments with the same PAV pattern are tested once (one Scoary 'gene' per distinct pattern),
    then the results are given back to every segment. Returns (results dataframe, info dict).
    Writes <prefix>.pangwas.tsv (complete results) and <tmp>/<session>.scoary_results2.txt (read by the
    PAV matrix of segments to draw the p-values under the matrix)."""
    prefix = segments_clustering_prefix(session, reference)
    binary_file = prefix + ".node_pav.binary.csv"
    if not os.path.exists(binary_file) or os.path.getsize(binary_file) == 0:
        raise ValueError("No segment PAV matrix available.")
    df = pd.read_csv(binary_file, index_col=0)
    df.index = df.index.astype(str)
    df.columns = [str(c) for c in df.columns]
    df = df.loc[:, ~pd.Index(df.columns).duplicated()]
    if node_ids is not None:
        df = df[df.index.isin(set(str(n) for n in node_ids))]
    strains = list(df.columns)
    group = set(str(g) for g in specific_to or [])
    nb_group = sum(1 for s in strains if s in group)
    if nb_group == 0:
        raise ValueError("None of the genomes of the selected group is in the segment PAV matrix.")
    if nb_group == len(strains):
        raise ValueError("All the genomes are in the selected group: no genome left to compare with.")
    if df.empty:
        raise ValueError("No segment to analyse.")

    presence = df.fillna(0).values > 0
    nb_present = presence.sum(axis=1)
    informative = (nb_present > 0) & (nb_present < len(strains))   # core / absent segments: nothing to test
    presence = presence[informative]
    nodes = df.index[informative]
    info = {"nb_segments": int(len(df)), "nb_informative": int(len(nodes)), "nb_patterns": 0,
            "nb_group": nb_group, "nb_others": len(strains) - nb_group}
    empty = pd.DataFrame(columns=[c["field"] for c in columnDefs_pangwas_segments] + ["log_pval"])
    if len(nodes) == 0:
        return empty, info

    patterns, inverse = np.unique(presence, axis=0, return_inverse=True)
    inverse = np.asarray(inverse).ravel()
    pattern_ids = np.array([f"pattern_{i + 1}" for i in range(len(patterns))])
    info["nb_patterns"] = int(len(patterns))

    # Scoary input (Roary format: 14 first columns, then one column per genome, empty cell = absent)
    scoary_input = pd.DataFrame(np.where(patterns, "1", ""), columns=strains)
    for i, col in enumerate(SCOARY_ROARY_COLUMNS):
        scoary_input.insert(i, col, "")
    scoary_input.insert(0, "Gene", pattern_ids)
    scoary_input.to_csv(prefix + ".scoary_input.csv", index=False)
    with open(prefix + ".traits.csv", "w") as fh:
        fh.write(",Trait1\n")
        for strain in strains:
            fh.write(f"{strain},{1 if strain in group else 0}\n")

    out_dir = prefix + ".scoary_output"
    shutil.rmtree(out_dir, ignore_errors=True)
    os.makedirs(out_dir, exist_ok=True)
    t0 = time_module.time()
    res = subprocess.run([scoary_exe, "-g", prefix + ".scoary_input.csv", "-t", prefix + ".traits.csv", "-o", out_dir],
                         capture_output=True, text=True)
    logger.warning("Pan-GWAS of segments (Scoary, %d patterns for %d segments): %.1f s",
                   len(patterns), len(nodes), time_module.time() - t0)
    if res.returncode != 0:
        logger.warning("Scoary failed (segments): %s", (res.stderr or "")[-2000:])
        raise ValueError("Scoary failed: " + ((res.stderr or "").strip().splitlines() or ["unknown error"])[-1])
    result_files = sorted(glob.glob(out_dir + "/*results.csv"), key=os.path.getmtime)
    if not result_files:
        return empty, info
    df_res = pd.read_csv(result_files[-1], dtype={"Gene": str})
    df_res = df_res.drop(columns=[c for c in ("Non-unique Gene name", "Annotation") if c in df_res.columns])

    df_seg = pd.DataFrame({"Node": nodes, "Pattern": pattern_ids[inverse]})
    df_seg["Segments_with_pattern"] = df_seg.groupby("Pattern")["Node"].transform("size")
    df_seg = df_seg.merge(df_res.rename(columns={"Gene": "Pattern"}), on="Pattern", how="inner")

    # positions on the reference (table of segments, else node_positions.tsv) and size
    pos_cols = ["Node", "Chrom", "Start", "End", "Size"]
    df_pos = None
    for f in (prefix + ".segments_list.tsv", prefix + ".node_positions.tsv"):
        if os.path.exists(f) and os.path.getsize(f) > 0:
            df_pos = pd.read_csv(f, sep="\t", dtype={"Node": str, "Chrom": str})
            break
    if df_pos is not None and "Node" in df_pos.columns:
        df_pos = df_pos.drop_duplicates(subset="Node")[[c for c in pos_cols if c in df_pos.columns]]
        df_seg = df_seg.merge(df_pos, on="Node", how="left")
    for c in pos_cols[1:]:
        if c not in df_seg.columns:
            df_seg[c] = None

    df_seg["Naive_p"] = pd.to_numeric(df_seg["Naive_p"], errors="coerce")
    df_seg["log_pval"] = -np.log10(df_seg["Naive_p"].clip(lower=1e-300))
    df_seg["_start"] = pd.to_numeric(df_seg["Start"], errors="coerce")
    df_seg = df_seg.sort_values(["Naive_p", "Chrom", "_start"], na_position="last").drop(columns="_start")
    first = [c["field"] for c in columnDefs_pangwas_segments]
    df_seg = df_seg[first + [c for c in df_seg.columns if c not in first]]
    df_seg.to_csv(prefix + ".pangwas.tsv", sep="\t", index=False)
    # p-values shown under the PAV matrix of segments at its next redraw (same as scoary_results.txt for genes)
    df_seg[["Node", "Naive_p", "Bonferroni_p", "Odds_ratio"]].to_csv(
        tmp_dir + "/" + str(session) + ".scoary_results2.txt", index=False)
    return df_seg, info


def _segments_pangwas_figure(df):
    """Manhattan plot: -log10(naive p) along the reference (chromosomes side by side)."""
    if df is None or df.empty:
        return message_figure("No segment associated with the trait (naive p < 0.05)")
    d = df.copy()
    d["Start"] = pd.to_numeric(d["Start"], errors="coerce")
    d["End"] = pd.to_numeric(d["End"], errors="coerce")
    d = d[d["Start"].notna()]
    if d.empty:
        return message_figure("Associated segments have no position on the reference")
    d["Chrom"] = d["Chrom"].fillna("").astype(str)
    chroms = sorted(d["Chrom"].unique(), key=natural_key)
    fig = go.Figure()
    offset, tickvals = 0, []
    colors = ["#1f4e79", "#7e099b"]
    for i, chrom in enumerate(chroms):
        sub = d[d["Chrom"] == chrom]
        x = sub["Start"] + offset
        tickvals.append(offset + (sub["Start"].min() + sub["End"].max()) / 2)
        custom = sub[["Node", "Chrom", "Start", "Size", "Odds_ratio", "Naive_p", "Bonferroni_p"]].astype(str).values
        fig.add_trace(go.Scattergl(
            x=x, y=sub["log_pval"], mode="markers", name=chrom or "reference",
            marker=dict(size=7, color=colors[i % 2], opacity=0.8), customdata=custom,
            hovertemplate=("Segment %{customdata[0]}<br>Chrom %{customdata[1]}, start %{customdata[2]}"
                           "<br>Size %{customdata[3]} bp<br>Odds ratio %{customdata[4]}"
                           "<br>Naive p %{customdata[5]}<br>Bonferroni p %{customdata[6]}<extra></extra>")))
        offset += float(sub["End"].max() if sub["End"].notna().any() else sub["Start"].max())
    many = len(chroms) > 1
    fig.update_layout(
        title="Manhattan plot of the segments associated with the trait<br>(position of the segments on the reference genome)",
        showlegend=False, height=500,
        xaxis=dict(title="Chromosome of the reference" if many else "Position on the reference (bp)",
                   tickmode="array" if many else "auto", tickvals=tickvals if many else None,
                   ticktext=chroms if many else None),
        yaxis=dict(title="-log10(naive p-value)"))
    return fig


def _records_for_grid(df):
    # odds ratio = Inf when a cell of the 2x2 table is 0 (not valid JSON as a number)
    df = df.astype(object).where(pd.notna(df), None)
    for col in df.columns:
        df[col] = [("Inf" if v > 0 else "-Inf") if isinstance(v, float) and np.isinf(v) else v for v in df[col]]
    return df.to_dict("records")


@app.callback(
    Output("table_pangwas_segments", "rowData"),
    Output("pangwas_segments_figure", "figure"),
    Output("segments-pangwas-results", "style", allow_duplicate=True),
    Output("segments-pangwas-header", "children"),
    Output("pangwas-segments-status", "children"),
    Output("segments-clustering-results", "style", allow_duplicate=True),
    Input("pangwas-segments", "n_clicks"),
    State("table_segments_list-light", "data"),
    State("current_session", "value"),
    State("reference", "value"),
    State("specific_to", "value"),
    prevent_initial_call=True
)
def pangwas_segments(click, light, session, reference, specific_to):
    if not click or not session or not reference or not validate_session_id(session):
        raise PreventUpdate
    v1, r1 = light_table_rows(light)
    shown = {'display': 'block', 'paddingLeft': '15px'}
    hidden = {'display': 'none'}
    if not specific_to:
        return [], message_figure("No group of genomes selected"), shown, "Select a group of genomes first (PAV pattern).", "", hidden
    # same segments as the other analyses: those of the table when it is filtered, otherwise all the
    # segments analysed (chromosome and minimal size chosen above; the table itself may be truncated)
    node_ids, label = None, "all segments analysed"
    if r1 and v1 is not None and len(v1) < len(r1):
        node_ids = [str(r.get("Node")) for r in v1 if r.get("Node") is not None]
        label = "filtered segments"
    try:
        df, info = _segments_pangwas_compute(session, reference, specific_to, node_ids)
    except Exception as e:
        logger.warning("Pan-GWAS of segments: %s", e)
        return [], message_figure("Pan-GWAS not possible"), shown, f"Pan-GWAS not possible: {e}", "", hidden
    nb_patterns = df["Pattern"].nunique() if not df.empty else 0
    header = (f"Pan-GWAS (Scoary): association between segments and the {info['nb_group']} selected genomes "
              f"(trait = 1) vs the {info['nb_others']} other genomes (trait = 0) - {len(df):,} associated segments "
              f"({nb_patterns:,} PAV patterns), {info['nb_informative']:,} variable segments tested out of "
              f"{info['nb_segments']:,} ({label}, {info['nb_patterns']:,} distinct patterns)")
    if len(df) > SEGMENTS_PANGWAS_MAX_ROWS:
        header += f". Table: {SEGMENTS_PANGWAS_MAX_ROWS:,} best segments displayed, 'Download results' for the full list"
    return (_records_for_grid(df.head(SEGMENTS_PANGWAS_MAX_ROWS)), _segments_pangwas_figure(df),
            shown, header, "", hidden)


@app.callback(
    Output("download-pangwas-segments", "data"),
    Input("download_pangwas_segments", "n_clicks"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def download_pangwas_segments(n, session, reference):
    if not n or not session or not reference:
        raise PreventUpdate
    f = segments_clustering_prefix(session, reference) + ".pangwas.tsv"
    if not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="segments_pangwas.tsv")


# Pan-GWAS of segments only available when a group of genomes is selected (as for genes)
@app.callback(
    Output("pangwas-segments", "disabled"),
    Output("pangwas-segments", "title"),
    Input("specific_to", "value"),
)
def toggle_pangwas_segments_button(specific_to):
    if specific_to:
        return False, "Association between segments and the selected group of genomes (Scoary)"
    return True, "Select a group of genomes first (PAV pattern)"


# Results no longer valid when the group, the chromosome / size of segments or the project change
@app.callback(
    Output("segments-pangwas-results", "style", allow_duplicate=True),
    Input("specific_to", "value"),
    Input("segments_version", "data"),
    Input("current_session", "value"),
    prevent_initial_call=True
)
def hide_segments_pangwas_results(specific_to, version, session):
    if ctx.triggered_id == "specific_to" and session and validate_session_id(session):
        _unlink_quiet(tmp_dir + "/" + str(session) + ".scoary_results2.txt")
    return {'display': 'none'}
_register_count_callback("snps", "table_snps_list", "SNPs")


COG_COMPARISONS_DEFAULT = [
    {"label": "Core-genes vs all pangenes", "value": "core_vs_all"},
    {"label": "Accessory (shell) genes vs all pangenes", "value": "shell_vs_all"},
    {"label": "Strain-specific genes vs all pangenes", "value": "specific_vs_all"},
]
COG_COMPARISONS_CONTRAST = [
    {"label": "Core-genes vs strain-specific genes (direct contrast)", "value": "core_vs_specific"},
]


# Comparisons available for COG enrichment (sub-selection comparisons when a sub-selection exists)
# and Pan-GWAS only available when a group of genomes is selected
@app.callback(
    Output("cog-comparison", "options"),
    Output("cog-comparison", "value"),
    Output("pangwas", "disabled"),
    Output("pangwas", "title"),
    Input("table_pangenes-filtered", "data"),
    Input("specific_to", "value"),
    State("cog-comparison", "value"),
)
def toggle_subselection_buttons(filtered, specific_to, current):
    filtered = bool(filtered)
    options = list(COG_COMPARISONS_DEFAULT)
    if specific_to:
        options.append({"label": "Genes respecting the PAV pattern vs all pangenes", "value": "pattern_vs_all"})
    if filtered:
        options.append({"label": "Filtered pangenes vs all pangenes", "value": "filtered_vs_all"})
    options += COG_COMPARISONS_CONTRAST
    if specific_to:
        options.append({"label": "PAV pattern vs opposite pattern (direct contrast)", "value": "pattern_vs_opposite"})
    values = [o["value"] for o in options]
    value = current if current in values else "core_vs_all"
    gwas_ok = bool(specific_to)
    return (options, value, not gwas_ok,
            "Association between genes and the selected group of genomes (Scoary)" if gwas_ok
            else "Select a group of genomes first (PAV pattern)")


def cog_gene_sets(comparison, session, v_all, r_all, v_pat, r_pat, v_opp, r_opp):
    """Return (subset ids, background ids, subset label, background label) for the COG enrichment."""
    def ids_of(rows):
        return set(str(r.get("ClutserID")) for r in rows or [] if r.get("ClutserID") is not None)
    matrix = pd.read_csv(tmp_dir + "/" + str(session) + ".matrix01.tsv", sep="\t", index_col=0)
    matrix.columns = matrix.columns.astype(str)
    nb_present = (matrix.fillna(0) > 0).sum(axis=0)
    n = matrix.shape[0]
    present = set(nb_present[nb_present > 0].index)
    core = set(nb_present[nb_present == n].index)
    specific = set(nb_present[nb_present == 1].index)
    rest = "other genes of the pangenome"
    # "X vs all pangenes": Fisher test of X against all the other genes of the pangenome
    if comparison == "core_vs_specific":
        return core, specific, "core-genes", "strain-specific genes"
    if comparison == "pattern_vs_opposite":
        return (ids_of(table_rows(v_pat, r_pat)), ids_of(table_rows(v_opp, r_opp)),
                "genes respecting the PAV pattern", "genes respecting the opposite pattern")
    if comparison == "shell_vs_all":
        sub = present - core - specific
        return sub, present - sub, "accessory (shell) genes", rest
    if comparison == "specific_vs_all":
        return specific, present - specific, "strain-specific genes", rest
    if comparison == "pattern_vs_all":
        sub = ids_of(table_rows(v_pat, r_pat)) & present
        return sub, present - sub, "genes respecting the PAV pattern", rest
    if comparison == "filtered_vs_all":
        sub = ids_of(table_rows(v_all, r_all)) & present
        return sub, present - sub, "filtered pangenes", rest
    return core, present - core, "core-genes", rest


# Hide all on-demand results when a new project / selection of genomes is loaded
@app.callback(
    Output('genes-clustering-results', 'style', allow_duplicate=True),
    Output('genes-cog-results', 'style', allow_duplicate=True),
    Output('segments-clustering-results', 'style', allow_duplicate=True),
    Output('snps-snmf-results', 'style', allow_duplicate=True),
    Output('genes-pangwas-results', 'style', allow_duplicate=True),
    Output('repeats-clustering-results', 'style', allow_duplicate=True),
    Input('current_session', 'value'),
    prevent_initial_call=True
)
def hide_ondemand_results(session):
    hidden = {'display': 'none'}
    return hidden, hidden, hidden, hidden, hidden, hidden


# The gene tables change when a PAV pattern is applied: the COG results are no longer valid
@app.callback(
    Output('genes-cog-results', 'style', allow_duplicate=True),
    Output('genes-pangwas-results', 'style', allow_duplicate=True),
    Input('nb_of_selected_clusters', 'children'),
    prevent_initial_call=True
)
def hide_cog_results(_):
    return {'display': 'none'}, {'display': 'none'}


@app.callback(
    Output('sNMF', 'figure', allow_duplicate=True),
    Output('sNMF_cross_entropy', 'figure', allow_duplicate=True),
    Output('snps-snmf-results', 'style', allow_duplicate=True),
    Output('snps-snmf-header', 'children'),
    Output('PCA', 'figure', allow_duplicate=True),
    Output('run-snmf-status', 'children'),
    Output('iframe-snptree', 'src', allow_duplicate=True),
    Input('run-snmf', 'n_clicks'),
    State('table_snps_list-light', 'data'),
    State('snmf-max-k', 'value'),
    State('current_session', 'value'),
    State('dimension_pca', 'value'),
    State('colorizing_pca', 'value'),
    State('colorizing_pca', 'value'),
    prevent_initial_call=True
)
def run_snmf_on_selection(n_run, light, max_k, session, dimension_pca, colorizing_pca, colorizing_tree):
    v1, r1 = light_table_rows(light)
    return (*_run_snp_analyses(n_run, v1, r1, max_k, session, dimension_pca, colorizing_pca, colorizing_tree),)


def _run_snp_analyses(n_run, v1, r1, max_k, session, dimension_pca, colorizing_pca, colorizing_tree):
    """Population structure (sNMF) on demand, on the SNPs currently displayed in the selected
    table (after the filters applied in the table)."""
    if not session or not n_run:
        raise PreventUpdate
    shown = {'display': 'block', 'paddingLeft': '15px'}
    rows = table_rows(v1, r1)
    label = "filtered SNPs" if r1 and len(rows) < len(r1) else "all SNPs"
    ids = set(str(r.get("SNP")) for r in rows if r.get("SNP") is not None)
    vcf_file = tmp_dir + "/" + str(session) + ".selected_genomes.vcf"
    if not ids or not os.path.exists(vcf_file):
        return message_figure("No SNP to analyse"), empty_figure(), shown, "No SNP in the selected table (check the filters).", no_update, "", no_update

    # VCF restricted to the selected SNPs
    subset_vcf = tmp_dir + "/" + str(session) + ".snmf_subset.vcf"
    samples = []
    nb = 0
    with open(vcf_file) as fh, open(subset_vcf, "w") as out:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                out.write(line)
                continue
            parts = line.split("\t", 2)
            if len(parts) > 2 and f"{parts[0]}:{parts[1]}" in ids:
                out.write(line)
                nb += 1
    if nb < 2 or len(samples) < 3:
        return message_figure("Not enough data"), empty_figure(), shown, \
            f"sNMF not possible: {nb} SNPs x {len(samples)} genomes (at least 2 SNPs and 3 genomes required).", no_update, "", no_update

    prefix = tmp_dir + "/" + str(session)

    # ---- SNP-based distance tree (neighbour-joining on plink distances)
    tree_src = no_update
    for f in (prefix + ".dataset.tree", prefix + ".dataset.dist", prefix + ".dataset.dist.id"):
        if os.path.exists(f):
            os.remove(f)
    subprocess.run([plink2_exe, "--vcf", subset_vcf, "--max-alleles", "2", "--min-alleles", "2",
                    "--make-bed", "--out", prefix + ".dataset"], capture_output=True)
    subprocess.run([plink_exe, "--bfile", prefix + ".dataset", "--distance", "square",
                    "--allow-extra-chr", "--out", prefix + ".dataset"], capture_output=True)
    if os.path.exists(prefix + ".dataset.dist.id") and os.path.exists(prefix + ".dataset.dist"):
        try:
            from skbio import DistanceMatrix
            from skbio.tree import nj
            ids_tree = pd.read_csv(prefix + ".dataset.dist.id", sep=r"\s+", header=None, comment="#")[1].astype(str).tolist()
            D = np.loadtxt(prefix + ".dataset.dist")
            rooted_tree = nj(DistanceMatrix(D, ids_tree)).root_at_midpoint()
            with open(prefix + ".dataset.tree", "w") as f:
                f.write(str(rooted_tree))
        except Exception as e:
            print("SNP-based tree failed:", e)

    # ---- PCA with plink
    df_pca = pd.DataFrame(columns=['#IID', 'PC1', 'PC2', 'PC3'])
    for f in (prefix + ".plink.eigenvec", prefix + ".plink.eigenvec.tsv"):
        if os.path.exists(f):
            os.remove(f)
    subprocess.run([plink_exe, "--vcf", subset_vcf, "--pca", "--double-id", "--allow-extra-chr",
                    "--out", prefix + ".plink"], capture_output=True)
    if os.path.exists(prefix + ".plink.eigenvec"):
        df_eig = pd.read_csv(prefix + ".plink.eigenvec", sep=r"\s+", header=None)
        if df_eig.shape[1] >= 5:
            df_pca = pd.DataFrame({'#IID': df_eig[0].astype(str), 'PC1': df_eig[2], 'PC2': df_eig[3], 'PC3': df_eig[4]})
    df_meta = pd.DataFrame(columns=['Strain name'])
    if os.path.exists(prefix + ".snp_metadata.csv"):
        df_meta = fix_metadata_years(pd.read_csv(prefix + ".snp_metadata.csv"))
        df_meta['Strain name'] = df_meta['Strain name'].astype(str)
    df_base = pd.merge(df_pca, df_meta, left_on='#IID', right_on='Strain name', how='left')
    df_base['Strain name'] = df_base['Strain name'].fillna(df_base['#IID'])
    df_base.to_csv(prefix + ".pca_metadata_base.csv", index=False)

    max_K = max(2, int(max_k or 5))
    dfsnmf, df_crossentropy, qmat = compute_snmf(session, subset_vcf, samples, max_K)
    max_K = int(df_crossentropy["K"].max()) if not df_crossentropy.empty else max_K
    snmf_ok = not dfsnmf.empty

    # order of individuals: SNP-based tree when available
    individual_order = []
    tree_file = tmp_dir + "/" + str(session) + ".dataset.tree"
    if os.path.exists(tree_file):
        try:
            from skbio import TreeNode
            individual_order = [tip.name for tip in TreeNode.read(tree_file).tips()]
        except Exception as e:
            print("Could not read SNP tree:", e)
    if not individual_order and snmf_ok:
        individual_order = list(dict.fromkeys(dfsnmf["Individual"].astype(str)))

    if not snmf_ok:
        fig_snmf = message_figure("sNMF failed (try with more SNPs or a lower K max)")
        fig_cross_entropy = empty_figure()
    else:
      fig_snmf = px.bar(dfsnmf, x="Individual", y="Ancestry", color="Cluster",
                      category_orders={"Individual": individual_order,
                                       "Cluster": sorted(dfsnmf["Cluster"].astype(str).unique(), key=natural_key)},
                      color_discrete_map=population_color_map(dfsnmf["Cluster"]),
                      facet_row="K", height=800)
      fig_snmf.update_layout(title="Population structure (by sNMF) for different K", barmode='stack', showlegend=True)
      fig_cross_entropy = px.line(df_crossentropy, x="K", y="Cross-entropy", markers=True, height=370,
                                title=f"Cross-entropy criterion of the sNMF runs (K=2 to K={max_K})")
      fig_cross_entropy.update_layout(margin=dict(l=10, r=10, t=50, b=10))

    # update the population assignment used to colorize the PCA
    fig_pca = no_update
    base = prefix + ".pca_metadata_base.csv"
    if os.path.exists(base):
        df_base = pd.read_csv(base)
        if qmat.empty:
            qmat = pd.DataFrame({'Individual': df_base['Strain name'], 'Assigned_to_pop': 'sNMF failed', 'max_prop': np.nan})
        q = qmat[['Individual', 'Assigned_to_pop', 'max_prop']].copy()
        q['Individual'] = q['Individual'].astype(str)
        df_new = pd.merge(df_base, q, left_on='Strain name', right_on='Individual', how='left')
        df_new['Assigned_to_pop'] = df_new['Assigned_to_pop'].fillna('NA')
        df_new['Individual'] = df_new['Individual'].fillna(df_new['Strain name'])
        df_new.to_csv(tmp_dir + "/" + str(session) + ".metadata.txt")
        fig_pca = pca(dimension_pca or "3D", colorizing_pca, session)
        try:
            tree_src = tree(colorizing_tree or "Population as defined by sNMF", session)
        except PreventUpdate:
            pass

    header = f"Population structure (sNMF, K=2 to {max_K}), PCA and SNP-based tree computed on {nb} SNPs ({label}) x {len(samples)} genomes"
    return fig_snmf, fig_cross_entropy, shown, header, fig_pca, "", tree_src



##############################################################################################
# Haplotype network from the PAV matrix used for the hierarchical clustering (genes / segments)
# Same tools as for the repeats (MLVA): haplotype_network.py (distances + minimum spanning tree)
# and draw_haplotype_network.plot_haplotype_network (pie charts).
##############################################################################################

def pav_haplotype_color_options(session):
    options = ["HierarchicalClustering"]
    try:
        df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv", nrows=1))
        options += [c for c in df_metadata.columns.tolist()
                    if c not in ("Strain name", "HierarchicalClustering") and not c.startswith("Unnamed")]
    except Exception as e:
        print("Could not read metadata for haplotype network:", e)
    return options


def build_haplotype_network(values, session, out_prefix, color_by, recompute, unit, group_label=None, group_map=None,
                            group_colors=None, label_mode="haplotype"):
    """Haplotype network (same tools as for the repeats) from a matrix rows = genomes, columns = markers.
    Genomes with identical rows form a haplotype; distance between haplotypes = Manhattan distance
    (number of differences for 0/1 values); network = minimum spanning tree (haplotype_network.py).
    Pie charts colored by group_map (when color_by == group_label) or by a metadata column.
    Returns (img src, info text)."""
    values = values.copy()
    values.index = values.index.astype(str)
    profiles = values.astype(str).agg("_".join, axis=1)
    haplo_ids = {p: f"haplo{i}" for i, p in enumerate(profiles.unique(), start=1)}
    df_strains = pd.DataFrame({"Strain_name": values.index, "Haplotype": profiles.map(haplo_ids).values})
    nb_haplo = len(haplo_ids)
    info = f"{nb_haplo} haplotypes for {values.shape[0]} genomes, based on {values.shape[1]} {unit}."
    if nb_haplo < 2:
        return "", info + " A network requires at least 2 different haplotypes."

    network_csv = out_prefix + ".haplotype_network.csv"
    if recompute or not os.path.exists(network_csv):
        first = ~profiles.duplicated().values
        df_haplo = values.loc[first].copy()
        df_haplo.index = [haplo_ids[p] for p in profiles[first].values]
        df_haplo.columns = range(df_haplo.shape[1])
        df_haplo.to_csv(out_prefix + ".haplotypes.txt")
        if os.path.exists(network_csv):
            os.remove(network_csv)
        cmd_args = ["python", "haplotype_network.py", "-i", out_prefix + ".haplotypes.txt", "-o", out_prefix]
        with open(tmp_dir + "/haplotype_network.log", "a") as log_file:
            subprocess.run(cmd_args, stdout=log_file, stderr=subprocess.STDOUT)
        df_strains.to_csv(out_prefix + ".strain_haplotypes.csv", index=False)
    if not os.path.exists(network_csv):
        return "", info + " The haplotype network could not be computed."

    # colors of the pie charts: group (clusters, sNMF populations) or any metadata
    df_meta = df_strains.copy()
    label = color_by or group_label or "Country"
    if group_label is not None and label == group_label:
        df_meta[label] = df_meta["Strain_name"].map(group_map or {})
    else:
        df_metadata = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
        mapping = dict(zip(df_metadata["Strain name"].astype(str), df_metadata[label])) if label in df_metadata.columns else {}
        df_meta[label] = df_meta["Strain_name"].map(mapping)
        if label == "Country":
            df_meta[label] = df_meta[label].map(lambda v: str(v).split(":", 1)[0].strip() if pd.notna(v) else v)
    df_meta.to_csv(out_prefix + ".haplotype_metadata.csv", index=False)
    if group_label is not None and label == group_label and group_colors is not None:
        origin_colors = dict(group_colors)
    else:
        origin_colors = category_color_map(df_meta[label])

    try:
        fig, ax, G, pos = plot_haplotype_network(
            network_csv,
            out_prefix + ".haplotype_metadata.csv",
            sample_col="Strain_name",
            haplotype_col="Haplotype",
            origin_col=label,
            scale=18,
            distance_transform="sqrt",
            min_visual_distance=2.5,
            node_size_min=0.01,
            node_size_max=0.08,
            show_labels=True,
            show_weights=True,
            origin_colors=origin_colors
        )
    except Exception as e:
        return "", info + f" Drawing of the network failed: {e}"
    if label_mode == "genomes":
        # replace the haplotype names by the names of the genomes carrying them
        genomes = df_strains.groupby("Haplotype")["Strain_name"].apply(list).to_dict()
        for text in ax.texts:
            names = genomes.get(text.get_text())
            if names:
                shown = names[:8] + ([f"+{len(names) - 8} others"] if len(names) > 8 else [])
                text.set_text("\n".join(shown))
                text.set_fontsize(7)
    svg = matplotlib_to_svg(fig)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode()).decode(), info


def build_pav_haplotype_network(matrix_file, clusters_file, session, out_prefix, color_by, recompute, unit, label_mode="haplotype"):
    """Haplotype network from the 0/1 PAV matrix used for the clustering (rows = genomes)."""
    if not os.path.exists(matrix_file) or not os.path.exists(clusters_file):
        return "", ""
    matrix = pd.read_csv(matrix_file, sep="\t", index_col=0)
    # converted in one block (a column-by-column apply takes ~10 s on 50,000 genes)
    _num = pd.to_numeric(pd.Series(matrix.to_numpy().ravel()), errors="coerce").to_numpy(dtype=float)
    binary = pd.DataFrame((np.nan_to_num(_num.reshape(matrix.shape)) > 0).astype(int),
                          index=matrix.index, columns=matrix.columns)
    df_clusters = pd.read_csv(clusters_file, sep="\t")
    clusters = {str(k): f"Cluster {v}" for k, v in zip(df_clusters["strain"], df_clusters["HierarchicalClustering"])}
    # same colors as in the PCoA and the tree (colors of the cluster numbers)
    group_colors = {f"Cluster {k}": c for k, c in category_color_map(df_clusters["HierarchicalClustering"]).items()}
    return build_haplotype_network(binary, session, out_prefix, color_by, recompute, unit,
                                   group_label="HierarchicalClustering", group_map=clusters,
                                   group_colors=group_colors, label_mode=label_mode)


def snp_allele_matrix(vcf_file):
    """Rows = genomes, columns = SNPs, value = number of Alt alleles (allele index for multi-allelic).
    SNPs with missing data in at least one genome are removed. Returns (matrix, nb removed)."""
    samples, cols, rows = [], [], []
    with open(vcf_file) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            fmt = parts[8].split(":")
            gt_i = fmt.index("GT") if "GT" in fmt else 0
            vals = []
            for v in parts[9:]:
                fields = v.split(":")
                alleles = re.split(r"[/|]", fields[gt_i] if gt_i < len(fields) else ".")
                if any(x in (".", "") for x in alleles):
                    vals.append(np.nan)
                else:
                    vals.append(sum(int(x) for x in alleles))
            cols.append(f"{parts[0]}:{parts[1]}")
            rows.append(vals)
    df = pd.DataFrame(rows, index=cols, columns=samples)
    complete = df.notna().all(axis=1)
    return df[complete].astype(int).T, int((~complete).sum())


@app.callback(
    Output('haplo-network-genes', 'src'),
    Output('haplo-network-genes-info', 'children'),
    Input('table_clustering_assignation', 'rowData'),
    Input('colorizing_tree1', 'value'),
    Input('haplo-labels-genes', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def haplotype_network_genes(rowData, color_by, label_mode, session):
    if not session or not rowData:
        return "", ""
    recompute = ctx.triggered_id == 'table_clustering_assignation'
    prefix = tmp_dir + "/" + str(session)
    return build_pav_haplotype_network(prefix + ".matrix01.filtered.tsv", prefix + ".clusters.tsv",
                                       session, prefix + ".genes", color_by, recompute, "genes", label_mode)


@app.callback(
    Output('pcoa', 'figure', allow_duplicate=True),
    Input('colorizing_tree1', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def recolor_pcoa_genes(color_by, session):
    f = tmp_dir + "/" + str(session) + ".pcoa_coordinates.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return build_colored_pcoa(f, session, color_by, GENES_ORDINATION_TITLE)


@app.callback(
    Output('haplo-network-segments', 'src'),
    Output('haplo-network-segments-info', 'children'),
    Input('table_clustering_assignation-segments', 'rowData'),
    Input('colorizing_tree1-segments', 'value'),
    Input('haplo-labels-segments', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def haplotype_network_segments(rowData, color_by, label_mode, session, reference):
    if not session or not reference or not rowData:
        return "", ""
    recompute = ctx.triggered_id == 'table_clustering_assignation-segments'
    prefix = segments_clustering_prefix(session, reference)
    return build_pav_haplotype_network(prefix + ".matrix01.tsv", prefix + ".clusters.tsv",
                                       session, prefix + ".haplo", color_by, recompute, "segments", label_mode)


@app.callback(
    Output('pcoa-segments', 'figure', allow_duplicate=True),
    Input('colorizing_tree1-segments', 'value'),
    State('current_session', 'value'),
    State('reference', 'value'),
    prevent_initial_call=True
)
def recolor_pcoa_segments(color_by, session, reference):
    if not session or not reference or not os.path.exists(segments_clustering_prefix(session, reference) + ".pcoa_coordinates.tsv"):
        raise PreventUpdate
    return build_segments_pcoa_figure(session, reference, color_by)


@app.callback(
    Output('haplo-network-snps', 'src'),
    Output('haplo-network-snps-info', 'children'),
    Input('snps-snmf-header', 'children'),
    Input('colorizing_pca', 'value'),
    Input('haplo-labels-snps', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def haplotype_network_snps(header, color_by, label_mode, session):
    """Haplotype network based on the alleles of the SNPs used for the population structure analysis."""
    if not session:
        raise PreventUpdate
    prefix = tmp_dir + "/" + str(session)
    vcf_file = prefix + ".snmf_subset.vcf"
    if not os.path.exists(vcf_file):
        return "", ""
    recompute = ctx.triggered_id == 'snps-snmf-header'
    values, nb_missing = snp_allele_matrix(vcf_file)
    if values.shape[1] == 0:
        return "", "No SNP without missing data: the haplotype network cannot be computed."
    populations = {}
    if os.path.exists(prefix + ".metadata.txt"):
        df_pop = fix_metadata_years(pd.read_csv(prefix + ".metadata.txt"))
        if {"Strain name", "Assigned_to_pop"}.issubset(df_pop.columns):
            populations = dict(zip(df_pop["Strain name"].astype(str), df_pop["Assigned_to_pop"].astype(str)))
    src, info = build_haplotype_network(values, session, prefix + ".snps", color_by or "Population as defined by sNMF", recompute, "SNPs",
                                        group_label="Population as defined by sNMF", group_map=populations,
                                        group_colors=population_color_map(populations.values()), label_mode=label_mode)
    if nb_missing:
        info += f" {nb_missing} SNPs with missing data were ignored."
    return src, info


def snmf_assignation_records(session):
    f = tmp_dir + "/" + str(session) + ".metadata.txt"
    if not os.path.exists(f):
        return []
    df = pd.read_csv(f)
    if not {"Strain name", "Assigned_to_pop"}.issubset(df.columns):
        return []
    out = pd.DataFrame({
        "strain": df["Strain name"].astype(str),
        "population": df["Assigned_to_pop"].astype(str),
        "ancestry": df["max_prop"].round(3) if "max_prop" in df.columns else None,
    })
    out = out.sort_values("population", key=lambda c: c.map(natural_key))
    return out.to_dict("records")


@app.callback(
    Output("table_snmf_assignation", "rowData"),
    Output("table_snmf_assignation", "columnDefs"),
    Input("snps-snmf-header", "children"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_snmf_assignation(header, session):
    if not session:
        raise PreventUpdate
    rows = snmf_assignation_records(session)
    cmap = population_color_map([r["population"] for r in rows])
    column_defs = [
        {"field": "strain", "flex": 2, "minWidth": 120},
        {"field": "population", "headerName": "Population", "flex": 1, "minWidth": 90,
         "cellStyle": {"styleConditions": [
             {"condition": f"params.value == '{pop}'", "style": {"backgroundColor": col, "color": "white", "fontWeight": "bold"}}
             for pop, col in cmap.items()]}},
        {"field": "ancestry", "headerName": "Ancestry", "flex": 1, "minWidth": 80},
    ]
    return rows, column_defs


@app.callback(
    Output("download-snmf-assignation", "data"),
    Input("download_table_snmf_assignation", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_snmf_assignation(n, session):
    rows = snmf_assignation_records(session)
    if not rows:
        raise PreventUpdate
    return dcc.send_data_frame(pd.DataFrame(rows).to_csv, "snmf_assignation.tsv", sep="\t", index=False)


# Geographic distribution of the sNMF populations (same map as for the hierarchical clustering of genes)
@app.callback(
    Output("geo_pie_snmf", "children"),
    Input("snps-snmf-header", "children"),
    Input("map_location_mode", "value"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_geo_pie_snmf(header, location_mode, session):
    if not session:
        raise PreventUpdate
    rows = [r for r in snmf_assignation_records(session)
            if r.get("population") not in ("NA", "sNMF failed") and not is_missing_category(r.get("population"))]
    if not rows:
        return html.Div("sNMF not computed yet (or failed).", style={"padding": "20px"})
    df_pop = pd.DataFrame({"strain": [r["strain"] for r in rows],
                           "HierarchicalClustering": [r["population"] for r in rows]})
    return build_geo_pie_clusters(session, map_id="geo_pie_snmf_map", df_clusters=df_pop,
                                  group_color_map=population_color_map, group_word="", location_mode=location_mode)


# Cluster column of the assignation tables colored as in the PCoA / tree / haplotype network
def _cluster_column_defs(rows):
    cmap = category_color_map([r.get("HierarchicalClustering") for r in rows or []])
    return [
        {"field": "strain", "flex": 2, "minWidth": 120},
        {"field": "HierarchicalClustering", "headerName": "Cluster", "flex": 1, "minWidth": 80,
         "cellStyle": {"styleConditions": [
             {"condition": f"String(params.value) == '{k}'", "style": {"backgroundColor": c, "color": "white", "fontWeight": "bold"}}
             for k, c in cmap.items()]}},
    ]


@app.callback(
    Output("table_clustering_assignation", "columnDefs"),
    Input("table_clustering_assignation", "rowData"),
    prevent_initial_call=True
)
def color_cluster_assignation_genes(rows):
    return _cluster_column_defs(rows)


@app.callback(
    Output("table_clustering_assignation-segments", "columnDefs"),
    Input("table_clustering_assignation-segments", "rowData"),
    prevent_initial_call=True
)
def color_cluster_assignation_segments(rows):
    return _cluster_column_defs(rows)


##############################################################################################
# Repeats (MLVA): hierarchical clustering, PCoA, tree and haplotype network on the repeat numbers
##############################################################################################

def vntr_table_records(df_vntr):
    """One row per VNTR locus with the number of alleles, the range of repeat numbers and the
    Hunter-Gaston diversity index (HGDI) computed on the selected genomes."""
    strains = [c for c in df_vntr.columns if c not in ("ID", "Repeat", "Flanking")]
    records = []
    for _, row in df_vntr.iterrows():
        vals = pd.to_numeric(row[strains], errors="coerce").dropna()
        n = len(vals)
        counts = vals.value_counts()
        hgdi = 1 - (counts * (counts - 1)).sum() / (n * (n - 1)) if n > 1 else None
        records.append({
            "ID": str(row["ID"]),
            "Repeat": row.get("Repeat"),
            "Nb_alleles": int(vals.nunique()),
            "Min_repeats": float(vals.min()) if n else None,
            "Max_repeats": float(vals.max()) if n else None,
            "HGDI": round(float(hgdi), 3) if hgdi is not None else None,
            "Flanking": row.get("Flanking"),
        })
    return records


def repeats_loci(selected, v_rows, rows):
    """Loci used by the heatmap / analyses: ticked loci if any, else loci displayed in the table."""
    if selected:
        return selected, "ticked"
    return table_rows(v_rows, rows), "displayed"


def repeats_prefix(session):
    return tmp_dir + "/" + str(session) + ".repeats"


def repeats_matrix(session, selected_loci):
    """Rows = genomes, columns = selected VNTR loci, values = number of repeats."""
    f = tmp_dir + "/" + str(session) + ".vntr_matrix.tsv"
    if not os.path.exists(f):
        return None
    df = pd.read_csv(f, sep="\t")
    if selected_loci is not None:
        ids = {str(r.get("ID")) for r in selected_loci}
        df = df[df["ID"].astype(str).isin(ids)]
    df = df.set_index(df["ID"].astype(str)).drop(columns=[c for c in ("ID", "Repeat", "Flanking") if c in df.columns])
    df = df.apply(pd.to_numeric, errors="coerce").dropna(axis=0, how="any")
    m = df.T
    m.index = m.index.astype(str)
    m.index.name = "strain"
    return m


@app.callback(
    Output("clustering-parameter-label-repeats", "children"),
    Output("clustering-parameter-repeats", "type"),
    Output("clustering-parameter-repeats", "value"),
    Output("clustering-parameter-repeats", "min"),
    Output("clustering-parameter-repeats", "max"),
    Output("clustering-parameter-repeats", "step"),
    Output("clustering-parameter-help-repeats", "children"),
    Input("clustering-method-repeats", "value"),
    State("repeats-distance", "value"),
    prevent_initial_call=True
)
def update_clustering_parameter_repeats(method, metric):
    if method == "distance":
        return "Threshold", "number", 0.20, 0, 1, 0.01, "Height at which the tree is cut, as a fraction of the tree height (0-1)."
    return "Number of clusters", "number", 2, 2, None, 1, "Number of clusters to generate."


@app.callback(
    Output("repeats-analysis-count", "children"),
    Output("nb_of_vntr_table", "children"),
    Input("mlva_table", "virtualRowData"),
    Input("mlva_table", "selectedRows"),
    State("mlva_table", "rowData"),
    prevent_initial_call=True
)
def count_repeats(v_rows, selected, rows):
    loci, mode = repeats_loci(selected, v_rows, rows)
    total = len(rows or [])
    if mode == "ticked":
        txt = f"Analyses use the {len(loci)} loci ticked in the table above"
    else:
        txt = f"Analyses use the {len(loci)} loci displayed in the table above"
        if total and len(loci) < total:
            txt += f" (filtered from {total})"
    title = f"VNTR loci: {total} loci" + (f" ({len(selected)} ticked)" if selected else "")
    return txt, title


# "Select all" (loci displayed after filtering) / "Deselect all" for the VNTR table
app.clientside_callback(
    """
    function(n_select, n_deselect, v_rows, rows) {
        const dc = window.dash_clientside;
        const trig = (((dc.callback_context.triggered || [])[0] || {}).prop_id || "").split(".")[0];
        if (trig === "select-all-vntr") { return v_rows || rows || []; }
        if (trig === "deselect-all-vntr") { return []; }
        throw dc.PreventUpdate;
    }
    """,
    Output("mlva_table", "selectedRows"),
    Input("select-all-vntr", "n_clicks"),
    Input("deselect-all-vntr", "n_clicks"),
    State("mlva_table", "virtualRowData"),
    State("mlva_table", "rowData"),
    prevent_initial_call=True
)


@app.callback(
    Output('pcoa-repeats', 'figure'),
    Output('table_clustering_assignation-repeats', 'rowData'),
    Output('iframe-content-repeats', 'src'),
    Output('colorizing-repeats', 'options'),
    Output('repeats-clustering-results', 'style'),
    Output('repeats-clustering-header', 'children'),
    Output('run-clustering-repeats-status', 'children'),
    Input('run-clustering-repeats', 'n_clicks'),
    Input('recalculate-clustering-repeats', 'n_clicks'),
    State('mlva_table', 'selectedRows'),
    State('mlva_table', 'virtualRowData'),
    State('mlva_table', 'rowData'),
    State('clustering-method-repeats', 'value'),
    State('clustering-parameter-repeats', 'value'),
    State('repeats-distance', 'value'),
    State('current_session', 'value'),
    State('colorizing-repeats', 'value'),
    prevent_initial_call=True
)
def update_clustering_repeats(n_run, n_recalc, selected, v_rows, rows, method, parameter, metric, session, color_by):
    selected_loci, _ = repeats_loci(selected, v_rows, rows)
    if not session or not (n_run or n_recalc):
        raise PreventUpdate
    shown = {'display': 'block'}
    m = repeats_matrix(session, selected_loci)
    if m is None or m.shape[0] < 3 or m.shape[1] < 1:
        n = 0 if m is None else m.shape[1]
        g = 0 if m is None else m.shape[0]
        return message_figure("Not enough data"), [], "", no_update, shown, \
            f"Clustering not possible: {n} loci x {g} genomes (at least 1 locus and 3 genomes required).", ""
    prefix = repeats_prefix(session)
    m.to_csv(prefix + ".matrix.tsv", sep="\t")
    method = method or "maxclust"
    if parameter is None:
        parameter = 2 if method == "maxclust" else 0.20
    if method == "maxclust":
        parameter = max(2, min(int(parameter), m.shape[0]))
    try:
        analyze_pav_matrix(input_file=prefix + ".matrix.tsv", distance_output=prefix + ".distance.tsv",
                           cluster_output=prefix + ".clusters.tsv", pcoa_output=prefix + ".pcoa_coordinates.tsv",
                           newick_output=prefix + ".tree.nwk", pcoa_plot=None, dendrogram_plot=None,
                           cluster_distance_threshold=parameter, clustering_method="average",
                           criterion=method, metric=metric or "hamming",
                           # same hierarchical method as for the genes and segments (hclust "ward.D"),
                           # on the distance chosen by the user
                           r_hclust_method=GENES_TREE_HCLUST_METHOD, tree_metric=metric or "hamming",
                           relative_threshold=True)
    except Exception as e:
        return message_figure("Clustering failed"), [], "", no_update, shown, f"Clustering failed: {e}", ""
    rows = pd.read_csv(prefix + ".clusters.tsv", sep="\t")[["strain", "HierarchicalClustering"]].to_dict("records")
    dist_label = "Manhattan distance" if metric == "cityblock" else "categorical distance"
    fig = build_colored_pcoa(prefix + ".pcoa_coordinates.tsv", session, color_by, f"PCoA based on {dist_label} (repeats)")
    tree_src = build_cluster_tree_html(prefix + ".tree.nwk", prefix + ".clusters.tsv", session,
                                       color_by or "HierarchicalClustering", "assets/tree_repeats." + str(session))
    options = ["HierarchicalClustering"] + [o for o in pav_haplotype_color_options(session) if o != "HierarchicalClustering"]
    header = (f"Hierarchical clustering ({dist_label}, Ward \"{GENES_TREE_HCLUST_METHOD}\") computed on "
              f"{m.shape[1]} VNTR loci x {m.shape[0]} genomes")
    return fig, rows, tree_src, options, shown, header, ""


@app.callback(
    Output('pcoa-repeats', 'figure', allow_duplicate=True),
    Output('iframe-content-repeats', 'src', allow_duplicate=True),
    Input('colorizing-repeats', 'value'),
    State('repeats-distance', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def recolor_repeats(color_by, metric, session):
    prefix = repeats_prefix(session)
    if not session or not os.path.exists(prefix + ".pcoa_coordinates.tsv"):
        raise PreventUpdate
    dist_label = "Manhattan distance" if metric == "cityblock" else "categorical distance"
    fig = build_colored_pcoa(prefix + ".pcoa_coordinates.tsv", session, color_by, f"PCoA based on {dist_label} (repeats)")
    tree_src = build_cluster_tree_html(prefix + ".tree.nwk", prefix + ".clusters.tsv", session,
                                       color_by or "HierarchicalClustering", "assets/tree_repeats." + str(session))
    return fig, tree_src


@app.callback(
    Output('haplo-network-repeats', 'src'),
    Output('haplo-network-repeats-info', 'children'),
    Input('table_clustering_assignation-repeats', 'rowData'),
    Input('colorizing-repeats', 'value'),
    Input('haplo-labels-repeats', 'value'),
    State('current_session', 'value'),
    prevent_initial_call=True
)
def haplotype_network_repeats(rows, color_by, label_mode, session):
    if not session or not rows:
        return "", ""
    prefix = repeats_prefix(session)
    if not os.path.exists(prefix + ".matrix.tsv"):
        return "", ""
    recompute = ctx.triggered_id == 'table_clustering_assignation-repeats'
    m = pd.read_csv(prefix + ".matrix.tsv", sep="\t", index_col=0).astype(int)
    df_clusters = pd.read_csv(prefix + ".clusters.tsv", sep="\t")
    clusters = {str(k): f"Cluster {v}" for k, v in zip(df_clusters["strain"], df_clusters["HierarchicalClustering"])}
    group_colors = {f"Cluster {k}": c for k, c in category_color_map(df_clusters["HierarchicalClustering"]).items()}
    return build_haplotype_network(m, session, prefix, color_by, recompute, "VNTR loci",
                                   group_label="HierarchicalClustering", group_map=clusters,
                                   group_colors=group_colors, label_mode=label_mode)


@app.callback(
    Output("table_clustering_assignation-repeats", "columnDefs"),
    Input("table_clustering_assignation-repeats", "rowData"),
    prevent_initial_call=True
)
def color_cluster_assignation_repeats(rows):
    return _cluster_column_defs(rows)


@app.callback(
    Output("download-assignation-repeats", "data"),
    Input("download_table_assignation-repeats", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_assignation_repeats(n, session):
    f = repeats_prefix(session) + ".clusters.tsv"
    if not os.path.exists(f):
        raise PreventUpdate
    df = pd.read_csv(f, sep="\t")[["strain", "HierarchicalClustering"]]
    return dcc.send_data_frame(df.to_csv, "repeats_cluster_assignation.tsv", sep="\t", index=False)


##############################################################################################
# Download of the trees in Newick format (gene / segment / VNTR hierarchical clustering,
# SNP-based neighbour-joining tree)
##############################################################################################
def _send_newick(path, filename):
    """Send a Newick file as it was written by the clustering (one tree, ending with ';')."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        raise PreventUpdate
    with open(path) as fh:
        newick = fh.read().strip()
    if not newick:
        raise PreventUpdate
    if not newick.endswith(";"):
        newick += ";"
    return dcc.send_string(newick + "\n", filename)


@app.callback(
    Output("download-tree-newick-genes", "data"),
    Input("download_tree_newick_genes", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_tree_newick_genes(n, session):
    if not n or not session:
        raise PreventUpdate
    return _send_newick(tmp_dir + "/" + str(session) + ".pav_jaccard_tree.nwk", "genes_hierarchical_clustering_tree.nwk")


@app.callback(
    Output("download-tree-newick-segments", "data"),
    Input("download_tree_newick_segments", "n_clicks"),
    State("current_session", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def download_tree_newick_segments(n, session, reference):
    if not n or not session:
        raise PreventUpdate
    return _send_newick(segments_clustering_prefix(session, reference) + ".pav_jaccard_tree.nwk",
                        "segments_hierarchical_clustering_tree.nwk")


@app.callback(
    Output("download-tree-newick-repeats", "data"),
    Input("download_tree_newick_repeats", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_tree_newick_repeats(n, session):
    if not n or not session:
        raise PreventUpdate
    return _send_newick(repeats_prefix(session) + ".tree.nwk", "repeats_hierarchical_clustering_tree.nwk")


@app.callback(
    Output("download-tree-newick-snps", "data"),
    Input("download_tree_newick_snps", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_tree_newick_snps(n, session):
    if not n or not session:
        raise PreventUpdate
    return _send_newick(tmp_dir + "/" + str(session) + ".dataset.tree", "snp_based_distance_tree.nwk")


##############################################################################################
# Circos of the SNP tab: SNP / indel density and variants of the pattern tables on the
# sequences of the VCF (lengths from the ##contig lines, else the last variant position)
##############################################################################################
SNP_CIRCOS_COLORS = {"snps": "#10B981", "indels": "#8B5CF6", "pattern": "red", "opposite": "purple"}


def vcf_contig_layout(vcf_file, df_list):
    lengths, order = {}, []
    if os.path.exists(vcf_file):
        with open(vcf_file) as fh:
            for line in fh:
                if line.startswith("##contig="):
                    m_id = re.search(r"ID=([^,>]+)", line)
                    m_len = re.search(r"length=(\d+)", line)
                    if m_id:
                        order.append(m_id.group(1))
                        if m_len:
                            lengths[m_id.group(1)] = int(m_len.group(1))
                elif line.startswith("#CHROM") or not line.startswith("#"):
                    break
    if df_list is not None and not df_list.empty:
        max_pos = df_list.groupby(df_list["Chrom"].astype(str))["Position"].max().to_dict()
        for chrom, pos in max_pos.items():
            if chrom not in order:
                order.append(chrom)
            lengths[chrom] = max(lengths.get(chrom, 0), int(pos) + 1)
    chroms = [c for c in order if lengths.get(c)]
    if df_list is not None and not df_list.empty:
        with_variants = set(df_list["Chrom"].astype(str))
        chroms = [c for c in chroms if c in with_variants]
    return [{"id": c, "label": c if len(chroms) <= 10 else "", "len": lengths[c], "color": "#9aa5b1"} for c in chroms]


def variant_density(rows, layout, bin_size):
    lengths = {b["id"]: b["len"] for b in layout}
    counts = {}
    for r in rows or []:
        chrom = str(r.get("Chrom"))
        if chrom not in lengths:
            continue
        b = int(r.get("Position", 0)) // bin_size
        counts[(chrom, b)] = counts.get((chrom, b), 0) + 1
    data = []
    for block in layout:
        n_bins = (block["len"] + bin_size - 1) // bin_size
        for b in range(n_bins):
            data.append({"block_id": block["id"], "start": b * bin_size, "end": min((b + 1) * bin_size, block["len"]),
                         "value": counts.get((block["id"], b), 0)})
    return data


# beyond this number of variants, the pattern tracks of the SNP circos show densities instead of points
SNP_CIRCOS_MAX_POINTS = 5000


def variant_density_df(df, layout, bin_size):
    """Same as variant_density, from a DataFrame (Chrom, Position): fast for millions of variants."""
    lengths = {b["id"]: b["len"] for b in layout}
    counts = {}
    if df is not None and not df.empty:
        chrom = df["Chrom"].astype(str)
        pos = pd.to_numeric(df["Position"], errors="coerce")
        ok = chrom.isin(lengths.keys()) & pos.notna()
        counts = (pd.DataFrame({"c": chrom[ok], "b": (pos[ok] // bin_size).astype(int)})
                  .groupby(["c", "b"]).size().to_dict())
    data = []
    for block in layout:
        n_bins = (block["len"] + bin_size - 1) // bin_size
        for b in range(n_bins):
            data.append({"block_id": block["id"], "start": b * bin_size, "end": min((b + 1) * bin_size, block["len"]),
                         "value": int(counts.get((block["id"], b), 0))})
    return data


def variant_points(rows, layout):
    ids = {b["id"] for b in layout}
    return [{"block_id": str(r.get("Chrom")), "position": int(r.get("Position", 0)), "value": 1, "name": r.get("SNP", "")}
            for r in rows or [] if str(r.get("Chrom")) in ids]


@app.callback(
    Output("circos-snps", "layout"),
    Output("circos-snps", "tracks"),
    Input("table_snps_list-circos", "data"),
    Input("table_snps_pattern-circos", "data"),
    Input("table_snps_opposite-circos", "data"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_circos_snps(variants, pattern, opposite, session):
    if not session:
        raise PreventUpdate
    # light copies of the 3 tables (columns SNP, Chrom, Position, Type of all the rows)
    variants, pattern, opposite = light_rows(variants), light_rows(pattern), light_rows(opposite)
    # the tables only contain the first SNP_TABLE_MAX_ROWS variants: the circos uses the complete
    # tables (cached tsv files) when they are larger
    prefix = tmp_dir + "/" + str(session)
    variants = variants or []
    df_all = pd.DataFrame(variants)
    df_full = None
    if len(variants) >= SNP_TABLE_MAX_ROWS:
        try:
            df_full, _ = build_snps_tables(session)
        except Exception as e:
            logger.warning("Could not read the complete table of variants: %s", e)
            df_full = None
    if df_full is not None and not df_full.empty:
        df_all = df_full
    if df_all.empty:
        return [], []

    def full_table(rows, suffix):
        f = prefix + suffix
        if rows and len(rows) >= SNP_TABLE_MAX_ROWS and os.path.exists(f):
            try:
                return pd.read_csv(f, sep="\t", dtype={"SNP": str, "Chrom": str}, usecols=["SNP", "Chrom", "Position", "Type"])
            except Exception as e:
                logger.warning("Could not read %s: %s", f, e)
        return pd.DataFrame(rows or [], columns=["SNP", "Chrom", "Position", "Type"])

    df_pattern = full_table(pattern, ".snps_table2.tsv")
    df_opposite = full_table(opposite, ".snps_table3.tsv")
    layout = vcf_contig_layout(prefix + ".selected_genomes.vcf", df_all)
    if not layout:
        return [], []
    total = sum(b["len"] for b in layout)
    bin_size = max(1000, int(total / 300))
    tooltip = {"name": "value"}
    is_snp = df_all["Type"].isin(["Transition", "Transversion"])

    def pattern_track(df, inner, outer, color):
        # points for a few thousands of variants, density beyond
        if len(df) <= SNP_CIRCOS_MAX_POINTS:
            return {"type": "SCATTER", "data": variant_points(df.to_dict("records"), layout),
                    "config": {"innerRadius": inner, "outerRadius": outer, "min": 0, "max": 2, "color": color,
                               "strokeWidth": 0, "size": 20, "shape": "circle", "tooltipContent": {"name": "name"}}}
        return {"type": "HISTOGRAM", "data": variant_density_df(df, layout, bin_size),
                "config": {"innerRadius": inner, "outerRadius": outer, "color": color, "tooltipContent": tooltip}}

    tracks = [
        {"type": "HISTOGRAM", "data": variant_density_df(df_all[is_snp], layout, bin_size),
         "config": {"innerRadius": 300, "outerRadius": 360, "color": SNP_CIRCOS_COLORS["snps"], "tooltipContent": tooltip}},
        {"type": "HISTOGRAM", "data": variant_density_df(df_all[~is_snp], layout, bin_size),
         "config": {"innerRadius": 245, "outerRadius": 295, "color": SNP_CIRCOS_COLORS["indels"], "tooltipContent": tooltip}},
        pattern_track(df_pattern, 205, 240, SNP_CIRCOS_COLORS["pattern"]),
        pattern_track(df_opposite, 165, 200, SNP_CIRCOS_COLORS["opposite"]),
    ]
    return layout, tracks


@app.callback(
    Output("circos-snps", "config"),
    Input("circos-snps", "layout"),
    prevent_initial_call=True
)
def update_circos_ticks_snps(circos_layout):
    return circos_config_for_layout(circos_layout)


def circos_config_for_layout(circos_layout):
    """Return a copy of layout_config whose ticks are adapted to the total size of the layout:
    about 150 minor ticks around the circle, a major (labelled) tick every 5 minor ticks,
    labels in kb or Mb depending on the size."""
    import copy
    config = copy.deepcopy(layout_config)
    try:
        total = sum(float(b.get("len", 0) or 0) for b in (circos_layout or []))
    except Exception:
        total = 0
    if total <= 0:
        return config

    target = total / 150.0                      # ~150 minor ticks on the whole circle
    magnitude = 10 ** np.floor(np.log10(target))
    spacing = magnitude
    for f in (1, 2, 5, 10):                     # "nice" spacing: 1, 2 or 5 x 10^k
        if f * magnitude >= target:
            spacing = f * magnitude
            break
    spacing = int(max(spacing, 1))

    if total >= 2_000_000:                      # bacterial genomes and larger: labels in Mb
        suffix, denominator = "Mb", 1_000_000
    elif total >= 2_000:
        suffix, denominator = "kb", 1_000
    else:
        suffix, denominator = "bp", 1

    config["ticks"] = dict(
        config.get("ticks", {}),
        display=True,
        spacing=spacing,
        majorSpacing=5,
        labelSpacing=5,
        labels=True,
        labelSuffix=suffix,
        labelDenominator=denominator,
        labelDisplay0=True,
        size={"minor": 2, "major": 5},
    )
    return config


@app.callback(
    Output("my-dashbio-default-circos", "config"),
    Input("my-dashbio-default-circos", "layout"),
    prevent_initial_call=True
)
def update_circos_ticks_genes(circos_layout):
    return circos_config_for_layout(circos_layout)


@app.callback(
    Output("circos-segments", "config"),
    Input("circos-segments", "layout"),
    prevent_initial_call=True
)
def update_circos_ticks_segments(circos_layout):
    return circos_config_for_layout(circos_layout)


##############################################################################################
# Circos of the Repeats (MLVA) tab: VNTR loci positioned on the reference genome.
# The VNTR matrix has no coordinates, only the two flanking sequences of each locus (300 bp,
# each one on either strand): both flanks are searched in the GenBank sequence of the reference
# (whole flank, then 40 bp anchors at each end) and the locus is placed between the two hits.
# Positions are cached per project + reference in tmp_dir.
##############################################################################################
_VNTR_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _vntr_revcomp(s):
    return s.translate(_VNTR_RC)[::-1]


def read_genbank_sequences(project_dir, strain):
    """{LOCUS name: sequence} of a genome of the project (.gb, else original .gbff.gz).
    The LOCUS names are the block_id used by the circos of genes."""
    import gzip
    gdir = os.path.join(project_dir, "genomes", "genomes")
    for f, opener in ((os.path.join(gdir, strain + ".gb"), open),
                      (os.path.join(gdir, strain + ".gbff.gz"), gzip.open)):
        if not os.path.exists(f):
            continue
        seqs, cur, inseq, buf = {}, None, False, []
        with opener(f, "rt", errors="replace") as fh:
            for line in fh:
                if line.startswith("LOCUS"):
                    parts = line.split()
                    cur, buf, inseq = (parts[1] if len(parts) > 1 else "seq" + str(len(seqs) + 1)), [], False
                elif line.startswith("ORIGIN"):
                    inseq = True
                elif line.startswith("//"):
                    if cur:
                        seqs[cur] = "".join(buf).upper()
                    cur, inseq = None, False
                elif inseq:
                    buf.append(re.sub(r"[^A-Za-z]", "", line))
        seqs = {k: v for k, v in seqs.items() if v}
        if seqs:
            return seqs
    return {}


def _vntr_find_flank(seqs, flank, anchor=40):
    flank = re.sub(r"[^ACGTN]", "", str(flank).upper())
    if len(flank) < 15:
        return []
    probes = [flank] if len(flank) <= anchor else [flank, flank[:anchor], flank[-anchor:]]
    for probe in probes:
        hits = []
        for q in (probe, _vntr_revcomp(probe)):
            for chrom, s in seqs.items():
                i = s.find(q)
                if i != -1:
                    hits.append((chrom, i, i + len(q)))
        if hits:
            return hits
    return []


def locate_vntr(seqs, flanking, maxdist=20000):
    """(sequence, start, end, method) of a VNTR locus on the reference (1-based), or None."""
    parts = [x for x in str(flanking).split(",") if x.strip()]
    hits = [_vntr_find_flank(seqs, x) for x in parts[:2]]
    if len(hits) == 2 and hits[0] and hits[1]:
        best = None
        for c1, s1, e1 in hits[0]:
            for c2, s2, e2 in hits[1]:
                if c1 != c2:
                    continue
                (a1, b1), (a2, b2) = sorted([(s1, e1), (s2, e2)])
                gap = a2 - b1
                if gap <= maxdist and (best is None or abs(gap) < abs(best[3])):
                    best = (c1, a1, b2, gap, b1, a2)
        if best:
            chrom, a1, b2, gap, b1, a2 = best
            if gap > 0:
                return chrom, b1 + 1, a2, "Both flanks"
            return chrom, a1 + 1, b2, "Approximate"
    for h in hits:
        if h:
            chrom, s, e = h[0]
            return chrom, s + 1, e, "Approximate"
    return None


def vntr_positions(project_dir, reference, df_loci):
    """DataFrame ID / Sequence / Start / End / Located_by of the loci on the reference, and the
    circos layout (sequences of the reference). Cached in tmp_dir."""
    key = re.sub(r"[^A-Za-z0-9_.-]", "_", str(project_dir)) + "." + str(reference)
    cache = os.path.join(tmp_dir, key + ".vntr_positions.tsv")
    cache_layout = os.path.join(tmp_dir, key + ".vntr_layout.tsv")
    cols = ["ID", "Sequence", "Start", "End", "Located_by"]
    df_cache = pd.DataFrame(columns=cols)
    layout_df = None
    if os.path.exists(cache) and os.path.exists(cache_layout):
        try:
            df_cache = pd.read_csv(cache, sep="\t", dtype={"ID": str, "Sequence": str})
            layout_df = pd.read_csv(cache_layout, sep="\t", dtype={"id": str})
        except Exception:
            df_cache, layout_df = pd.DataFrame(columns=cols), None
    ids = df_loci["ID"].astype(str)
    missing = df_loci[~ids.isin(set(df_cache["ID"].astype(str)))]
    if layout_df is None or not missing.empty:
        seqs = read_genbank_sequences(project_dir, reference)
        if not seqs:
            return pd.DataFrame(columns=cols), []
        layout_df = pd.DataFrame([{"id": k, "len": len(v)} for k, v in seqs.items()])
        rows = []
        for _, r in missing.iterrows():
            res = locate_vntr(seqs, r.get("Flanking", ""))
            if res:
                rows.append({"ID": str(r["ID"]), "Sequence": res[0], "Start": int(res[1]), "End": int(res[2]), "Located_by": res[3]})
            else:
                rows.append({"ID": str(r["ID"]), "Sequence": None, "Start": None, "End": None, "Located_by": "Not found"})
        df_cache = pd.concat([df_cache, pd.DataFrame(rows, columns=cols)], ignore_index=True)
        try:
            df_cache.to_csv(cache, sep="\t", index=False)
            layout_df.to_csv(cache_layout, sep="\t", index=False)
        except Exception as e:
            print("Could not cache VNTR positions:", e)
    nb_seq = len(layout_df)
    layout = [{"id": str(r.id), "label": str(r.id) if nb_seq <= 10 else "", "len": int(r.len), "color": "#4d4d4d"}
              for r in layout_df.itertuples()]
    return df_cache[df_cache["ID"].astype(str).isin(set(ids))], layout


def _vntr_project_dir(projets):
    row = query_db("SELECT path FROM projects WHERE title = ?", (projets,), one=True)
    return row[0] if row else conf["session_dir"] + "/" + str(projets)


def _vntr_session_matrix(session):
    f = tmp_dir + "/" + str(session) + ".vntr_matrix.tsv"
    if not session or not os.path.exists(f):
        return None
    return pd.read_csv(f, sep="\t", dtype={"ID": str})


@app.callback(
    Output("circos-vntr", "layout"),
    Output("circos-vntr", "tracks"),
    Output("circos_vntr_info", "children"),
    Input("mlva_table", "rowData"),
    Input("mlva_table", "virtualRowData"),
    Input("mlva_table", "selectedRows"),
    Input("reference", "value"),
    Input("vntr_search_hits", "data"),
    State("projets", "value"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_circos_vntr(rows, v_rows, selected, reference, search_hits, projets, session):
    if not session or not rows:
        return [], [], ""
    if not reference or not is_string_without_special_character(str(reference)):
        return [], [], "No reference genome selected."
    df_vntr = _vntr_session_matrix(session)
    if df_vntr is None:
        raise PreventUpdate
    df_pos, layout = vntr_positions(_vntr_project_dir(projets), str(reference), df_vntr)
    if not layout:
        return [], [], f"The sequence of the reference genome ({reference}) is not available: the loci cannot be positioned."

    info = {str(r["ID"]): r for r in rows}
    all_points = []
    for r in df_pos.itertuples():
        if pd.isna(r.Start):
            continue
        locus = str(r.ID)
        meta = info.get(locus, {})
        hgdi = meta.get("HGDI")
        label = f"{locus} ({meta.get('Repeat', '')}) - {r.Sequence}:{int(r.Start):,}-{int(r.End):,} - HGDI {hgdi if hgdi is not None else 'NA'}"
        all_points.append({"block_id": r.Sequence, "position": int((int(r.Start) + int(r.End)) / 2),
                           "value": float(hgdi) if hgdi is not None else 0.0, "name": label, "ID": locus})

    # loci of interest: ticked loci, else loci displayed after filtering (only if the table is filtered)
    loci, mode = repeats_loci(selected, v_rows, rows)
    sel_ids = {str(l.get("ID")) for l in (loci or [])}
    if mode == "displayed" and len(sel_ids) == len(rows):
        sel_ids = set()
    sel_points = [dict(p, value=1) for p in all_points if p["ID"] in sel_ids]
    hit_ids = set(search_hits or [])
    hit_points = [dict(p, value=1) for p in all_points if p["ID"] in hit_ids]

    def scatter(data, inner, outer, color, shape):
        return {"type": "SCATTER", "data": data,
                "config": {"innerRadius": inner, "outerRadius": outer, "min": 0, "max": 2, "color": color,
                           "strokeWidth": 0, "size": 40, "shape": shape, "tooltipContent": {"name": "name"}}}

    tracks = [
        {"type": "SCATTER", "data": all_points,
         "config": {"innerRadius": 250, "outerRadius": 355, "min": 0, "max": 1, "color": VNTR_CIRCOS_COLORS["all"],
                    "strokeWidth": 0.5, "strokeColor": "#065F46", "size": 40, "shape": "circle",
                    "axes": [{"spacing": 0.25, "thickness": 1, "color": "#e5e7eb"}],
                    "backgrounds": [{"start": 0, "end": 1, "color": "#f3f4f6", "opacity": 0.6}],
                    "tooltipContent": {"name": "name"}}},
        scatter(sel_points, 205, 240, VNTR_CIRCOS_COLORS["selected"], "triangle"),
        scatter(hit_points, 165, 200, VNTR_CIRCOS_COLORS["search"], "circle"),
    ]
    nb_located = len(all_points)
    nb_both = int((df_pos["Located_by"] == "Both flanks").sum())
    msg = (f"{nb_located} / {len(df_pos)} loci located on {reference} "
           f"({nb_both} between both flanks, {nb_located - nb_both} approximate, +/- a few hundred bp)")
    return layout, tracks, msg


@app.callback(
    Output("circos-vntr", "config"),
    Input("circos-vntr", "layout"),
    prevent_initial_call=True
)
def update_circos_ticks_vntr(circos_layout):
    return circos_config_for_layout(circos_layout)


def _clean_dna(s):
    return re.sub(r"[^ACGTN]", "", str(s or "").upper())


def _highlight_seq(seq, query):
    """Flanking sequence in monospace, with the occurrences of the query (both strands) highlighted."""
    seq = str(seq or "")
    spans = []
    q = _clean_dna(query)
    if len(q) >= 8:
        up = seq.upper()
        for probe in {q, _vntr_revcomp(q)}:
            i = up.find(probe)
            while i != -1:
                spans.append((i, i + len(probe)))
                i = up.find(probe, i + 1)
    spans.sort()
    children, pos = [], 0
    for a, b in spans:
        if a < pos:
            continue
        children += [seq[pos:a], html.Mark(seq[a:b], style={"backgroundColor": "#BFDBFE", "padding": "0"})]
        pos = b
    children.append(seq[pos:])
    return html.Div(children, style={"fontFamily": "monospace", "fontSize": "0.8em", "wordBreak": "break-all",
                                     "backgroundColor": "#f8fafc", "border": "1px solid #e5e7eb", "borderRadius": "6px",
                                     "padding": "6px", "marginBottom": "6px"})


def vntr_detail_panel(locus, session, projets, reference, query=None):
    df_vntr = _vntr_session_matrix(session)
    if df_vntr is None:
        return ""
    sub = df_vntr[df_vntr["ID"].astype(str) == str(locus)]
    if sub.empty:
        return ""
    row = sub.iloc[0]
    strains = [c for c in df_vntr.columns if c not in ("ID", "Repeat", "Flanking")]
    flanks = [x for x in str(row.get("Flanking", "")).split(",")]
    rec = vntr_table_records(sub)[0]
    position = "not located"
    if reference and is_string_without_special_character(str(reference)):
        df_pos, _ = vntr_positions(_vntr_project_dir(projets), str(reference), sub)
        if not df_pos.empty and pd.notna(df_pos.iloc[0]["Start"]):
            p = df_pos.iloc[0]
            position = f"{p['Sequence']}:{int(p['Start']):,}-{int(p['End']):,} ({p['Located_by'].lower()})"
    # number of repeats per genome, grouped by allele
    alleles = {}
    for s in strains:
        alleles.setdefault(str(row[s]), []).append(s)
    allele_lines = [html.Li([html.B(f"{a} repeats: " if a != "-" else "missing: "), ", ".join(g)])
                    for a, g in sorted(alleles.items(), key=lambda kv: (kv[0] == "-", pd.to_numeric(kv[0], errors="coerce")))]
    return dbc.Card(dbc.CardBody([
        html.H5(f"Locus {locus}", style={"color": "#065F46"}),
        html.Div([html.B("Repeat unit: "), html.Span(str(row.get("Repeat", "")), style={"fontFamily": "monospace"})]),
        html.Div([html.B(f"Position on {reference}: "), position]),
        html.Div([html.B("Alleles: "), f"{rec['Nb_alleles']} (from {rec['Min_repeats']} to {rec['Max_repeats']} repeats), HGDI = {rec['HGDI']}"]),
        html.Details([html.Summary("Number of repeats per genome"), html.Ul(allele_lines, style={"fontSize": "0.85em"})]),
        html.B("Flanking sequence 1"), _highlight_seq(flanks[0] if flanks else "", query),
        html.B("Flanking sequence 2"), _highlight_seq(flanks[1] if len(flanks) > 1 else "", query),
    ]), style={"borderRadius": "12px", "border": "1px solid #d1fae5"})


@app.callback(
    Output("vntr_detail", "children"),
    Input("circos-vntr", "eventDatum"),
    State("current_session", "value"),
    State("projets", "value"),
    State("reference", "value"),
    State("vntr_seq_search", "value"),
    prevent_initial_call=True
)
def show_vntr_detail(event, session, projets, reference, query):
    if not event:
        raise PreventUpdate
    locus = event.get("ID") or str(event.get("name", "")).split(" ")[0]
    return vntr_detail_panel(locus, session, projets, reference, query)


@app.callback(
    Output("vntr_seq_search_results", "children"),
    Output("vntr_search_hits", "data"),
    Output("vntr_detail", "children", allow_duplicate=True),
    Input("vntr_seq_search_btn", "n_clicks"),
    Input("vntr_seq_search", "value"),
    State("current_session", "value"),
    State("projets", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def search_vntr_flanks(n, query, session, projets, reference):
    q = _clean_dna(query)
    if not q:
        return "", [], no_update
    if len(q) < 8:
        return html.Span("Please enter at least 8 nucleotides (A, C, G, T).", style={"color": "#B91C1C"}), [], no_update
    df_vntr = _vntr_session_matrix(session)
    if df_vntr is None:
        raise PreventUpdate
    rq = _vntr_revcomp(q)
    hits = []
    for _, row in df_vntr.iterrows():
        for k, flank in enumerate(str(row.get("Flanking", "")).split(",")[:2], start=1):
            f = flank.upper()
            for probe, strand in ((q, "+"), (rq, "-")):
                i = f.find(probe)
                while i != -1:
                    hits.append({"ID": str(row["ID"]), "flank": k, "start": i + 1, "end": i + len(probe), "strand": strand,
                                 "len": len(f)})
                    i = f.find(probe, i + 1)
                if probe == rq == q:
                    break
    if not hits:
        return html.Span(f"No VNTR flanking sequence contains {q} (or its reverse complement).", style={"color": "grey"}), [], no_update
    ids = list(dict.fromkeys(h["ID"] for h in hits))
    items = [html.Li(f"{h['ID']} - flanking sequence {h['flank']}, positions {h['start']}-{h['end']} / {h['len']} "
                     f"({'same strand' if h['strand'] == '+' else 'reverse complement'})") for h in hits[:50]]
    more = [html.Li(f"... and {len(hits) - 50} other hits")] if len(hits) > 50 else []
    result = html.Div([
        html.Span(f"{len(hits)} hit(s) in {len(ids)} locus/loci (shown in blue on the circos):",
                  style={"color": VNTR_CIRCOS_COLORS["search"], "fontWeight": "bold"}),
        html.Ul(items + more, style={"marginBottom": "0"}),
    ])
    detail = vntr_detail_panel(ids[0], session, projets, reference, q) if len(ids) == 1 else no_update
    return result, ids, detail


##############################################################################################
# SNPs - level 3: population genetics per group (sNMF populations or a metadata column):
# diversity statistics per group, pairwise FST (Hudson) and group-specific variants
# positioned on the reference sequence(s) of the VCF.
# Haploid genotypes: df_alt = 1 (Alt) / 0 (Ref) / NaN (missing), rows = SNPs, columns = genomes.
##############################################################################################
POPGEN_EXCLUDED_COLUMNS = {"#IID", "PC1", "PC2", "PC3", "Strain name", "Individual", "max_prop", "Assigned_to_pop"}
SNMF_GROUP_LABEL = "Population as defined by sNMF"


def popgen_group_options(session):
    f = tmp_dir + "/" + str(session) + ".metadata.txt"
    options = [SNMF_GROUP_LABEL]
    if os.path.exists(f):
        try:
            df = pd.read_csv(f)
            for c in df.columns:
                if c in POPGEN_EXCLUDED_COLUMNS or c.startswith("Unnamed"):
                    continue
                n = df[c].dropna().astype(str).nunique()
                if 2 <= n <= 30:
                    options.append(c)
        except Exception as e:
            print("Could not read metadata for population genetics:", e)
    return options


def popgen_groups(session, group_by):
    """{genome: group} from the metadata of the SNP analyses, and the color map of the groups."""
    f = tmp_dir + "/" + str(session) + ".metadata.txt"
    if not os.path.exists(f):
        return {}, {}
    df = pd.read_csv(f)
    df["Strain name"] = df["Strain name"].astype(str)
    if group_by in (None, SNMF_GROUP_LABEL) or group_by not in df.columns:
        col = "Assigned_to_pop"
        if col not in df.columns:
            return {}, {}
        values = df[col].astype(str)
        groups = {s: v for s, v in zip(df["Strain name"], values) if not is_missing_category(v) and v not in ("NA", "sNMF failed")}
        return groups, population_color_map(groups.values())
    values = df[group_by].map(clean_country) if group_by == "Country" else df[group_by]
    groups = {s: str(v) for s, v in zip(df["Strain name"], values) if not is_missing_category(v)}
    return groups, category_color_map(groups.values())


def popgen_statistics(df_alt, groups, total_length):
    """Per-group statistics, pairwise Hudson FST and group-specific variants.
    Returns (df_stats, df_fst, df_specific)."""
    names = sorted(set(groups.values()), key=natural_key)
    values = df_alt.values.astype(float)
    present = ~np.isnan(values)
    alt = np.nan_to_num(values, nan=0.0)
    cols = list(df_alt.columns)
    per_group = {}
    for g in names:
        mask = np.array([groups.get(c) == g for c in cols])
        n = present[:, mask].sum(axis=1)
        c = alt[:, mask].sum(axis=1)
        per_group[g] = {"mask": mask, "n": n, "c": c, "size": int(mask.sum())}
    n_all = present.sum(axis=1)
    c_all = alt.sum(axis=1)
    kb = max(total_length, 1) / 1000.0

    stats, specific = [], []
    for g in names:
        d = per_group[g]
        n, c, size = d["n"], d["c"], d["size"]
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where(n > 0, c / n, np.nan)
            h = np.where(n >= 2, 2 * p * (1 - p) * n / (n - 1), 0.0)
        poly = (n >= 2) & (c > 0) & (c < n)
        S = int(poly.sum())
        pi = float(np.nansum(h))
        a1 = sum(1.0 / i for i in range(1, size)) if size >= 2 else 0
        a2 = sum(1.0 / (i * i) for i in range(1, size)) if size >= 2 else 0
        theta = S / a1 if a1 else np.nan
        tajima = np.nan
        if size >= 4 and S > 0:
            nn = size
            b1 = (nn + 1) / (3 * (nn - 1)); b2 = 2 * (nn * nn + nn + 3) / (9 * nn * (nn - 1))
            c1 = b1 - 1 / a1; c2 = b2 - (nn + 2) / (a1 * nn) + a2 / (a1 * a1)
            e1 = c1 / a1; e2 = c2 / (a1 * a1 + a2)
            var = e1 * S + e2 * S * (S - 1)
            tajima = (pi - S / a1) / np.sqrt(var) if var > 0 else np.nan
        # group-specific alleles: present in the group, absent from all the other genomes (with data)
        n_o, c_o = n_all - n, c_all - c
        priv_alt = (c > 0) & (n_o > 0) & (c_o == 0)
        priv_ref = ((n - c) > 0) & (n_o > 0) & (c_o == n_o)
        fixed_alt = priv_alt & (c == n)
        fixed_ref = priv_ref & (c == 0)
        for idx in np.where(priv_alt | priv_ref)[0]:
            is_alt = bool(priv_alt[idx])
            carriers = c[idx] if is_alt else n[idx] - c[idx]
            specific.append({"Group": g, "SNP": df_alt.index[idx], "Allele": "Alt" if is_alt else "Ref",
                             "Freq_in_group": round(float(carriers / n[idx]), 3) if n[idx] else None,
                             "Carriers": int(carriers),
                             "Fixed": bool(fixed_alt[idx] if is_alt else fixed_ref[idx])})
        stats.append({"Group": g, "Nb_genomes": size, "Polymorphic_sites": S,
                      "Pi_per_kb": round(pi / kb, 4), "ThetaW_per_kb": round(theta / kb, 4) if a1 else None,
                      "Tajima_D": round(float(tajima), 3) if not np.isnan(tajima) else None,
                      "Specific_variants": int((priv_alt | priv_ref).sum()),
                      "Fixed_specific_variants": int((fixed_alt | fixed_ref).sum())})

    fst = pd.DataFrame(np.nan, index=names, columns=names)
    for i, g1 in enumerate(names):
        fst.loc[g1, g1] = 0.0
        for g2 in names[i + 1:]:
            n1, c1_, n2, c2_ = per_group[g1]["n"], per_group[g1]["c"], per_group[g2]["n"], per_group[g2]["c"]
            ok = (n1 >= 2) & (n2 >= 2)
            if not ok.any():
                continue
            p1, p2 = c1_[ok] / n1[ok], c2_[ok] / n2[ok]
            num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1[ok] - 1) - p2 * (1 - p2) / (n2[ok] - 1)
            den = p1 * (1 - p2) + p2 * (1 - p1)
            if den.sum() > 0:
                fst.loc[g1, g2] = fst.loc[g2, g1] = round(float(num.sum() / den.sum()), 4)
    return pd.DataFrame(stats), fst, pd.DataFrame(specific, columns=["Group", "SNP", "Allele", "Freq_in_group", "Carriers", "Fixed"])


def popgen_bar():
    return html.Div([
        html.Div([
            html.Span("Groups defined by:", className="fw-bold"),
            dcc.Dropdown(id="popgen-groups", options=[SNMF_GROUP_LABEL], value=SNMF_GROUP_LABEL, clearable=False,
                         style={"width": "300px"}),
            html.Button("Compute FST and statistics per group", id="run-popgen", className="pe-btn-cta", n_clicks=0),
            dcc.Loading(html.Div(id="run-popgen-status"), type="circle"),
        ], style={"display": "flex", "alignItems": "center", "gap": "10px", "flexWrap": "wrap"}),
        html.Small("Computed on the SNPs used for the population structure (rows displayed in the SNP table). "
                   "Genomes without group are ignored.", style={"color": "grey"}),
    ], style={"paddingLeft": "15px", "paddingBottom": "10px"})


CARD_STYLE_POPGEN = {"borderRadius": "16px", "overflow": "hidden", "border": "none", "boxShadow": "0 6px 15px rgba(0,0,0,.15)"}


def popgen_results_layout():
    return html.Div(id="popgen-results", style={"display": "none"}, children=[
        html.H5(id="popgen-header", style={"color": "#1f4e79", "paddingTop": "10px"}),
        dbc.Row([
            dbc.Col(dbc.Card([dbc.CardBody([
                html.H5("Diversity statistics per group"),
                html.Small("Pi = nucleotide diversity, ThetaW = Watterson estimator (per kb of the sequences of the VCF); "
                           "specific variants = allele carried only by genomes of the group (fixed = by all of them).",
                           style={"color": "grey"}),
                dag.AgGrid(id="table_popgen_stats", rowData=[], columnDefs=[],
                           defaultColDef={"sortable": True, "resizable": True, "filter": True},
                           dashGridOptions={"animateRows": False, "domLayout": "autoHeight"}, style={"width": "100%"}),
                html.Button("Download table", id="download_table_popgen_stats", className="thin-button", n_clicks=0),
                dcc.Download(id="download-popgen-stats"),
            ])], style=CARD_STYLE_POPGEN), width=7),
            dbc.Col(dbc.Card([dbc.CardBody([
                dcc.Loading(dcc.Graph(id="popgen-fst", style={"height": "450px"})),
            ], style={"textAlign": "center"})], style=CARD_STYLE_POPGEN), width=5),
        ], style={"padding": "15px"}),
        dbc.Row([
            dbc.Col(dbc.Card([dbc.CardBody([
                html.Div("Group-specific variants positioned on the reference sequence(s) of the VCF", style={"fontWeight": "bold"}),
                html.Small("One ring per group (outside to inside): density of the specific variants; points = fixed specific variants. "
                           "Click on a point to find the variant in the table.", style={"color": "grey"}),
                html.Div(id="popgen-circos-legend", style={"margin": "6px 0"}),
                dcc.Loading(dash_bio.Circos(id="circos-popgen", layout=[], config=layout_config, tracks=[],
                                            selectEvent={str(i): "click" for i in range(40)},
                                            style={"height": "800px"}), style={"overflowX": "auto"}),
            ], style={"textAlign": "center"})], style=CARD_STYLE_POPGEN), width=7),
            dbc.Col(dbc.Card([dbc.CardBody([
                html.H5("Group-specific variants", id="popgen-specific-title"),
                dag.AgGrid(id="table_popgen_specific", rowData=[], columnDefs=columnDefs_popgen_specific,
                           getRowId="params.data.Group + '_' + params.data.SNP",
                           defaultColDef={"sortable": True, "resizable": True, "filter": True},
                           dashGridOptions={"pagination": True, "paginationPageSize": 20, "animateRows": False,
                                            "rowSelection": "single"},
                           style={"height": "760px", "width": "100%"}),
                html.Button("Download table", id="download_table_popgen_specific", className="thin-button", n_clicks=0),
                dcc.Download(id="download-popgen-specific"),
            ])], style=CARD_STYLE_POPGEN), width=5),
        ], style={"padding": "15px"}),
        primers_layout(),
    ])


columnDefs_popgen_specific = [
    {"field": "Group", "width": 110, "pinned": "left"},
    {"field": "SNP", "width": 150},
    {"field": "Chrom", "width": 110},
    {"field": "Position", "width": 110, "filter": "agNumberColumnFilter", "type": "numericColumn"},
    {"field": "Variation", "headerName": "Ref/Alt", "width": 100},
    {"field": "Type", "width": 120},
    {"field": "Allele", "headerName": "Specific allele", "width": 120},
    {"field": "Freq_in_group", "headerName": "Freq. in group", "width": 120, "filter": "agNumberColumnFilter"},
    {"field": "Fixed", "headerName": "Fixed in group", "width": 120},
]


@app.callback(
    Output("popgen-groups", "options"),
    Input("snps-snmf-header", "children"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_popgen_group_options(header, session):
    if not session:
        raise PreventUpdate
    return popgen_group_options(session)


def _group_cell_style(cmap):
    return {"styleConditions": [{"condition": f"params.value == {json.dumps(g)}",
                                 "style": {"backgroundColor": col, "color": "white", "fontWeight": "bold"}}
                                for g, col in cmap.items()]}


@app.callback(
    Output("popgen-results", "style"),
    Output("popgen-header", "children"),
    Output("table_popgen_stats", "rowData"),
    Output("table_popgen_stats", "columnDefs"),
    Output("popgen-fst", "figure"),
    Output("circos-popgen", "layout"),
    Output("circos-popgen", "tracks"),
    Output("popgen-circos-legend", "children"),
    Output("table_popgen_specific", "rowData"),
    Output("table_popgen_specific", "columnDefs"),
    Output("popgen-specific-title", "children"),
    Output("run-popgen-status", "children"),
    Output("primers-group", "options"),
    Output("primers-group", "value"),
    Input("run-popgen", "n_clicks"),
    State("popgen-groups", "value"),
    State("table_snps_list-light", "data"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def run_popgen(n, group_by, light, session):
    if not n or not session:
        raise PreventUpdate
    v_rows, rows = light_table_rows(light)
    hidden = {"display": "none"}
    df_list, df_alt = build_snps_tables(session)
    if df_alt is None or df_alt.empty:
        return (hidden, "", [], [], empty_figure(), [], [], "", [], columnDefs_popgen_specific, "",
                html.Span("No SNP data.", style={"color": "#B91C1C"}), [], None)
    ids = {str(r.get("SNP")) for r in table_rows(v_rows, rows) if r.get("SNP") is not None}
    if ids:
        df_alt = df_alt[df_alt.index.isin(ids)]
        df_list = df_list[df_list["SNP"].astype(str).isin(ids)]
    groups, cmap = popgen_groups(session, group_by)
    groups = {s: g for s, g in groups.items() if s in df_alt.columns}
    group_names = sorted(set(groups.values()), key=natural_key)
    if len(group_names) < 2:
        return (hidden, "", [], [], empty_figure(), [], [], "", [], columnDefs_popgen_specific, "",
                html.Span("At least 2 groups are needed (run the population structure first, or choose another grouping).",
                          style={"color": "#B91C1C"}), [], None)
    df_alt = df_alt[[c for c in df_alt.columns if c in groups]]

    layout = vcf_contig_layout(tmp_dir + "/" + str(session) + ".selected_genomes.vcf", df_list)
    total_length = sum(b["len"] for b in layout) if layout else int(df_list["Position"].max() or 1)
    df_stats, df_fst, df_spec = popgen_statistics(df_alt, groups, total_length)

    # ----- tables
    stats_defs = [
        {"field": "Group", "pinned": "left", "width": 120, "cellStyle": _group_cell_style(cmap)},
        {"field": "Nb_genomes", "headerName": "Genomes", "width": 100},
        {"field": "Polymorphic_sites", "headerName": "Polymorphic sites", "width": 140},
        {"field": "Pi_per_kb", "headerName": "Pi (/kb)", "width": 100},
        {"field": "ThetaW_per_kb", "headerName": "ThetaW (/kb)", "width": 120},
        {"field": "Tajima_D", "headerName": "Tajima's D", "width": 110},
        {"field": "Specific_variants", "headerName": "Specific variants", "width": 140},
        {"field": "Fixed_specific_variants", "headerName": "Fixed specific", "width": 120},
    ]
    info = df_list.set_index(df_list["SNP"].astype(str))[["Chrom", "Position", "Variation", "Type"]]
    df_spec = df_spec.join(info, on="SNP")
    spec_defs = [dict(d, cellStyle=_group_cell_style(cmap)) if d["field"] == "Group" else d for d in columnDefs_popgen_specific]
    df_stats.to_csv(tmp_dir + "/" + str(session) + ".popgen_stats.tsv", sep="\t", index=False)
    df_spec.to_csv(tmp_dir + "/" + str(session) + ".popgen_specific.tsv", sep="\t", index=False)

    # ----- FST heatmap
    fig_fst = px.imshow(df_fst.astype(float), text_auto=".3f", color_continuous_scale="Blues", zmin=0,
                        labels=dict(color="FST"), aspect="auto")
    off = df_fst.values[~np.eye(len(df_fst), dtype=bool)].astype(float)
    mean_fst = np.nanmean(off) if off.size and not np.isnan(off).all() else float("nan")
    fig_fst.update_layout(title=f"Pairwise FST (Hudson) - mean = {mean_fst:.3f}", height=450,
                          margin=dict(l=10, r=10, t=50, b=10))

    # ----- circos: one ring per group (density of specific variants + fixed specific variants)
    tracks, legend = [], []
    if layout:
        bin_size = max(1000, int(total_length / 300))
        shown = group_names[:8]
        outer, inner_min = 360, 120
        ring = (outer - inner_min) / len(shown)
        for k, g in enumerate(shown):
            o = outer - k * ring
            i = o - ring * 0.8
            sub = df_spec[df_spec["Group"] == g]
            rows_g = sub[["Chrom", "Position"]].to_dict("records")
            col = cmap.get(g, "#7f7f7f")
            tracks.append({"type": "HISTOGRAM", "data": variant_density(rows_g, layout, bin_size),
                           "config": {"innerRadius": i, "outerRadius": o, "color": col, "opacity": 0.55,
                                      "tooltipContent": {"name": "value"}}})
            fixed = sub[sub["Fixed"]]
            pts = [{"block_id": str(r.Chrom), "position": int(r.Position), "value": 1,
                    "name": f"{g} - {r.SNP} ({r.Variation}) fixed {r.Allele}", "Group": g, "SNP": r.SNP}
                   for r in fixed.itertuples() if str(r.Chrom) in {b["id"] for b in layout}]
            tracks.append({"type": "SCATTER", "data": pts,
                           "config": {"innerRadius": i, "outerRadius": o, "min": 0, "max": 2, "color": col,
                                      "strokeWidth": 0.5, "strokeColor": "#111827", "size": 30, "shape": "circle",
                                      "tooltipContent": {"name": "name"}}})
            legend += [html.Span(style={"display": "inline-block", "width": "10px", "height": "10px", "backgroundColor": col,
                                        "borderRadius": "3px", "marginRight": "5px"}),
                       html.Span(f"{g} ({len(sub)})", style={"marginRight": "14px"})]
        if len(group_names) > 8:
            legend.append(html.Span(f"(only the first 8 groups of {len(group_names)} are shown)", style={"color": "grey"}))

    nb_genomes = len(groups)
    header = (f"Population genetics on {len(df_alt)} SNPs x {nb_genomes} genomes, "
              f"{len(group_names)} groups defined by {group_by or SNMF_GROUP_LABEL}")
    title_spec = f"Group-specific variants: {len(df_spec)} ({int(df_spec['Fixed'].sum()) if not df_spec.empty else 0} fixed)"
    with open(tmp_dir + "/" + str(session) + ".popgen_groups.json", "w") as fh:
        json.dump(groups, fh)
    return ({"display": "block"}, header, df_stats.to_dict("records"), stats_defs, fig_fst,
            layout, tracks, legend, df_spec.to_dict("records"), spec_defs, title_spec, "",
            group_names, group_names[0])


@app.callback(
    Output("circos-popgen", "config"),
    Input("circos-popgen", "layout"),
    prevent_initial_call=True
)
def update_circos_ticks_popgen(circos_layout):
    return circos_config_for_layout(circos_layout)


# selection of the variant clicked in the Circos: done in the browser (the table is not sent to the server)
app.clientside_callback(
    """
    function(event, rows) {
        const dc = window.dash_clientside;
        if (!event || !rows || !event.SNP) { throw dc.PreventUpdate; }
        const sel = rows.filter(r => r && r.SNP === event.SNP && r.Group === event.Group);
        if (!sel.length) { throw dc.PreventUpdate; }
        return [sel, {rowId: sel[0].Group + "_" + sel[0].SNP}];
    }
    """,
    Output("table_popgen_specific", "selectedRows"),
    Output("table_popgen_specific", "scrollTo"),
    Input("circos-popgen", "eventDatum"),
    State("table_popgen_specific", "rowData"),
    prevent_initial_call=True
)


@app.callback(
    Output("download-popgen-stats", "data"),
    Input("download_table_popgen_stats", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_popgen_stats(n, session):
    f = tmp_dir + "/" + str(session) + ".popgen_stats.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="popgen_statistics_per_group.tsv")


@app.callback(
    Output("download-popgen-specific", "data"),
    Input("download_table_popgen_specific", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_popgen_specific(n, session):
    f = tmp_dir + "/" + str(session) + ".popgen_specific.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="group_specific_variants.tsv")


##############################################################################################
# Diagnostic primers for a group (population) from its fixed specific SNPs.
# Pure Python design (nearest-neighbour Tm, GC, clamp, homopolymers, 3' dimers); if the
# primer3-py package is installed, its thermodynamic functions (Tm, hairpin, dimers) are used.
# Template: sequence of a genome of the target group around the SNP, found with the 10 bp
# contexts given in the ID field of the Parsnp VCF (ACGT...ACGT.ACGT...ACGT), or directly with the
# coordinates when the VCF sequence names are LOCUS names of the GenBank files.
##############################################################################################
try:
    import primer3 as _primer3
except Exception:
    _primer3 = None

_NN = {  # SantaLucia 1998 unified parameters: dH (kcal/mol), dS (cal/K/mol)
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7), "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9)}
KASP_TAILS = {"FAM": "GAAGGTGACCAAGTTCATGCT", "HEX": "GAAGGTCGGAGTCAACGGATT"}
_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def primer_tm(seq, mv=50.0, dv=1.5, dntp=0.6, dna=50.0):
    if _primer3 is not None:
        try:
            return float(_primer3.calc_tm(seq, mv_conc=mv, dv_conc=dv, dntp_conc=dntp, dna_conc=dna))
        except Exception:
            pass
    dh, ds = 0.0, 0.0
    for i in range(len(seq) - 1):
        h, s = _NN.get(seq[i:i + 2], (-8.0, -21.5))
        dh += h; ds += s
    for end in (seq[0], seq[-1]):  # initiation
        if end in "GC":
            dh += 0.1; ds += -2.8
        else:
            dh += 2.3; ds += 4.1
    na = (mv + 120 * np.sqrt(max(dv - dntp, 0))) / 1000.0   # Na+ equivalent (M), von Ahsen 2001
    ds += 0.368 * (len(seq) - 1) * np.log(na)
    return dh * 1000 / (ds + 1.987 * np.log(dna * 1e-9 / 4)) - 273.15


def gc_percent(seq):
    return 100.0 * sum(seq.count(b) for b in "GC") / len(seq) if seq else 0.0


def _max_run(seq):
    best, run = 1, 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best


def _three_prime_dimer(a, b, k=5):
    """True if the last k bases of a can pair with b (3' dimer), or a hairpin/dimer of primer3 < -9 kcal/mol."""
    if _primer3 is not None:
        try:
            if _primer3.calc_heterodimer(a, b).dg / 1000.0 < -9:
                return True
        except Exception:
            pass
    return revcomp(a[-k:]) in b or revcomp(b[-k:]) in a


def _hairpin(seq):
    if _primer3 is not None:
        try:
            return _primer3.calc_hairpin(seq).dg / 1000.0 < -3
        except Exception:
            return False
    return False


def primer_ok(seq, tm_min, tm_max, gc_min=30, gc_max=70, clamp=True, allele_specific=False):
    if "N" in seq or set(seq) - set("ACGT"):
        return None
    tm, gc = primer_tm(seq), gc_percent(seq)
    if not (tm_min <= tm <= tm_max and gc_min <= gc <= gc_max) or _max_run(seq) > 4:
        return None
    last5 = seq[-5:]
    if sum(b in "GC" for b in last5) > 4 and not allele_specific:
        return None
    if _hairpin(seq) or _three_prime_dimer(seq, seq):
        return None
    pen = abs(tm - 60) + abs(gc - 50) / 10.0 + abs(len(seq) - 21) * 0.2
    if clamp and not allele_specific and seq[-1] not in "GC":
        pen += 1
    return {"seq": seq, "tm": round(float(tm), 1), "gc": round(float(gc), 1), "pen": pen}


def _candidates_left(t, end_min, end_max, lmin=18, lmax=27, **kw):
    """Forward primers t[e-L+1:e+1] with 3' end e in [end_min, end_max]."""
    out = []
    for e in range(max(end_min, lmin - 1), min(end_max, len(t) - 1) + 1):
        for L in range(lmin, lmax + 1):
            s = e - L + 1
            if s < 0:
                break
            p = primer_ok(t[s:e + 1], **kw)
            if p:
                out.append(dict(p, start=s, end=e))
    return out


def _candidates_right(t, start_min, start_max, lmin=18, lmax=27, **kw):
    """Reverse primers rc(t[s:s+L]) with 3' end (on the template) s in [start_min, start_max]."""
    out = []
    for s in range(max(start_min, 0), min(start_max, len(t) - lmin) + 1):
        for L in range(lmin, lmax + 1):
            if s + L > len(t):
                break
            p = primer_ok(revcomp(t[s:s + L]), **kw)
            if p:
                out.append(dict(p, start=s, end=s + L - 1))
    return out


def _best_pair(lefts, rights, pmin, pmax, max_dtm=3.0):
    best = None
    rights = sorted(rights, key=lambda r: r["pen"])[:400]
    for l in sorted(lefts, key=lambda r: r["pen"])[:400]:
        for r in rights:
            size = r["end"] - l["start"] + 1
            if not (pmin <= size <= pmax) or abs(l["tm"] - r["tm"]) > max_dtm:
                continue
            pen = l["pen"] + r["pen"] + abs(l["tm"] - r["tm"])
            if best is None or pen < best[0]:
                if _three_prime_dimer(l["seq"], r["seq"]):
                    continue
                best = (pen, l, r, size)
    return best


def design_snp_primers(t, s, target, other, mode, pmin, pmax, arms_mismatch=False, kasp=False):
    """t = template (VCF orientation, other variable sites masked with N, target allele at index s).
    mode 'allele': allele-specific primers (3' end on the SNP, target / other allele) + common primer.
    mode 'amplicon': primers flanking the SNP (sequencing, HRM, CAPS).
    Returns a list of primer records or None."""
    kw = dict(tm_min=55, tm_max=65)
    if mode == "amplicon":
        lefts = _candidates_left(t, s - pmax + 40, s - 25, **kw)
        rights = _candidates_right(t, s + 25, s + pmax - 40, **kw)
        best = _best_pair(lefts, rights, pmin, pmax)
        if not best:
            return None
        _, l, r, size = best
        return [{"Primer": "Forward", "Sequence": l["seq"], "Tm": l["tm"], "GC": l["gc"], "Product_size": size},
                {"Primer": "Reverse", "Sequence": r["seq"], "Tm": r["tm"], "GC": r["gc"], "Product_size": size}]

    designs = []
    # allele-specific forward primer (3' end = SNP) + common reverse primer
    lefts = [p for p in _candidates_left(t, s, s, allele_specific=True, tm_min=54, tm_max=66)]
    rights = _candidates_right(t, s + 40, s + pmax, **kw)
    best = _best_pair(lefts, rights, pmin, pmax)
    if best:
        designs.append((best[0], "forward", best))
    # allele-specific reverse primer (3' end = SNP) + common forward primer
    rights2 = [p for p in _candidates_right(t, s, s, allele_specific=True, tm_min=54, tm_max=66)]
    lefts2 = _candidates_left(t, s - pmax, s - 40, **kw)
    best2 = _best_pair(lefts2, rights2, pmin, pmax)
    if best2:
        designs.append((best2[0], "reverse", best2))
    if not designs:
        return None
    _, orient, (pen, l, r, size) = min(designs, key=lambda d: d[0])
    if orient == "forward":
        as_target, common, common_name = l["seq"], r, "Common reverse"
        as_other = as_target[:-1] + other[0]
    else:
        as_target, common, common_name = r["seq"], l, "Common forward"
        as_other = as_target[:-1] + revcomp(other)[-1]
    if arms_mismatch and len(as_target) > 4:
        def mism(p):  # destabilising mismatch at the 3rd base from the 3' end (ARMS)
            b = p[-3]
            return p[:-3] + {"A": "C", "C": "A", "G": "T", "T": "G"}[b] + p[-2:]
        as_target, as_other = mism(as_target), mism(as_other)
    tail_t = KASP_TAILS["FAM"] if kasp else ""
    tail_o = KASP_TAILS["HEX"] if kasp else ""
    return [
        {"Primer": f"Allele-specific {orient} - target allele {target}" + (" (FAM tail)" if kasp else ""),
         "Sequence": tail_t + as_target, "Tm": round(float(primer_tm(as_target)), 1), "GC": round(gc_percent(as_target), 1), "Product_size": size},
        {"Primer": f"Allele-specific {orient} - other allele {other}" + (" (HEX tail)" if kasp else ""),
         "Sequence": tail_o + as_other, "Tm": round(float(primer_tm(as_other)), 1), "GC": round(gc_percent(as_other), 1), "Product_size": size},
        {"Primer": common_name, "Sequence": common["seq"], "Tm": common["tm"], "GC": common["gc"], "Product_size": size},
    ]


def snp_template(seqs, chrom, pos, vid, allele, ref_len, flank=450):
    """Sequence of the genome around the SNP in VCF orientation, with the given allele at index flank.
    Returns (template, located_on, strand) or None."""
    m = re.match(r"^([ACGTNacgtn]{5,})\.([ACGTNacgtn]{5,})$", str(vid or ""))
    hits = []
    if m:
        left, right = m.group(1).upper(), m.group(2).upper()
        # Parsnp: the right context starts with the reference base(s) of the SNP
        probes = [left + allele + right[ref_len:], left + allele + right]
        for probe in probes:
            hits = []
            for name, sq in seqs.items():
                for q, strand in ((probe, "+"), (revcomp(probe), "-")):
                    i = sq.find(q)
                    while i != -1 and len(hits) < 2:
                        hits.append((name, i, strand))
                        i = sq.find(q, i + 1)
            if len(hits) == 1:
                break
        if len(hits) != 1:
            return None
        name, i, strand = hits[0]
        sq = seqs[name]
        if strand == "+":
            c = i + len(left)
            win = sq[max(0, c - flank): c + flank + ref_len]
            off = c - max(0, c - flank)
        else:
            c = i + (len(probe) - len(left) - 1)   # genome index of the allele (rc), + strand
            s0, s1 = max(0, c - flank - ref_len + 1), min(len(sq), c + flank + 1)
            win = revcomp(sq[s0:s1])
            off = s1 - 1 - c
        return win, off, f"{name}:{c + 1}({strand})"
    if chrom in seqs:
        sq = seqs[chrom]
        c = int(pos) - 1
        if sq[c:c + len(allele)] != allele:
            return None
        s0 = max(0, c - flank)
        return sq[s0: c + flank + ref_len], c - s0, f"{chrom}:{pos}(+)"
    return None


def primers_layout():
    return dbc.Row([dbc.Col(dbc.Card([dbc.CardBody([
        html.H5("Diagnostic primers for a group"),
        html.Small("Primers designed on the fixed specific variants of the group (allele carried by all its genomes and by none of the "
                   "other genomes), on the sequence of a genome of the group. The other variable sites are masked so that no primer "
                   "overlaps them. Markers are chosen at least 1 kb apart.", style={"color": "grey"}),
        html.Div([
            html.Div([html.Span("Target group:", className="fw-bold"),
                      dcc.Dropdown(id="primers-group", options=[], clearable=False, style={"width": "200px"})],
                     style={"display": "flex", "alignItems": "center", "gap": "6px"}),
            html.Div([html.Span("Assay:", className="fw-bold"),
                      dcc.Dropdown(id="primers-mode", clearable=False, style={"width": "330px"}, value="allele",
                                   options=[{"label": "Allele-specific PCR (KASP / ARMS)", "value": "allele"},
                                            {"label": "Amplicon around the SNP (sequencing, HRM, CAPS)", "value": "amplicon"}])],
                     style={"display": "flex", "alignItems": "center", "gap": "6px"}),
            html.Div([html.Span("Product size:", className="fw-bold"),
                      dcc.Input(id="primers-size-min", type="number", value=80, min=50, step=10, style={"width": "75px"}),
                      html.Span("-"),
                      dcc.Input(id="primers-size-max", type="number", value=250, min=80, step=10, style={"width": "75px"}),
                      html.Span("bp")], style={"display": "flex", "alignItems": "center", "gap": "6px"}),
            html.Div([html.Span("Markers:", className="fw-bold"),
                      dcc.Input(id="primers-number", type="number", value=5, min=1, max=50, step=1, style={"width": "65px"})],
                     style={"display": "flex", "alignItems": "center", "gap": "6px"}),
            dcc.Checklist(id="primers-options", value=[], inline=True, inputStyle={"marginRight": "4px", "marginLeft": "10px"},
                          options=[{"label": "ARMS mismatch (3rd base from 3' end)", "value": "arms"},
                                   {"label": "KASP tails (FAM / HEX)", "value": "kasp"}]),
            html.Button("Design primers", id="run-primers", className="pe-btn-cta", n_clicks=0),
            dcc.Loading(html.Div(id="run-primers-status"), type="circle"),
        ], style={"display": "flex", "alignItems": "center", "gap": "14px", "flexWrap": "wrap", "margin": "10px 0"}),
        html.Div(id="primers-info", style={"color": "grey", "fontSize": "0.9em", "marginBottom": "6px"}),
        dag.AgGrid(id="table_primers", rowData=[], columnDefs=columnDefs_primers,
                   defaultColDef={"sortable": True, "resizable": True, "filter": True},
                   dashGridOptions={"pagination": True, "paginationPageSize": 30, "animateRows": False},
                   style={"height": "500px", "width": "100%"}),
        html.Button("Download primers", id="download_table_primers", className="thin-button", n_clicks=0),
        dcc.Download(id="download-primers"),
    ])], style=CARD_STYLE_POPGEN))], style={"padding": "15px"})


columnDefs_primers = [
    {"field": "Marker", "width": 110, "pinned": "left"},
    {"field": "SNP", "width": 130},
    {"field": "Variation", "headerName": "Ref/Alt", "width": 90},
    {"field": "Target_allele", "headerName": "Target allele", "width": 110},
    {"field": "Primer", "width": 300},
    {"field": "Sequence", "headerName": "Sequence 5'-3'", "width": 330, "cellStyle": {"fontFamily": "monospace"}},
    {"field": "Length", "width": 85},
    {"field": "Tm", "headerName": "Tm (C)", "width": 85},
    {"field": "GC", "headerName": "GC %", "width": 85},
    {"field": "Product_size", "headerName": "Product (bp)", "width": 110},
    {"field": "Binding_sites", "headerName": "3' binding sites in genome", "width": 120,
     "headerTooltip": "Occurrences of the 15 bases at the 3' end of the primer in the template genome (both strands): 1 = unique"},
    {"field": "Template", "headerName": "Template genome position", "flex": 1, "minWidth": 220},
]


def _vcf_ids(vcf_file):
    ids = {}
    with open(vcf_file) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t", 3)
            if len(p) > 2:
                ids[f"{p[0]}:{p[1]}"] = p[2]
    return ids


@app.callback(
    Output("table_primers", "rowData"),
    Output("primers-info", "children"),
    Output("run-primers-status", "children"),
    Input("run-primers", "n_clicks"),
    State("primers-group", "value"),
    State("primers-mode", "value"),
    State("primers-size-min", "value"),
    State("primers-size-max", "value"),
    State("primers-number", "value"),
    State("primers-options", "value"),
    State("current_session", "value"),
    State("projets", "value"),
    prevent_initial_call=True
)
def design_primers(n, group, mode, pmin, pmax, nmax, options, session, projets):
    if not n or not session:
        raise PreventUpdate
    err = lambda m: ([], "", html.Span(m, style={"color": "#B91C1C"}))
    spec_file = tmp_dir + "/" + str(session) + ".popgen_specific.tsv"
    groups_file = tmp_dir + "/" + str(session) + ".popgen_groups.json"
    if not group or not os.path.exists(spec_file) or not os.path.exists(groups_file):
        return err("Compute the statistics per group first.")
    pmin, pmax = int(pmin or 80), int(pmax or 250)
    if pmax < pmin + 20:
        return err("The maximum product size must be larger than the minimum.")
    nmax = max(1, min(int(nmax or 5), 50))
    options = options or []
    df_spec = pd.read_csv(spec_file, sep="\t", dtype={"SNP": str, "Chrom": str, "Group": str})
    groups = json.load(open(groups_file))
    df_list, _ = build_snps_tables(session)
    df_list = df_list.copy()
    df_list["SNP"] = df_list["SNP"].astype(str)
    cand = df_spec[(df_spec["Group"] == str(group))].merge(df_list[["SNP", "Ref", "Alt"]], on="SNP", how="left")
    cand = cand[cand["Type"].isin(["Transition", "Transversion"])]
    nb_fixed = int(cand["Fixed"].astype(bool).sum())
    if cand.empty:
        return err(f"No specific SNP for the group {group}.")
    # positions of all the variable sites, to mask them in the templates
    positions = df_list.groupby(df_list["Chrom"].astype(str))["Position"].apply(lambda s: np.sort(s.values)).to_dict()

    def nb_close(r, w=100):
        p = positions.get(str(r.Chrom), np.array([]))
        return int(((p >= r.Position - w) & (p <= r.Position + w)).sum())
    cand["close"] = [nb_close(r) for r in cand.itertuples()]
    cand = cand.sort_values(["Fixed", "Freq_in_group", "close"], ascending=[False, False, True])

    vids = _vcf_ids(tmp_dir + "/" + str(session) + ".selected_genomes.vcf")
    project_dir = _vntr_project_dir(projets)
    members = [g for g, grp in groups.items() if grp == str(group)]
    genome_seqs = []
    for g in members:
        if is_string_without_special_character(g):
            sq = read_genbank_sequences(project_dir, g)
            if sq:
                genome_seqs.append((g, sq))
        if len(genome_seqs) >= 2:
            break
    if not genome_seqs:
        return err(f"No GenBank sequence available for the genomes of the group {group}.")

    rows, chosen, tried = [], [], 0
    flank = max(450, pmax + 50)
    for r in cand.itertuples():
        if len(chosen) >= nmax or tried >= 300:
            break
        if any(c[0] == str(r.Chrom) and abs(c[1] - int(r.Position)) < 1000 for c in chosen):
            continue
        tried += 1
        target = r.Alt if r.Allele == "Alt" else r.Ref
        other = r.Ref if r.Allele == "Alt" else r.Alt
        tpl = None
        for g, sq in genome_seqs:
            tpl = snp_template(sq, str(r.Chrom), int(r.Position), vids.get(r.SNP), str(target), len(str(r.Ref)), flank=flank)
            if tpl:
                tpl = (g, sq) + tpl
                break
        if not tpl:
            continue
        g, sq, t, s, loc = tpl
        t = list(t)
        for p in positions.get(str(r.Chrom), []):
            k = s + int(p - r.Position)
            if p != r.Position and 0 <= k < len(t):
                t[k] = "N"
        res = design_snp_primers("".join(t), s, str(target), str(other), mode or "allele", pmin, pmax,
                                 arms_mismatch="arms" in options, kasp="kasp" in options)
        if not res:
            continue
        chosen.append((str(r.Chrom), int(r.Position)))
        marker = f"{group}_M{len(chosen)}"
        for pr in res:
            core = pr["Sequence"][-len(pr["Sequence"]):]
            for tail in KASP_TAILS.values():
                if core.startswith(tail):
                    core = core[len(tail):]
            k15 = core[-15:]
            sites = sum(seq.count(k15) + seq.count(revcomp(k15)) for seq in sq.values())
            rows.append({"Marker": marker, "SNP": r.SNP, "Variation": f"{r.Ref}/{r.Alt}", "Target_allele": target,
                         "Primer": pr["Primer"], "Sequence": pr["Sequence"], "Length": len(pr["Sequence"]),
                         "Tm": pr["Tm"], "GC": pr["GC"], "Product_size": pr["Product_size"],
                         "Binding_sites": sites, "Template": f"{g} {loc}" + ("" if r.Fixed else f" (freq. in group {r.Freq_in_group})")})
    pd.DataFrame(rows).to_csv(tmp_dir + "/" + str(session) + ".primers.tsv", sep="\t", index=False)
    engine = "primer3-py" if _primer3 is not None else "built-in nearest-neighbour model"
    info = (f"{len(chosen)} markers designed for {group} ({len(members)} genomes) from {nb_fixed} fixed specific SNPs "
            f"({tried} SNPs tried); Tm computed with the {engine}. "
            "Check the primers in silico (e.g. Primer-BLAST) before ordering.")
    if not chosen:
        return [], info, html.Span("No primer pair found: try a wider product size range or the other assay.", style={"color": "#B91C1C"})
    return rows, info, ""


@app.callback(
    Output("download-primers", "data"),
    Input("download_table_primers", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def download_primers(n, session):
    f = tmp_dir + "/" + str(session) + ".primers.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="diagnostic_primers.tsv")


# sNMF: ancestry coefficient of each genome in its assigned population (highest K), next to the
# cross-entropy (fills the right column at the height of the sNMF bar plots)
@app.callback(
    Output("sNMF_assignment", "figure"),
    Input("snps-snmf-header", "children"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def update_snmf_assignment_figure(header, session):
    rows = snmf_assignation_records(session) if session else []
    if not rows:
        return empty_figure()
    df = pd.DataFrame(rows)
    df = df[~df["population"].isin(["NA", "sNMF failed"])]
    if df.empty:
        return empty_figure()
    counts = df["population"].value_counts().to_dict()
    df["Population"] = df["population"].map(lambda p: f"{p} (n={counts[p]})")
    cmap = population_color_map(df["population"])
    cmap = {f"{p} (n={counts[p]})": c for p, c in cmap.items()}
    order = sorted(df["Population"].unique(), key=natural_key)
    fig = px.strip(df, x="Population", y="ancestry", color="Population", hover_name="strain",
                   color_discrete_map=cmap, category_orders={"Population": order})
    fig.add_hline(y=0.9, line_dash="dot", line_color="grey", annotation_text="0.9", annotation_position="right")
    fig.update_traces(marker=dict(size=9, line=dict(width=0.5, color="white")), jitter=0.4)
    nb_adm = int((df["ancestry"] < 0.9).sum())
    fig.update_layout(title=f"Ancestry coefficient in the assigned population ({nb_adm} admixed genomes < 0.9)",
                      yaxis_title="Ancestry coefficient", yaxis_range=[0, 1.05], showlegend=False,
                      height=400, margin=dict(l=10, r=10, t=50, b=10))
    return fig


##############################################################################################
# Genes - diagnostic primers of presence / absence: PCR on genes present in all the genomes of
# the selected group and absent from the other genomes (clusters respecting the PAV pattern).
# Primers: conserved in the copies of the gene of all the target genomes (exact match), 3' end
# (15 bases) absent from the genes of the non-target genomes; same design functions as for SNPs.
##############################################################################################

def read_fna_genes(project_dir, strain):
    """{gene id: nucleotide sequence} of a genome (.fna of the genes)."""
    f = os.path.join(project_dir, "genomes", "genomes", str(strain) + ".fna")
    seqs, cur, buf = {}, None, []
    if not os.path.exists(f):
        return seqs
    with open(f, errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cur:
        seqs[cur] = "".join(buf).upper()
    return seqs


def _gene_id(cell):
    """First gene of a cell of the ortholog matrix ('gnl|Bakta|CIX4228_19895,...' -> CIX4228_19895)."""
    first = str(cell).split(",")[0].strip()
    return first.split("|")[-1] if first not in ("-", "", "nan") else None


@lru_cache(maxsize=2)
def _nontarget_gene_index(project_dir, others, version):
    """Unique gene sequences of the non-target genomes concatenated in one string (genomes of a species
    share most of their genes): returns (big string, start offsets, list of genome sets)."""
    seq_genomes = {}
    for g in others:
        if is_string_without_special_character(g):
            for sq in read_fna_genes(project_dir, g).values():
                seq_genomes.setdefault(sq, set()).add(g)
    seqs = list(seq_genomes)
    starts, pos = [], 0
    for sq in seqs:
        starts.append(pos)
        pos += len(sq) + 1
    return "|".join(seqs), starts, [seq_genomes[sq] for sq in seqs]


def _offtarget_genomes(index, kmer):
    import bisect
    big, starts, genome_sets = index
    found = set()
    for q in {kmer, revcomp(kmer)}:
        i = big.find(q)
        while i != -1:
            found |= genome_sets[bisect.bisect_right(starts, i) - 1]
            i = big.find(q, i + 1)
    return found


def _conserved(seq, copies):
    return all(seq in c or revcomp(seq) in c for c in copies)


def design_gene_primers(template, copies, pmin, pmax, excluded=()):
    kw = dict(tm_min=57, tm_max=63)
    lefts = [p for p in _candidates_left(template, 0, len(template) - 1, **kw)
             if p["seq"] not in excluded and _conserved(p["seq"], copies)]
    rights = [p for p in _candidates_right(template, 0, len(template) - 1, **kw)
              if p["seq"] not in excluded and _conserved(revcomp(p["seq"]), copies)]
    best = _best_pair(lefts, rights, pmin, pmax, max_dtm=2.0)
    if not best:
        return None
    _, l, r, size = best
    return l, r, size





##############################################################################################
# Genes - level 3 (after the hierarchical clustering): groups of genomes (clusters of the
# hierarchical clustering, a metadata column or the manual PAV selection), genes specific to each
# group (with a tolerance), their positions on a genome of the group, and diagnostic primers of
# presence / absence with an in silico PCR on all the analysed genomes (sensitivity / specificity).
##############################################################################################
GG_CLUSTERING = "HierarchicalClustering"
GG_MANUAL = "Manual selection (PAV pattern)"
GG_EXCLUDED = {"Strain name", "strain", "cluster", GG_CLUSTERING}


def gg_group_options(session):
    options = [{"label": "Clusters of the hierarchical clustering", "value": GG_CLUSTERING}]
    f = tmp_dir + "/" + str(session) + ".df_metadata3.csv"
    if os.path.exists(f):
        try:
            df = pd.read_csv(f)
            for c in df.columns:
                if c in GG_EXCLUDED or c.startswith("Unnamed"):
                    continue
                n = df[c].dropna().astype(str).nunique()
                if 2 <= n <= 30:
                    options.append({"label": c, "value": c})
        except Exception as e:
            print("Could not read metadata for the groups of genomes:", e)
    options.append({"label": GG_MANUAL, "value": GG_MANUAL})
    return options


def gg_groups(session, group_by, specific_to, genomes):
    """{genome: group} for the analysed genomes, and the color map of the groups."""
    if group_by == GG_MANUAL:
        sel = set(specific_to or [])
        groups = {g: ("Selection" if g in sel else "Others") for g in genomes}
        return groups, {"Selection": "red", "Others": "#7f7f7f"}
    if group_by in (None, GG_CLUSTERING):
        f = tmp_dir + "/" + str(session) + ".clusters.tsv"
        if not os.path.exists(f):
            return {}, {}
        df = pd.read_csv(f, sep="\t", dtype=str)
        ccol = next((c for c in (GG_CLUSTERING, "cluster") if c in df.columns), df.columns[-1])
        groups = {str(s): f"Cluster_{c}" for s, c in zip(df["strain"], df[ccol]) if str(s) in genomes}
        return groups, category_color_map(groups.values())
    df = fix_metadata_years(pd.read_csv(tmp_dir + "/" + str(session) + ".df_metadata3.csv"))
    values = df[group_by].map(clean_country) if group_by == "Country" else df[group_by]
    groups = {str(s): str(v) for s, v in zip(df["Strain name"], values) if str(s) in genomes and not is_missing_category(v)}
    return groups, category_color_map(groups.values())


def gg_gene_fst(matrix, groups, fst_min):
    """Hudson FST of each gene (presence / absence = haploid biallelic marker) between each group and
    the other genomes. Keeps the genes with FST >= fst_min and more frequent in the group (genes whose
    presence characterises the group). FST = 1 <=> present in all the genomes of the group and absent
    from all the others. Returns a DataFrame."""
    m = matrix.loc[[g for g in matrix.index if g in groups]].fillna(0).astype(float) > 0
    vals = m.values.astype(float)
    out = []
    for grp in sorted(set(groups.values()), key=natural_key):
        mask = np.array([groups[g] == grp for g in m.index])
        n1, n2 = mask.sum(), (~mask).sum()
        if n1 < 1 or n2 < 1:
            continue
        p1, p2 = vals[mask].mean(axis=0), vals[~mask].mean(axis=0)
        num = (p1 - p2) ** 2
        if n1 > 1:
            num = num - p1 * (1 - p1) / (n1 - 1)
        if n2 > 1:
            num = num - p2 * (1 - p2) / (n2 - 1)
        den = p1 * (1 - p2) + p2 * (1 - p1)
        with np.errstate(divide="ignore", invalid="ignore"):
            fst = np.where(den > 0, num / den, np.nan)
        keep = (fst >= fst_min - 1e-9) & (p1 > p2)
        for j in np.where(keep)[0]:
            out.append({"Group": grp, "Cluster": str(m.columns[j]), "FST": round(float(fst[j]), 3),
                        "Presence_in_group": round(float(p1[j]) * 100, 1),
                        "Presence_in_others": round(float(p2[j]) * 100, 1),
                        "Strict": bool(p1[j] == 1 and p2[j] == 0)})
    df = pd.DataFrame(out, columns=["Group", "Cluster", "FST", "Presence_in_group", "Presence_in_others", "Strict"])
    order = {g: i for i, g in enumerate(sorted(set(groups.values()), key=natural_key))}
    df["_order"] = df["Group"].map(order)
    df = df.sort_values(["_order", "FST", "Presence_in_group"], ascending=[True, False, False])
    return df.drop(columns="_order").reset_index(drop=True)


def _locus_lengths(project_dir, strain):
    f = os.path.join(project_dir, "genomes", "genomes", str(strain) + ".gb")
    lengths = {}
    if os.path.exists(f):
        try:
            lengths = {name: length for name, length in _genbank_record_lengths(f) if length > 0}
        except Exception as e:
            logger.warning("Could not read the sequence lengths of %s: %s", f, e)
    return lengths


def _ptt_positions(project_dir, strain):
    """{gene id (PID / Synonym / Gene): (block_id, start, end, product)} from the .ptt of a genome."""
    f = os.path.join(project_dir, "genomes", "genomes", str(strain) + ".ptt")
    pos = {}
    if not os.path.exists(f):
        return pos
    with open(f, errors="replace") as fh:
        header = None
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if cols[0] == "Location":
                header = cols
                continue
            if header is None or ".." not in cols[0]:
                continue
            row = dict(zip(header, cols))
            try:
                a, b = row["Location"].split("..")
            except ValueError:
                continue
            rec = (row.get("block_id") or "chr1", int(a), int(b), row.get("Product", ""))
            for k in ("PID", "Synonym", "Gene"):
                v = row.get(k)
                if v and v != "-":
                    pos.setdefault(v, rec)
                    pos.setdefault(v.split("|")[-1], rec)
    return pos


def gg_layout():
    return analysis_level(3, "Groups of genomes", "genes specific to each group, positions and diagnostic primers", [
        html.Div([
            html.Div([
                html.Span("Groups defined by:", className="fw-bold"),
                dcc.Dropdown(id="ggroups-groupby", options=[{"label": "Clusters of the hierarchical clustering", "value": GG_CLUSTERING}],
                             value=GG_CLUSTERING, clearable=False, style={"width": "300px"}),
                html.Span("Group-specific genes: FST (group vs other genomes) >=", className="fw-bold"),
                dcc.Input(id="ggroups-fst-min", type="number", value=1, min=0.5, max=1, step=0.05, style={"width": "75px"}),
                html.Button("Compute FST and statistics per group", id="ggroups-run", className="pe-btn-cta", n_clicks=0),
                dcc.Loading(html.Div(id="ggroups-run-status"), type="circle"),
            ], style={"display": "flex", "alignItems": "center", "gap": "8px", "flexWrap": "wrap"}),
            html.Small("Same approach as for the SNPs: each gene is a presence / absence marker (haploid). Hudson FST between each "
                       "group and the other genomes; FST = 1 = present in all the genomes of the group and absent from all the others. "
                       "Only the genes more frequent in the group are kept (a PCR detects a presence).", style={"color": "grey"}),
        ], style={"paddingLeft": "15px", "paddingBottom": "10px"}),
        html.Div(id="ggroups-results", style={"display": "none"}, children=[
            html.H5(id="ggroups-header", style={"color": "#1f4e79", "paddingTop": "10px"}),
            dbc.Row([
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.H5("Statistics per group"),
                    dag.AgGrid(id="table_ggroups_summary", rowData=[], columnDefs=[],
                               defaultColDef={"sortable": True, "resizable": True, "filter": True},
                               dashGridOptions={"animateRows": False, "domLayout": "autoHeight"}, style={"width": "100%"}),
                    dcc.Graph(id="ggroups-fst", style={"height": "420px", "marginTop": "10px"}),
                    html.H5("Group-specific genes", id="ggroups-genes-title", style={"marginTop": "15px"}),
                    dag.AgGrid(id="table_ggroups_genes", rowData=[], columnDefs=[],
                               defaultColDef={"sortable": True, "resizable": True, "filter": True},
                               dashGridOptions={"pagination": True, "paginationPageSize": 15, "animateRows": False},
                               style={"height": "480px", "width": "100%"}),
                    html.Button("Download table", id="download_table_ggroups_genes", className="thin-button", n_clicks=0),
                    dcc.Download(id="download-ggroups-genes"),
                ])], style=CARD_STYLE_POPGEN), width=5),
                dbc.Col(dbc.Card([dbc.CardBody([
                    html.Div([
                        html.Span("Specific genes of the group:", className="fw-bold"),
                        dcc.Dropdown(id="ggroups-circos-group", options=[], clearable=False, style={"width": "220px"}),
                    ], style={"display": "flex", "alignItems": "center", "gap": "8px", "justifyContent": "center"}),
                    html.Div(id="ggroups-circos-info", style={"color": "grey", "fontSize": "0.85em", "margin": "4px"}),
                    html.Div(id="ggroups-circos-legend", style={"fontSize": "0.85em"}),
                    dcc.Loading(dash_bio.Circos(id="circos-ggroups", layout=[], config=layout_config, tracks=[],
                                                style={"height": "800px"}), style={"overflowX": "auto"}),
                ], style={"textAlign": "center"})], style=CARD_STYLE_POPGEN), width=7),
            ], style={"padding": "15px"}),
            dbc.Row([dbc.Col(dbc.Card([dbc.CardBody([
                html.H5("Diagnostic primers (presence / absence)"),
                html.Small("Primers designed on the group-specific genes (FST = 1 first), identical in all the copies of "
                           "the gene of the group. In silico PCR on the genes of all the analysed genomes: a genome is predicted positive "
                           "when the 3' ends (15 bases) of both primers are found in its genes. Sensitivity = positive genomes of the group, "
                           "specificity = negative other genomes.", style={"color": "grey"}),
                html.Div([
                    html.Div([html.Span("Target group:", className="fw-bold"),
                              dcc.Dropdown(id="ggroups-primers-group", options=[], clearable=False, style={"width": "200px"})],
                             style={"display": "flex", "alignItems": "center", "gap": "6px"}),
                    html.Div([html.Span("Product size:", className="fw-bold"),
                              dcc.Input(id="ggroups-size-min", type="number", value=150, min=50, step=10, style={"width": "75px"}),
                              html.Span("-"),
                              dcc.Input(id="ggroups-size-max", type="number", value=500, min=100, step=10, style={"width": "75px"}),
                              html.Span("bp")], style={"display": "flex", "alignItems": "center", "gap": "6px"}),
                    html.Div([html.Span("Markers per group:", className="fw-bold"),
                              dcc.Input(id="ggroups-number", type="number", value=5, min=1, max=20, step=1, style={"width": "65px"})],
                             style={"display": "flex", "alignItems": "center", "gap": "6px"}),
                    html.Button("Design primers", id="ggroups-primers-run", className="pe-btn-cta", n_clicks=0),
                    dcc.Loading(html.Div(id="ggroups-primers-status"), type="circle"),
                ], style={"display": "flex", "alignItems": "center", "gap": "14px", "flexWrap": "wrap", "margin": "10px 0"}),
                html.Div(id="ggroups-primers-info", style={"color": "grey", "fontSize": "0.9em"}),
                html.Div(id="ggroups-primers-combination", style={"margin": "6px 0"}),
                dag.AgGrid(id="table_ggroups_primers", rowData=[], columnDefs=columnDefs_ggroups_primers,
                           defaultColDef={"sortable": True, "resizable": True, "filter": True},
                           dashGridOptions={"pagination": True, "paginationPageSize": 30, "animateRows": False},
                           style={"height": "450px", "width": "100%"}),
                html.Button("Download primers", id="download_table_ggroups_primers", className="thin-button", n_clicks=0),
                dcc.Download(id="download-ggroups-primers"),
                dcc.Store(id="ggroups-markers", data={}),
            ])], style=CARD_STYLE_POPGEN))], style={"padding": "15px"}),
        ]),
    ])


columnDefs_ggroups_primers = [
    {"field": "Group", "width": 110, "pinned": "left"},
    {"field": "Marker", "width": 90, "pinned": "left"},
    {"field": "Cluster", "width": 95},
    {"field": "Product", "headerName": "Gene product", "width": 220},
    {"field": "Primer", "width": 95},
    {"field": "Sequence", "headerName": "Sequence 5'-3'", "width": 240, "cellStyle": {"fontFamily": "monospace"}},
    {"field": "Tm", "headerName": "Tm (C)", "width": 85},
    {"field": "GC", "headerName": "GC %", "width": 80},
    {"field": "Product_size", "headerName": "Product (bp)", "width": 110},
    {"field": "Sensitivity", "headerName": "Sensitivity (%)", "width": 125, "filter": "agNumberColumnFilter"},
    {"field": "Specificity", "headerName": "Specificity (%)", "width": 125, "filter": "agNumberColumnFilter"},
    {"field": "False_positives", "headerName": "Other genomes predicted positive", "width": 200},
    {"field": "Template", "headerName": "Template gene", "width": 220},
]


def _gg_cell_style(cmap):
    return {"styleConditions": [{"condition": f"params.value == {json.dumps(g)}",
                                 "style": {"backgroundColor": col, "color": "white", "fontWeight": "bold"}}
                                for g, col in cmap.items()]}


def _gg_session_matrix(session):
    f = tmp_dir + "/" + str(session) + ".matrix01.tsv"
    if not os.path.exists(f):
        return None
    m = pd.read_csv(f, sep="\t", index_col=0)
    m.index = m.index.astype(str)
    m.columns = m.columns.astype(str)
    return m


@app.callback(
    Output("ggroups-groupby", "options"),
    Input("genes-clustering-header", "children"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def gg_update_options(header, session):
    if not session:
        raise PreventUpdate
    return gg_group_options(session)


@app.callback(
    Output("ggroups-results", "style"),
    Output("ggroups-header", "children"),
    Output("table_ggroups_summary", "rowData"),
    Output("table_ggroups_summary", "columnDefs"),
    Output("table_ggroups_genes", "rowData"),
    Output("table_ggroups_genes", "columnDefs"),
    Output("ggroups-genes-title", "children"),
    Output("ggroups-circos-group", "options"),
    Output("ggroups-circos-group", "value"),
    Output("ggroups-primers-group", "options"),
    Output("ggroups-primers-group", "value"),
    Output("ggroups-markers", "data"),
    Output("ggroups-run-status", "children"),
    Output("ggroups-fst", "figure"),
    Input("ggroups-run", "n_clicks"),
    State("ggroups-groupby", "value"),
    State("ggroups-fst-min", "value"),
    State("specific_to", "value"),
    State("current_session", "value"),
    State("projets", "value"),
    prevent_initial_call=True
)
def gg_compute(n, group_by, fst_min, specific_to, session, projets):
    if not n or not session:
        raise PreventUpdate
    fail = lambda m: ({"display": "none"}, "", [], [], [], [], "", [], None, [], None, {},
                      html.Span(m, style={"color": "#B91C1C"}), empty_figure())
    matrix = _gg_session_matrix(session)
    if matrix is None:
        return fail("Presence / absence matrix not found.")
    if group_by == GG_MANUAL and not specific_to:
        return fail("Select a group of genomes first (PAV pattern).")
    groups, cmap = gg_groups(session, group_by, specific_to, set(matrix.index))
    names = sorted(set(groups.values()), key=natural_key)
    if len(names) < 2:
        return fail("At least 2 groups are needed (run the hierarchical clustering or choose another grouping).")
    fst_min = float(fst_min if fst_min is not None else 1.0)
    df = gg_gene_fst(matrix, groups, fst_min)
    # pairwise FST between groups on all the genes (same estimator as for the SNPs)
    sub = matrix.loc[[g for g in matrix.index if g in groups]].fillna(0).astype(float)
    sub = (sub > 0).astype(float).T
    sub = sub[(sub.sum(axis=1) > 0) & (sub.sum(axis=1) < sub.shape[1])]       # accessory genes only
    _, df_fst, _ = popgen_statistics(sub, groups, 1000)
    fig_fst = px.imshow(df_fst.astype(float), text_auto=".3f", color_continuous_scale="Purples", zmin=0,
                        labels=dict(color="FST"), aspect="auto")
    off = df_fst.values[~np.eye(len(df_fst), dtype=bool)].astype(float)
    mean_fst = np.nanmean(off) if off.size and not np.isnan(off).all() else float("nan")
    single = [g for g in names if sum(1 for v in groups.values() if v == g) < 2]
    note = f" (not computed for groups of 1 genome: {', '.join(single)})" if single else ""
    fig_fst.update_layout(title=f"Pairwise FST on {len(sub)} accessory genes - mean = {mean_fst:.3f}{note}",
                          height=420, margin=dict(l=10, r=10, t=50, b=10))

    # products of the genes (functions of the clusters)
    project_dir = _vntr_project_dir(projets)
    prod = {}
    f_func = project_dir + "/functions_of_clusters.tsv"
    if os.path.exists(f_func):
        try:
            dff = pd.read_csv(f_func, sep="\t", header=None, dtype=str)
            if dff.shape[1] >= 2:
                prod = dict(zip(dff.iloc[:, 0].astype(str), dff.iloc[:, -1].astype(str)))
        except Exception:
            prod = {}
    df["Product"] = df["Cluster"].map(lambda c: prod.get(c, ""))
    df.to_csv(tmp_dir + "/" + str(session) + ".ggroups_genes.tsv", sep="\t", index=False)
    with open(tmp_dir + "/" + str(session) + ".ggroups.json", "w") as fh:
        json.dump({"groups": groups, "colors": cmap}, fh)

    summary = []
    pres = matrix.loc[[g for g in matrix.index if g in groups]].fillna(0).astype(float) > 0
    for g in names:
        members = [x for x in pres.index if groups[x] == g]
        mg = pres.loc[members]
        nb_pan = int(mg.any(axis=0).sum())
        nb_core = int(mg.all(axis=0).sum())
        dg = df[df["Group"] == g]
        summary.append({"Group": g, "Genomes": len(members), "Pangenes": nb_pan, "Core_genes": nb_core,
                        "Accessory_genes": nb_pan - nb_core, "FST_1": int(dg["Strict"].sum()), "FST_min": len(dg)})
    summary_defs = [{"field": "Group", "cellStyle": _gg_cell_style(cmap), "width": 120, "pinned": "left"},
                    {"field": "Genomes", "width": 90},
                    {"field": "Pangenes", "width": 100},
                    {"field": "Core_genes", "headerName": "Core genes of the group", "width": 120},
                    {"field": "Accessory_genes", "headerName": "Accessory in the group", "width": 120},
                    {"field": "FST_1", "headerName": "Specific genes (FST = 1)", "width": 130},
                    {"field": "FST_min", "headerName": f"Genes with FST >= {fst_min:g}", "flex": 1, "minWidth": 120}]
    gene_defs = [{"field": "Group", "cellStyle": _gg_cell_style(cmap), "width": 115, "pinned": "left"},
                 {"field": "Cluster", "width": 95},
                 {"field": "Product", "flex": 1, "minWidth": 180},
                 {"field": "FST", "width": 80, "filter": "agNumberColumnFilter"},
                 {"field": "Presence_in_group", "headerName": "% of the group", "width": 120, "filter": "agNumberColumnFilter"},
                 {"field": "Presence_in_others", "headerName": "% of the others", "width": 120, "filter": "agNumberColumnFilter"},
                 {"field": "Strict", "headerName": "FST = 1", "width": 90}]
    first = next((x["Group"] for x in summary if x["FST_min"] > 0), names[0])
    header = (f"{len(names)} groups defined by {group_by} ({len(groups)} genomes, {matrix.shape[1]} pangenes); "
              f"group-specific genes = FST (group vs others) >= {fst_min:g}, more frequent in the group")
    return ({"display": "block"}, header, summary, summary_defs, df.to_dict("records"), gene_defs,
            f"Group-specific genes: {len(df)} ({int(df['Strict'].sum())} with FST = 1)",
            names, first, names, first, {}, "", fig_fst)


@app.callback(
    Output("circos-ggroups", "layout"),
    Output("circos-ggroups", "tracks"),
    Output("ggroups-circos-info", "children"),
    Output("ggroups-circos-legend", "children"),
    Input("ggroups-circos-group", "value"),
    Input("ggroups-markers", "data"),
    State("current_session", "value"),
    State("projets", "value"),
    State("reference", "value"),
    prevent_initial_call=True
)
def gg_circos(group, markers, session, projets, reference):
    gfile = tmp_dir + "/" + str(session) + ".ggroups.json"
    tfile = tmp_dir + "/" + str(session) + ".ggroups_genes.tsv"
    if not group or not session or not os.path.exists(gfile) or not os.path.exists(tfile):
        raise PreventUpdate
    meta = json.load(open(gfile))
    members = [g for g, v in meta["groups"].items() if v == group]
    color = meta["colors"].get(group, "#3B82F6")
    project_dir = _vntr_project_dir(projets)
    # genome used for the positions: the reference if it belongs to the group, else the first member with a .ptt
    candidates = ([reference] if reference in members else []) + members
    genome, positions = None, {}
    for g in candidates:
        if g and is_string_without_special_character(str(g)):
            positions = _ptt_positions(project_dir, g)
            if positions:
                genome = g
                break
    if not genome:
        return [], [], f"No gene positions (.ptt) available for the genomes of {group}.", ""
    df = pd.read_csv(tfile, sep="\t", dtype={"Cluster": str, "Group": str})
    df = df[df["Group"] == group]
    matrix_file = project_dir + "/1.Orthologs_Cluster.txt"
    header, matrix = _load_ortholog_rows(matrix_file, _mtime(matrix_file)) if os.path.exists(matrix_file) else ([], {})
    col = header.index(genome) if genome in header else None
    marker_clusters = set((markers or {}).get(group, []))
    strict, tol, mk, blocks = [], [], [], {}
    for r in df.itertuples():
        line = matrix.get(str(r.Cluster))
        if not line or col is None:
            continue
        cells = line.rstrip("\n").split("\t")
        if col >= len(cells):
            continue
        for gene in str(cells[col]).split(","):
            gene = gene.strip()
            rec = positions.get(gene) or positions.get(gene.split("|")[-1])
            if not rec:
                continue
            block, a, b, product = rec
            blocks[block] = max(blocks.get(block, 0), b)
            d = {"block_id": block, "start": a, "end": b, "name": f"Cluster {r.Cluster}: {r.Product if isinstance(r.Product, str) else ''}"}
            (strict if r.Strict else tol).append(d)
            if str(r.Cluster) in marker_clusters:
                mk.append({"block_id": block, "position": int((a + b) / 2), "value": 1, "name": f"Primers on cluster {r.Cluster}"})
    lengths = _locus_lengths(project_dir, genome)
    order = list(lengths) if lengths else sorted(blocks)
    layout = [{"id": b, "label": b if len(order) <= 10 else "", "len": int(lengths.get(b, blocks.get(b, 0))), "color": "#4d4d4d"}
              for b in order if lengths.get(b, blocks.get(b, 0))]
    tracks = [
        {"type": "HIGHLIGHT", "data": strict, "config": {"innerRadius": 300, "outerRadius": 350, "color": color, "tooltipContent": {"name": "name"}}},
        {"type": "HIGHLIGHT", "data": tol, "config": {"innerRadius": 245, "outerRadius": 295, "color": color, "opacity": 0.45,
                                                     "tooltipContent": {"name": "name"}}},
        {"type": "SCATTER", "data": mk, "config": {"innerRadius": 200, "outerRadius": 240, "min": 0, "max": 2, "color": "#111827",
                                                   "strokeWidth": 0, "size": 40, "shape": "triangle", "tooltipContent": {"name": "name"}}},
    ]
    sq = lambda c, o=1: html.Span(style={"display": "inline-block", "width": "10px", "height": "10px", "backgroundColor": c,
                                         "opacity": o, "borderRadius": "3px", "marginRight": "5px"})
    legend = [sq(color), html.Span(f"FST = 1 ({len(strict)})", style={"marginRight": "14px"}),
              sq(color, 0.45), html.Span(f"FST >= threshold ({len(tol)})", style={"marginRight": "14px"}),
              html.Span("▲ ", style={"color": "#111827"}), html.Span("Genes with diagnostic primers")]
    info = f"Positions on {genome} ({'reference genome' if genome == reference else 'genome of the group'}); " \
           f"genes absent from this genome are not shown."
    return layout, tracks, info, legend


@app.callback(
    Output("circos-ggroups", "config"),
    Input("circos-ggroups", "layout"),
    prevent_initial_call=True
)
def gg_circos_ticks(circos_layout):
    return circos_config_for_layout(circos_layout)


def _gg_combination(target_set, others_set, marker_positives):
    """Greedy combination of presence markers (a genome is assigned to the group when it is positive
    for all the markers of the combination) minimising the false positives."""
    if not marker_positives:
        return None
    score = lambda pos: (len(pos & target_set), -len(pos & others_set))
    names = sorted(marker_positives, key=lambda m: -(len(marker_positives[m] & target_set) / max(len(target_set), 1)
                                                     - len(marker_positives[m] & others_set) / max(len(others_set), 1)))
    chosen = [names[0]]
    pos = set(marker_positives[names[0]])
    while pos & others_set:
        best = None
        for m in names:
            if m in chosen:
                continue
            new = pos & marker_positives[m]
            if len(new & others_set) < len(pos & others_set) and len(new & target_set) >= len(pos & target_set) - 0:
                if best is None or score(new) > score(best[1]):
                    best = (m, new)
        if not best:
            break
        chosen.append(best[0]); pos = best[1]
    sens = 100.0 * len(pos & target_set) / max(len(target_set), 1)
    spec = 100.0 * (1 - len(pos & others_set) / max(len(others_set), 1))
    return chosen, sens, spec


@app.callback(
    Output("table_ggroups_primers", "rowData"),
    Output("table_ggroups_primers", "columnDefs"),
    Output("ggroups-primers-info", "children"),
    Output("ggroups-primers-combination", "children"),
    Output("ggroups-markers", "data", allow_duplicate=True),
    Output("ggroups-primers-status", "children"),
    Input("ggroups-primers-run", "n_clicks"),
    State("ggroups-primers-group", "value"),
    State("ggroups-size-min", "value"),
    State("ggroups-size-max", "value"),
    State("ggroups-number", "value"),
    State("ggroups-markers", "data"),
    State("current_session", "value"),
    State("projets", "value"),
    prevent_initial_call=True
)
def gg_primers(n, group, pmin, pmax, nmax, markers_store, session, projets):
    if not n or not session or not group:
        raise PreventUpdate
    err = lambda m: (no_update, no_update, "", "", no_update, html.Span(m, style={"color": "#B91C1C"}))
    gfile = tmp_dir + "/" + str(session) + ".ggroups.json"
    tfile = tmp_dir + "/" + str(session) + ".ggroups_genes.tsv"
    if not os.path.exists(gfile) or not os.path.exists(tfile):
        return err("Compute the genes specific to each group first.")
    pmin, pmax = int(pmin or 150), int(pmax or 500)
    if pmax < pmin + 20:
        return err("The maximum product size must be larger than the minimum.")
    nmax = max(1, min(int(nmax or 5), 20))
    meta = json.load(open(gfile))
    groups, cmap = meta["groups"], meta["colors"]
    analysed = sorted(groups)
    targets = [g for g in analysed if groups[g] == group]
    target_set, others_set = set(targets), set(analysed) - set(targets)
    df = pd.read_csv(tfile, sep="\t", dtype={"Cluster": str, "Group": str})
    df = df[df["Group"] == group]
    if df.empty:
        return err(f"No specific gene for {group}: lower the FST threshold.")
    project_dir = _vntr_project_dir(projets)
    matrix_file = project_dir + "/1.Orthologs_Cluster.txt"
    if not os.path.exists(matrix_file):
        return err("Ortholog matrix not found.")
    header, matrix = _load_ortholog_rows(matrix_file, _mtime(matrix_file))
    col = {g: i for i, g in enumerate(header)}
    target_genes = {g: read_fna_genes(project_dir, g) for g in targets if is_string_without_special_character(g)}
    if not any(target_genes.values()):
        return err("Gene sequences (.fna) not available for the genomes of the group.")
    index = _nontarget_gene_index(project_dir, tuple(analysed), _mtime(matrix_file))   # genes of all the analysed genomes

    def in_silico(l, r):
        return _offtarget_genomes(index, l[-15:]) & _offtarget_genomes(index, r[-15:])

    rows, positives, tried, nb_rejected, nb_mobile, nb_homolog, examined = [], {}, 0, 0, 0, 0, 0
    t_start, timed_out = time_module.time(), False
    min_spec = 80.0
    mobile = re.compile(r"transposase|integrase|recombinase|\bIS\d|insertion element|phage|resolvase", re.I)
    for r in df.itertuples():
        if isinstance(r.Product, str) and mobile.search(r.Product):
            nb_mobile += 1          # mobile elements: homologous copies in the other genomes, poor diagnostic markers
            continue
        if len(positives) >= nmax or tried >= 40:
            break
        line = matrix.get(str(r.Cluster))
        if not line:
            continue
        cells = line.rstrip("\n").split("\t")
        copies, template, template_name = [], None, ""
        for g in targets:
            gid = _gene_id(cells[col[g]]) if g in col and col[g] < len(cells) else None
            sq = target_genes.get(g, {}).get(gid) if gid else None
            if sq:
                copies.append(sq)
                if template is None or len(sq) > len(template):
                    template, template_name = sq, f"{gid} ({g}, {len(sq)} bp)"
        if template is None or len(template) < pmin + 10:
            continue
        examined += 1
        if examined > 300 or time_module.time() - t_start > 45:   # time budget
            timed_out = time_module.time() - t_start > 45
            break
        # quick pre-filter: 3 probes of 20 bp along the gene; homologous copies in the other genomes -> skip
        probes = [template[int(len(template) * f) - 10: int(len(template) * f) + 10] for f in (0.25, 0.5, 0.75)]
        hits = sum(1 for pr in probes if len(_offtarget_genomes(index, pr) & others_set) > (100 - min_spec) / 100 * len(others_set))
        if hits == 3:
            nb_homolog += 1
            continue
        tried += 1
        excluded, best = set(), None
        win = max(1000, pmax + 200)
        if len(template) > win:             # long genes: central window
            c0 = (len(template) - win) // 2
            template = template[c0:c0 + win]
        kw = dict(tm_min=57, tm_max=63)
        lefts = [p for p in _candidates_left(template, 0, len(template) - 1, lmin=18, lmax=24, **kw) if _conserved(p["seq"], copies)]
        rights = [p for p in _candidates_right(template, 0, len(template) - 1, lmin=18, lmax=24, **kw) if _conserved(revcomp(p["seq"]), copies)]
        for attempt in range(3):
            res = _best_pair([p for p in lefts if p["seq"] not in excluded], [p for p in rights if p["seq"] not in excluded],
                             pmin, pmax, max_dtm=2.0)
            if not res:
                break
            _, l, rr, size = res
            pos = in_silico(l["seq"], rr["seq"])
            sens = 100.0 * len(pos & target_set) / max(len(target_set), 1)
            spec = 100.0 * (1 - len(pos & others_set) / max(len(others_set), 1))
            if best is None or sens + spec > best[4] + best[5]:
                best = (l, rr, size, pos, sens, spec)
            if spec >= 100 - max_out_tolerance(df, r) and sens >= 50:
                break
            excluded.update([l["seq"], rr["seq"]])
        if not best:
            continue
        if best[5] < min_spec:          # primers predicted to amplify too many other genomes (homologous genes)
            nb_rejected += 1
            continue
        l, rr, size, pos, sens, spec = best
        marker = f"M{len(positives) + 1}"
        positives[marker] = pos
        fp = sorted(pos & others_set)
        for name, p in (("Forward", l), ("Reverse", rr)):
            rows.append({"Group": group, "Marker": marker, "Cluster": str(r.Cluster),
                         "Product": r.Product if isinstance(r.Product, str) else "",
                         "Primer": name, "Sequence": p["seq"], "Tm": p["tm"], "GC": p["gc"], "Product_size": size,
                         "Sensitivity": round(sens, 1), "Specificity": round(spec, 1),
                         "False_positives": ", ".join(fp[:10]) + (f" (+{len(fp) - 10})" if len(fp) > 10 else ""),
                         "Template": template_name})
    pd.DataFrame(rows).to_csv(tmp_dir + "/" + str(session) + ".ggroups_primers.tsv", sep="\t", index=False)
    store = dict(markers_store or {})
    store[group] = sorted({x["Cluster"] for x in rows})
    defs = [dict(d, cellStyle=_gg_cell_style(cmap)) if d["field"] == "Group" else d for d in columnDefs_ggroups_primers]
    engine = "primer3-py" if _primer3 is not None else "built-in nearest-neighbour model"
    info = (f"{len(positives)} markers for {group} ({len(targets)} genomes vs {len(others_set)} other genomes), "
            f"{tried} genes tried ({nb_mobile} mobile-element genes and {nb_homolog} genes with homologous copies in the other "
            f"genomes skipped), {nb_rejected} rejected (primers predicted to amplify more than {100 - min_spec:.0f}% of the "
            f"other genomes, homologous genes). Tm: {engine}. In silico PCR limited to the annotated genes: "
            "check the primers with Primer-BLAST before ordering; add a primer pair on a core gene as positive PCR control."
            + (" Search stopped after 45 s." if timed_out else ""))
    combo = _gg_combination(target_set, others_set, positives)
    combo_div = ""
    if combo:
        chosen, sens, spec = combo
        combo_div = html.Div([
            html.B("Suggested combination: "),
            html.Span(" + ".join(chosen) + f" (genome assigned to {group} when positive for all of them): "
                                           f"sensitivity {sens:.0f}%, specificity {spec:.0f}%"),
        ], style={"backgroundColor": "#F5F0FF", "border": "1px solid #E4D8FD", "borderRadius": "8px", "padding": "6px 10px"})
    status = "" if positives else html.Span("No primer pair found: try a wider product size range or lower the FST threshold.",
                                            style={"color": "#B91C1C"})
    return rows, defs, info, combo_div, store, status


def max_out_tolerance(df, r):
    """Specificity target of a marker: 100% for a strictly specific gene, else 100 - % of the others carrying the gene."""
    return 0.0 if r.Strict else float(r.Presence_in_others)


@app.callback(
    Output("download-ggroups-genes", "data"),
    Input("download_table_ggroups_genes", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def gg_download_genes(n, session):
    f = tmp_dir + "/" + str(session) + ".ggroups_genes.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="group_specific_genes.tsv")


@app.callback(
    Output("download-ggroups-primers", "data"),
    Input("download_table_ggroups_primers", "n_clicks"),
    State("current_session", "value"),
    prevent_initial_call=True
)
def gg_download_primers(n, session):
    f = tmp_dir + "/" + str(session) + ".ggroups_primers.tsv"
    if not session or not os.path.exists(f):
        raise PreventUpdate
    return dcc.send_file(f, filename="diagnostic_primers_groups.tsv")

if __name__ == "__main__":
    init_db()
    sync_projects_from_yaml()
    # debug mode only on demand (PANEXPLORER_DEBUG=1): in debug mode Dash validates every
    # property (huge tables) in the browser and Flask runs the reloader, which is very slow.
    server.run(host='0.0.0.0', debug=PANEXPLORER_DEBUG, port=8050, threaded=True)
