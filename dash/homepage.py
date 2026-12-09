"""PanExplorer v2 - page d'accueil (onglet "Home").

Expose `layout`, utilise par `render_page` dans panexplorer2.py.
Styles : assets/homepage.css (classes prefixees "hp-"), charge automatiquement par Dash.
Figure : assets/Figure1_overview_pictos.svg (Figure 1 du papier PanExplorer2).
"""
from dash import html
import dash_bootstrap_components as dbc


FIGURE_SRC = "/assets/Figure1_overview_pictos.svg"
CONTACT_EMAIL = "alexis.dereeper@ird.fr"


# ---------------------------------------------------------------- helpers
def _step(number, title, text, items):
    return html.Div(
        [
            html.Div(str(number), className="hp-step-number"),
            html.H4(title, className="hp-step-title"),
            html.P(text, className="hp-step-text"),
            html.Div([html.Span(i, className="hp-tag") for i in items], className="hp-tags"),
        ],
        className="hp-step",
    )


def _module(code, title, color, items):
    return html.Div(
        [
            html.Div(
                [html.Span(code, className="hp-module-code"), html.H4(title, className="hp-module-title")],
                className="hp-module-head",
            ),
            html.Ul([html.Li([html.B(name), html.Span(" — " + desc)]) for name, desc in items],
                    className="hp-module-list"),
        ],
        className="hp-module hp-module-" + color,
    )


def _resource(title, text, href):
    return html.A(
        [html.Div(title, className="hp-resource-title"),
         html.Div(text, className="hp-resource-text"),
         html.Div(href.replace("https://", ""), className="hp-resource-url")],
        href=href, target="_blank", className="hp-resource",
    )


# ---------------------------------------------------------------- sections
hero = html.Section(
    [
        html.Div(
            [
                html.Span("PanExplorer v2 · graph-based pangenomics", className="hp-eyebrow"),
                html.H1(["Explore pangenomes,", html.Br(), html.Span("from genes to graphs.", className="hp-accent")],
                        className="hp-title"),
                html.P(
                    "Build a pangenome from your own genomes or from public assemblies, then explore it "
                    "interactively: presence/absence matrices, pangenome graph segments, core SNPs and tandem "
                    "repeats, population structure, group comparisons and associations with traits.",
                    className="hp-lead",
                ),
                html.Div(
                    [
                        dbc.Button("Browse projects", href="/browse", className="hp-btn hp-btn-primary"),
                        dbc.Button("Import genomes", href="/submit_genomes", className="hp-btn hp-btn-ghost"),
                    ],
                    className="hp-cta",
                ),
            ],
            className="hp-hero-text",
        ),
    ],
    className="hp-hero",
)

figure = html.Section(
    [
        html.Div(
            [
                html.A(
                    html.Img(src=FIGURE_SRC, alt="PanExplorer2 overview: graph-based workflow and interactive exploration",
                             className="hp-figure-img"),
                    href=FIGURE_SRC, target="_blank", title="Open the full-size figure",
                ),
                html.Div(
                    [
                        html.Span(
                            [html.B("Overview of PanExplorer2. "),
                             "(1) A Snakemake workflow, packaged in Docker and wrapped for Galaxy, builds the pangenome "
                             "graph with PGGB and projects annotations onto it to produce marker-by-genome matrices. "
                             "(2) The Dash application explores these matrices interactively."]
                        ),
                        html.A("Open full size ↗", href=FIGURE_SRC, target="_blank", className="hp-figure-link"),
                    ],
                    className="hp-figure-caption",
                ),
            ],
            className="hp-figure-card",
        )
    ],
    className="hp-section hp-figure-section",
)

steps = html.Section(
    [
        html.H2("How it works", className="hp-h2"),
        html.P("From raw assemblies to an interactive pangenome in three steps.", className="hp-sub"),
        html.Div(
            [
                _step(1, "Import genomes",
                      "Pick public assemblies from NCBI, upload GenBank files, or provide FASTA + GFF for eukaryotes.",
                      ["NCBI accessions", "GenBank", "FASTA + GFF"]),
                _step(2, "Build the pangenome",
                      "The workflow runs on Galaxy (usegalaxy.fr) or on your own HPC with Snakemake and Docker.",
                      ["PanACoTA", "OrthoFinder", "PGGB"]),
                _step(3, "Explore and compare",
                      "Open the project in Browse projects, select genomes or groups and switch between markers.",
                      ["Genes", "Segments", "SNPs", "VNTR"]),
            ],
            className="hp-steps",
        ),
    ],
    className="hp-section",
)

modules = html.Section(
    [
        html.H2("What you can explore", className="hp-h2"),
        html.P("The same views are available for every marker: genes, graph segments, core SNPs and tandem repeats.",
               className="hp-sub"),
        html.Div(
            [
                _module("2a", "Matrix exploration", "teal", [
                    ("PAV / genotype matrix", "core, accessory and strain-specific content"),
                    ("UpSet plot", "intersections between genomes"),
                    ("Circos projection", "markers along the reference genome"),
                    ("Cluster alignment", "one click on a gene cluster"),
                    ("Linear graph view & subgraphs", "one click on a segment"),
                ]),
                _module("2b", "Clustering & population structure", "blue", [
                    ("UPGMA / NJ trees", "coloured by metadata"),
                    ("PCoA / PCA", "genome similarity at a glance"),
                    ("Structure (sNMF)", "ancestry proportions"),
                    ("Haplotype network & map", "where clusters come from"),
                ]),
                _module("2c", "Group comparisons", "navy", [
                    ("Pairwise FST", "differentiation between groups"),
                    ("π · θW · Tajima's D", "diversity within groups"),
                    ("COG / KEGG enrichment", "functions behind the differences"),
                    ("Diagnostic primers", "group-specific markers"),
                ]),
                _module("2b′", "Association with traits", "purple", [
                    ("Pan-GWAS (Scoary2)", "on genes, segments or SNPs"),
                    ("ANI & macro-synteny", "genome-level overview"),
                    ("Defense systems", "per-genome repertoire"),
                ]),
            ],
            className="hp-modules",
        ),
    ],
    className="hp-section",
)

resources = html.Section(
    [
        html.H2("Run it your way", className="hp-h2"),
        html.Div(
            [
                _resource("Galaxy", "Submit from this site: jobs run on Galaxy France.", "https://usegalaxy.fr"),
                _resource("Snakemake workflow", "Source code of the pangenome workflow.",
                          "https://github.com/SouthGreenPlatform/PanExplorer_workflow"),
                _resource("Docker image", "All dependencies in one container, for your HPC.",
                          "https://hub.docker.com/r/dereeper/panexplorer_workflow"),
            ],
            className="hp-resources",
        ),
    ],
    className="hp-section",
)

cite = html.Section(
    html.Div(
        [
            html.Div(
                [
                    html.Div("How to cite", className="hp-cite-badge"),
                    html.P(
                        [
                            "Dereeper A, Summo M, Meyer DF (2022). ",
                            html.B("PanExplorer: a web-based tool for exploratory analysis and visualization of "
                                   "bacterial pan-genomes."),
                            " Bioinformatics 38(18):4412–4414. ",
                            html.A("doi:10.1093/bioinformatics/btac504",
                                   href="https://doi.org/10.1093/bioinformatics/btac504", target="_blank"),
                        ],
                        className="hp-cite-text",
                    ),
                ],
                className="hp-cite",
            ),
            html.Div(
                [
                    html.Div("Contact", className="hp-cite-badge hp-cite-badge-teal"),
                    html.P(["Questions, comments or problems about the site or the data: ",
                            html.A(CONTACT_EMAIL, href="mailto:" + CONTACT_EMAIL)],
                           className="hp-cite-text"),
                ],
                className="hp-cite",
            ),
        ],
        className="hp-cite-row",
    ),
    className="hp-section",
)

footer = html.Footer(
    html.Div(
        [html.Img(src="/assets/" + logo, className="hp-footer-logo")
         for logo in ("phim_logo.png", "ird_logo.png", "cirad_logo.png")],
        className="hp-footer-logos",
    ),
    className="hp-footer",
)


layout = html.Div([hero, figure, steps, modules, resources, cite, footer], className="hp-page")
