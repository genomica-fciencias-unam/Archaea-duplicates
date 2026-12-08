#!/usr/bin/env python3
"""
================================================================================
21_generate_workflow_figure.py — Diagrama vectorial del flujo metodológico
================================================================================
Clase / Documentación visual reproducible del pipeline:
  En lugar de dibujar diagramas a mano en PowerPoint (que se desactualizan cada
  vez que ajustamos un filtro o un tamaño de muestra), aquí generamos el
  diagrama metodológico completo de forma 100% programática como SVG vectorial
  puro en Python, y lo convertimos automáticamente a PNG (300 DPI) y PDF
  vectorial con Inkscape si está disponible en el sistema.

  El diagrama muestra con claridad la regla arquitectónica fundamental de todo
  el proyecto:
    - **Etapa 1**: curación de 1,829 ensamblajes RefSeq, predicción Prodigal +
      `header_fasta.pl`, mapeo GTDB v232, dereplicación a 978 especies Option 3
      y sensibilidad TreeCluster.
    - **Ruta A (izquierda)**: auto-agrupamiento individual por genoma (MMseqs2
      40%/70%/90% y barrido 30%–95%) -> cero fuga de ortología intergenómica ->
      modelos PGLS, NB-GLMM, PI y cromosoma vs. plásmido.
    - **Ruta B (centro)**: agrupamiento global al 40% usado EXCLUSIVAMENTE para
      anotación funcional (eggNOG-mapper), ablación curada de MGE y las capas
      de parálogos vs. xenólogos + dS + pangenomas.
    - **Ruta C (derecha)**: búsqueda sin tope (`--max-target-seqs 0`) de las
      2,086 familias de transposasas contra eggNOG v5, PCoA/PERMANOVA/betadisper,
      árboles ML inter-dominio y pares intragenómicos.

Archivos de entrada (Inputs):
  - Ninguno (todos los parámetros y coordenadas del diagrama son autocontenidos).

Archivos de salida (Outputs en `[output_dir]`, por defecto `docs/`):
  - `Workflow_Methodological.svg` (vectorial editable, 1440 x 926 px).
  - `Workflow_Methodological.png` (300 DPI, si Inkscape está instalado).
  - `Workflow_Methodological.pdf` (vectorial listo para imprenta, si Inkscape está).

Uso:
  python3 scripts/21_generate_workflow_figure.py [output_dir]
================================================================================
"""

import shutil
import subprocess
import sys
from pathlib import Path
from xml.sax.saxutils import escape

OUT_DIR = Path(sys.argv[1]) if len(sys.argv) >= 2 else Path(__file__).resolve().parent.parent / "docs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

W, H = 1440, 926


# ------------------------------------------------------------------------------
# Primeras funciones gráficas SVG: tarjetas con sombra suave (`box`), flechas
# rectas (`arrow`) y conectores poligonales (`poly_arrow`) para las 3 rutas.
# ------------------------------------------------------------------------------
def box(x, y, w, h, fill, stroke, header=None, header_fill=None, lines=None, rx=10,
        stroke_w=2.0, header_h=30, font_size=12.5, line_h=17.5):
    parts = []
    # Drop shadow
    parts.append(
        f'<rect x="{x+2}" y="{y+3}" width="{w}" height="{h}" rx="{rx}" ry="{rx}" '
        f'fill="#000000" fill-opacity="0.06"/>'
    )
    # Main card
    parts.append(
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" ry="{rx}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{stroke_w}"/>'
    )
    content_y = y + 20
    if header:
        hf = header_fill or stroke
        # Clip top rounded corners using path
        parts.append(
            f'<path d="M {x+rx},{y} H {x+w-rx} Q {x+w},{y} {x+w},{y+rx} '
            f'V {y+header_h} H {x} V {y+rx} Q {x},{y} {x+rx},{y} Z" fill="{hf}"/>'
        )
        parts.append(
            f'<text x="{x+12}" y="{y+header_h-9}" fill="#FFFFFF" '
            f'font-size="13.5" font-weight="700">{escape(header)}</text>'
        )
        content_y = y + header_h + 20

    if lines:
        cy = content_y
        for item in lines:
            if isinstance(item, tuple):
                lead, rest = item
                parts.append(
                    f'<text x="{x+12}" y="{cy}" fill="#1A202C" font-size="{font_size}">'
                    f'<tspan font-weight="700">{escape(lead)}</tspan>{escape(rest)}</text>'
                )
            else:
                parts.append(
                    f'<text x="{x+12}" y="{cy}" fill="#1A202C" font-size="{font_size}">'
                    f'{escape(item)}</text>'
                )
            cy += line_h
    return "\n".join(parts)


def arrow(x1, y1, x2, y2, color="#334155", width=2.2, dashed=False, marker="arrow-dark"):
    dash = ' stroke-dasharray="6,4"' if dashed else ""
    return (
        f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" '
        f'stroke-width="{width}"{dash} marker-end="url(#{marker})"/>'
    )


def poly_arrow(points, color="#334155", width=2.2, dashed=False, marker="arrow-dark"):
    pts = " ".join(f"{px},{py}" for px, py in points)
    dash = ' stroke-dasharray="6,4"' if dashed else ""
    return (
        f'<polyline points="{pts}" fill="none" stroke="{color}" '
        f'stroke-width="{width}" stroke-linejoin="round"{dash} marker-end="url(#{marker})"/>'
    )


# ------------------------------------------------------------------------------
# Ensamblaje completo del lienzo SVG (Etapa 1 + Rutas A, B y C + franja de
# salvaguarda anti-inflación) y exportación a SVG / PNG / PDF vía Inkscape.
# ------------------------------------------------------------------------------
def build_svg():
    elems = []

    # Background
    elems.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>')

    # Main Title Banner
    elems.append(
        f'<text x="32" y="36" fill="#0F172A" font-size="20" font-weight="700">'
        f'Methodological Workflow: Dereplication, Strictly Separated Clustering Tracks, and Evolutionary Analyses</text>'
    )
    elems.append(
        f'<text x="32" y="57" fill="#475569" font-size="13">'
        f'Distinguishing intragenomic homologs (Track A) from cross-genome functional/xenology mapping (Track B) and uncapped mobile-element profiling (Track C)</text>'
    )

    # =========================================================================
    # STAGE 1: DATASET CURATION & GTDB v232 DEREPLICATION (y = 74..228)
    # =========================================================================
    elems.append(
        '<rect x="24" y="72" width="1392" height="162" rx="12" ry="12" '
        'fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1.5"/>'
    )
    elems.append(
        '<text x="38" y="93" fill="#1E293B" font-size="13" font-weight="700">'
        'STAGE 1 — GENOME CURATION, ASSEMBLY-LEVEL AUDIT &amp; PHYLOGENETIC DEREPLICATION (GTDB v232)</text>'
    )

    elems.append(box(
        38, 104, 385, 118, fill="#FFFFFF", stroke="#334155", header_fill="#334155",
        header="1. Initial RefSeq Retrieval & ORF Calling",
        lines=[
            ("1,829 RefSeq archaeal assemblies", " (all levels)"),
            ("Prodigal v2.6.3", " protein prediction (incl. plasmids)"),
            ("header_fasta.pl:", " unique genome + ORF IDs"),
            ("Audit:", " 582 Complete, 19 Chr, 430 Scaf, 781 Contig"),
        ],
        font_size=12.0, line_h=17.0
    ))

    elems.append(box(
        462, 104, 415, 118, fill="#FFFFFF", stroke="#334155", header_fill="#334155",
        header="2. GTDB v232 Mapping & Quality Filter",
        lines=[
            ("1,812 / 1,829 matched", " across 1,048 GTDB species"),
            ("Species dereplication:", " 1 representative / species"),
            ("Priority:", " Complete > Chromosome > Scaffold > Contig"),
            ("Draft filter:", " CheckM2 comp. ≥ 90% & cont. ≤ 5%"),
        ],
        font_size=12.0, line_h=17.0
    ))

    elems.append(box(
        916, 104, 486, 118, fill="#EEF6FF", stroke="#1D4ED8", header_fill="#1E3A8A",
        header="3. Primary Dataset (Option 3) & Sensitivity Regimes",
        lines=[
            ("Primary (Option 3): n = 978 species", " (460 closed + 518 HQ)"),
            ("Taxonomic coverage:", " 12/12 phyla, 23/24 classes (ar53 tree)"),
            ("Sensitivity sets:", " Closed-only (460), GTDB all (1,048),"),
            ("  TreeCluster", " (t = 0.05–0.30; 554 → 146 clades; Fig. S1)"),
        ],
        font_size=12.0, line_h=17.0
    ))

    elems.append(arrow(423, 163, 459, 163, color="#334155", marker="arrow-dark"))
    elems.append(arrow(877, 163, 913, 163, color="#1D4ED8", marker="arrow-navy"))

    # Branching connector bar from Stage 1 to Tracks A, B, C
    elems.append('<line x1="1159" y1="222" x2="1159" y2="246" stroke="#1E3A8A" stroke-width="2.2"/>')
    elems.append('<line x1="252" y1="246" x2="1188" y2="246" stroke="#1E3A8A" stroke-width="2.2"/>')
    elems.append(arrow(252, 246, 252, 270, color="#0072B2", marker="arrow-blue"))
    elems.append(arrow(720, 246, 720, 270, color="#009E73", marker="arrow-teal"))
    elems.append(arrow(1188, 246, 1188, 270, color="#D55E00", marker="arrow-orange"))

    # =========================================================================
    # TRACK A (LEFT): PER-GENOME INDIVIDUAL CLUSTERING (x = 24..480)
    # =========================================================================
    elems.append(
        '<rect x="24" y="274" width="456" height="568" rx="12" ry="12" '
        'fill="#F0F7FC" stroke="#0072B2" stroke-width="2.0"/>'
    )
    elems.append(
        '<text x="38" y="297" fill="#005587" font-size="13.5" font-weight="700">'
        'TRACK A — INTRAGENOMIC HOMOLOGS (PER-GENOME)</text>'
    )

    elems.append(box(
        38, 309, 428, 134, fill="#FFFFFF", stroke="#0072B2", header_fill="#0072B2",
        header="A1. Per-Genome MMseqs2 Self-Clustering",
        lines=[
            ("Input:", " each single proteome clustered independently"),
            ("Tool:", " MMseqs2 v15-6f452 (easy-cluster)"),
            ("Params:", " -c 0.7 --cov-mode 0 (bidirectional 70% cov.)"),
            ("Core tiers:", " 40%, 70%, and 90% amino-acid identity"),
            ("Sensitivity:", " 8 cutoffs (30%-95%, n = 241 balanced spp.)"),
        ],
        font_size=12.0, line_h=17.2
    ))

    elems.append(box(
        38, 468, 428, 136, fill="#FFFFFF", stroke="#0072B2", header_fill="#0072B2",
        header="A2. Explicit Intragenomic Duplication Metrics",
        lines=[
            ("Zero orthology leakage:", " clusters contain 1 genome only"),
            ("Excess copies (primary):", " Σ(N_i − 1) for N_i ≥ 2"),
            ("  Medians (Opt. 3):", " 8.92% (40%), 1.58% (70%), 0.45% (90%)"),
            ("Multicopy fraction:", " Σ(N_i) for N_i ≥ 2 (Table 1, S2)"),
            ("Persistence Index:", " PI = 100 × N_90% / N_40% (1,000 boot.)"),
        ],
        font_size=12.0, line_h=17.2
    ))

    elems.append(box(
        38, 629, 428, 198, fill="#FFFFFF", stroke="#0072B2", header_fill="#0072B2",
        header="A3. Phylogenetically Informed Models (Figs. 1–2, S1)",
        lines=[
            ("Multimodality (Fig. 1a):", " Hartigans' dip + mclust GMM"),
            ("  Dereplicated n = 978:", " dip P = 0.391 (Halobacteria vs Rest)"),
            ("PGLS scaling (Fig. 1b, S1):", " Pagel's λ on ar53 tree"),
            ("  40%: β = 2.36, R² = 0.766;", " 90%: R² = 0.192 (P < 1e-46)"),
            ("Outliers (Fig. 1b, 2a):", " NB-GLMM + (1|class), BH-FDR < 0.05"),
            ("  500-sim null FPR < 0.08 →", " 5 (40%), 2 (70%), 5 (90%)"),
            ("Replicons (Fig. 2c):", " paired Chr vs. Plasmid (n = 182 closed)"),
            ("  Plasmids enriched:", " 1.8× (40%), 3.7× (90%), 3.1× (Tnp)"),
        ],
        font_size=11.9, line_h=17.2
    ))

    elems.append(arrow(252, 443, 252, 465, color="#0072B2", marker="arrow-blue"))
    elems.append(arrow(252, 604, 252, 626, color="#0072B2", marker="arrow-blue"))

    # =========================================================================
    # TRACK B (CENTER): GLOBAL CLUSTERING, ENRICHMENT & XENOLOGS (x = 492..948)
    # =========================================================================
    elems.append(
        '<rect x="492" y="274" width="456" height="568" rx="12" ry="12" '
        'fill="#EFFAF5" stroke="#009E73" stroke-width="2.0"/>'
    )
    elems.append(
        '<text x="506" y="297" fill="#006D4F" font-size="13.5" font-weight="700">'
        'TRACK B — FUNCTION, MGE ABLATION &amp; XENOLOGY</text>'
    )

    elems.append(box(
        506, 309, 428, 114, fill="#FFFFFF", stroke="#009E73", header_fill="#009E73",
        header="B1. Global All-Proteome Clustering (Cross-Genome)",
        lines=[
            ("Purpose:", " cross-genome family grouping & annotation ONLY"),
            ("  (Never used", " to calculate intragenomic duplication counts)"),
            ("Params:", " MMseqs2 40% id, -c 0.7 --cov-mode 0 across 978 spp."),
            ("Output:", " 119,992 annotated reps covering 2.77M proteins"),
        ],
        font_size=12.0, line_h=17.2
    ))

    elems.append(box(
        506, 446, 428, 166, fill="#FFFFFF", stroke="#009E73", header_fill="#009E73",
        header="B2. Formal Enrichment & MGE Ablation (Fig. 3)",
        lines=[
            ("eggNOG-mapper v2.1.3:", " full background (default seed cutoffs)"),
            ("Overrepresentation:", " Fisher's exact + BH-FDR vs. single-copy"),
            ("Curated Pfam-MGE lexicon:", " Tnp/Int/Rec/Phage Pfams only"),
            ("  (Removes HTH & plasmid regex false positives;", " COG K clean)"),
            ("Consolidated Pfams:", " redundant Tnp/IS merged (Fig. 3b)"),
            ("Full MGE ablation (57,037 prots):", " 3/5 (40%) & 1/5 (90%)"),
            ("  FDR outliers lose status;", " global PGLS scaling intact (Fig. 3c)"),
        ],
        font_size=11.9, line_h=17.0
    ))

    elems.append(box(
        506, 635, 428, 192, fill="#FFFFFF", stroke="#009E73", header_fill="#009E73",
        header="B3. Paralogs vs. Xenologs & Divergence (Fig. 4)",
        lines=[
            ("Layer 1 (DIAMOND HGT):", " clade-exclusion Alien Index vs. eggNOG"),
            ("  75,246 prots (197 spp.):", " 16.6% (SC) → 26.1% (90% non-Tnp)"),
            ("Layer 2 (Composition/Context):", " 2.92M non-Tnp proteins"),
            ("  90% vs. SC:", " |ΔGC| +81%, ≤5 ORFs of Tnp 3.0× (10.3%)"),
            ("Layer 3 (ML Trees & dS):", " 300 IQ-TREE 3 trees (2,775 pairs)"),
            ("  dS (1,556 pairs, 60 closed):", " 90% med=0.050 vs 70–89% 0.789"),
            ("Layer 4 (Pangenomes):", " top 10 species (304 genomes)"),
            ("  40-69% = Core;", " 90% non-Tnp = Accessory (OR 2.2–15.1×)"),
        ],
        font_size=11.8, line_h=17.0
    ))

    elems.append(arrow(720, 423, 720, 443, color="#009E73", marker="arrow-teal"))
    elems.append(arrow(720, 612, 720, 632, color="#009E73", marker="arrow-teal"))

    # Subtle dashed cross-link showing Track A tiers feed into Track B enrichment & xenology
    elems.append(poly_arrow([(466, 528), (486, 528), (486, 528), (503, 528)],
                            color="#475569", width=1.8, dashed=True, marker="arrow-slate"))

    # =========================================================================
    # TRACK C (RIGHT): UNCAPPED TRANSPOSASES & HGT TREES (x = 960..1416)
    # =========================================================================
    elems.append(
        '<rect x="960" y="274" width="456" height="568" rx="12" ry="12" '
        'fill="#FEF5EE" stroke="#D55E00" stroke-width="2.0"/>'
    )
    elems.append(
        '<text x="974" y="297" fill="#9A3E00" font-size="13.5" font-weight="700">'
        'TRACK C — TRANSPOSASES &amp; INTER-DOMAIN HGT</text>'
    )

    elems.append(box(
        974, 309, 428, 114, fill="#FFFFFF", stroke="#D55E00", header_fill="#D55E00",
        header="C1. Curated Transposase Reference Catalogue",
        lines=[
            ("Source:", " 10,657 seed proteins (TnCentral + ISfinder)"),
            ("Clustering:", " MMseqs2 40% id → 2,086 Tnp reference families"),
            ("Accounting:", " 1,617 Bac-only, 184 Arc-only, 95 Shared,"),
            ("  190 no-hit", " above strict bidirectional cutoff (= 2,086)"),
        ],
        font_size=12.0, line_h=17.2
    ))

    elems.append(box(
        974, 446, 428, 152, fill="#FFFFFF", stroke="#D55E00", header_fill="#D55E00",
        header="C2. Uncapped Cross-Domain DIAMOND Search",
        lines=[
            ("Uncapped search:", " --max-target-seqs 0 (no 500-hit cap)"),
            ("Strict filter:", " --id 40 --query-cover 70 --subject-cover 70"),
            ("Unique mapping:", " 1 best-hit per protein (no WP_ ambiguity)"),
            ("Panel:", " 978 Archaea (805 w/ Tnp) vs. 4,445 eggNOG v5"),
            ("  Bacteria (3,949 w/ Tnp;", " 79,724 bacterial Tnp proteins)"),
            ("Table 4:", " domain-normalized prevalence + Fisher BH-FDR"),
        ],
        font_size=11.9, line_h=17.0
    ))

    elems.append(box(
        974, 621, 428, 206, fill="#FFFFFF", stroke="#D55E00", header_fill="#D55E00",
        header="C3. Ordination, ML HGT Trees & Pairwise ID (Fig. 5)",
        lines=[
            ("Community structure (Fig. 5a):", " Bray-Curtis PCoA +"),
            ("  PERMANOVA & betadisper()", " (Domain R²=0.0185 vs Phyla 0.103)"),
            ("Inter-domain HGT test (Fig. 5b):", " Top 12 shared Tnp families"),
            ("  Max Arc-vs-Bac identity +", " IQ-TREE 3 (LG+G, 1,000 UFBoot)"),
            ("  Result:", " 8/12 families HGT-supported (UFBoot ≥ 80%),"),
            ("  e.g. tnp_6437 (80.9%), tnp_8744 (74.6%);", " 4/12 ancient"),
            ("True intra-genomic pairwise ID (Fig. 5c–d, Table 3):", ""),
            ("  Closed N. gelatinilyticum (chr+2 pls) & T. bergensis", ""),
        ],
        font_size=11.8, line_h=17.1
    ))

    elems.append(arrow(1188, 423, 1188, 443, color="#D55E00", marker="arrow-orange"))
    elems.append(arrow(1188, 598, 1188, 618, color="#D55E00", marker="arrow-orange"))

    # Dashed link showing Tnp coordinates feed Layer 2 proximity in Track B
    elems.append(poly_arrow([(974, 528), (954, 528), (954, 710), (937, 710)],
                            color="#475569", width=1.8, dashed=True, marker="arrow-slate"))

    # =========================================================================
    # BOTTOM SUMMARY STRIP (y = 854..910, 2 clean lines)
    # =========================================================================
    elems.append(
        '<rect x="24" y="854" width="1392" height="56" rx="8" ry="8" '
        'fill="#F1F5F9" stroke="#CBD5E1" stroke-width="1.2"/>'
    )
    elems.append(
        '<text x="40" y="877" fill="#1E293B" font-size="12.2">'
        '<tspan font-weight="700">Reproducibility &amp; Anti-Inflation Safeguard:</tspan>'
        '&#160;Strain redundancy is eliminated in Stage 1 (GTDB v232 species dereplication + TreeCluster sensitivity across t = 0.05–0.30). '
        'Intergenomic orthology is strictly</text>'
    )
    elems.append(
        '<text x="40" y="896" fill="#1E293B" font-size="12.2">'
        'isolated from intragenomic counts: Track A relies solely on per-genome self-clustering, Track B uses global clusters exclusively for annotation/xenology, '
        'and dashed arrows denote cross-track feature links.</text>'
    )

    svg = f'''<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}"
     style="font-family: 'DejaVu Sans', 'Liberation Sans', Arial, Helvetica, sans-serif;">
  <defs>
    <marker id="arrow-dark" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#334155"/>
    </marker>
    <marker id="arrow-navy" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#1D4ED8"/>
    </marker>
    <marker id="arrow-blue" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#0072B2"/>
    </marker>
    <marker id="arrow-teal" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#009E73"/>
    </marker>
    <marker id="arrow-orange" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#D55E00"/>
    </marker>
    <marker id="arrow-slate" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
      <path d="M 0 1 L 10 5 L 0 9 z" fill="#475569"/>
    </marker>
  </defs>
  {"".join(elems)}
</svg>
'''
    return svg


def main():
    svg_path = OUT_DIR / "Workflow_Methodological.svg"
    png_path = OUT_DIR / "Workflow_Methodological.png"
    pdf_path = OUT_DIR / "Workflow_Methodological.pdf"

    svg_path.write_text(build_svg(), encoding="utf-8")
    print(f"Saved SVG: {svg_path}")

    inkscape = shutil.which("inkscape")
    if inkscape:
        ver = subprocess.run([inkscape, "--version"], capture_output=True, text=True).stdout
        if "Inkscape 0." in ver:
            subprocess.run([inkscape, "-z", "-e", str(png_path), "-d", "300", str(svg_path)], check=True)
            subprocess.run([inkscape, "-z", "-A", str(pdf_path), str(svg_path)], check=True)
        else:
            subprocess.run([inkscape, str(svg_path), "--export-type=png", "--export-dpi=300",
                            f"--export-filename={png_path}"], check=True)
            subprocess.run([inkscape, str(svg_path), "--export-type=pdf",
                            f"--export-filename={pdf_path}"], check=True)
        print(f"Saved PNG (300 DPI): {png_path}")
        print(f"Saved PDF (vector):  {pdf_path}")
    else:
        print("Inkscape not found; SVG written only.")


if __name__ == "__main__":
    main()
