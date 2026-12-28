#!/usr/bin/env python3
# from https://gitlab.com/vtilloy/cgv
# Circular Genome Viewer, optimized for bacteria, using Streamlit and pyCirclize

import io
import re
import tempfile
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
import streamlit as st
from matplotlib.patches import Patch
from pycirclize import Circos
from pycirclize.parser import Genbank

ROOT = Path(__file__).parent

EXAMPLE = Path(__file__).parent / "example_data" / "Salmonella-P-stx-12.gb"

VERSION = (ROOT / "VERSION").read_text().strip()

COLORS = {"fwd": "#3b6fb6", "rev": "#c2513f", "rRNA": "#2a9d5c", "tRNA": "#e0a526",
          "amr": "#7b2cbf", "gc": "#555555", "skew+": "#2a9d8f", "skew-": "#e76f51"}

AMR_GENE = re.compile(
    r"^(bla[A-Z][A-Za-z0-9-]*|tet\(?[A-Z]\)?|aa[cd]\(|aph\(|ant\(|van[A-Z]|mec[A-C]|"
    r"erm[A-Z]|qnr[A-Z]|cat[A-B]?\d*|sul[1-4]|dfr[A-Z]\d*|mcr-\d|fos[A-Z]|arm[A-Z])(?![a-z])"
)
AMR_PRODUCT = re.compile(
    r"beta-lactamase|carbapenemase|chloramphenicol acetyltransferase|"
    r"aminoglycoside \S*(transferase)|tetracycline resistance|vancomycin resistance|"
    r"methicillin resistance|streptogramin|quinolone resistance",
    re.IGNORECASE,
)

def is_amr(feature) -> bool:
    q = feature.qualifiers
    return any(AMR_GENE.match(g) for g in q.get("gene", [])) or any(
        AMR_PRODUCT.search(p) for p in q.get("product", []))

def parse(data: bytes) -> Genbank:
    with tempfile.NamedTemporaryFile(suffix=".gbk", delete=False) as tmp:
        tmp.write(data)
    return Genbank(tmp.name)

@st.cache_data(show_spinner="Drawing the map…")
def build_figure(data: bytes, title: str, window: int, show_amr: bool, show_labels: bool):
    gbk = parse(data)
    seqid2size = gbk.get_seqid2size()
    seqid2seq = gbk.get_seqid2seq()
    total = sum(seqid2size.values())
    space = 0 if len(seqid2size) == 1 else 2
    circos = Circos(seqid2size, space=space)
    circos.text(f"{title}\n\n{total:,} bp", size=14, fontstyle="italic")

    cds = gbk.get_seqid2features("CDS")
    rrna = gbk.get_seqid2features("rRNA")
    trna = gbk.get_seqid2features("tRNA")
    amr_hits = []
    tick = max(10_000, round(total / 12, -4))

    for sector in circos.sectors:
        sid = sector.name
        outer = sector.add_track((98, 100))
        outer.axis(fc="#dddddd", ec="none")
        if sector.size >= tick:
            outer.xticks_by_interval(tick, label_size=7,
                                     label_formatter=lambda v: f"{v/1e3:.0f} kb")

        fwd = [f for f in cds[sid] if f.location.strand == 1]
        rev = [f for f in cds[sid] if f.location.strand == -1]
        sector.add_track((90, 97)).genomic_features(fwd, plotstyle="arrow", fc=COLORS["fwd"], lw=0.1)
        sector.add_track((83, 90)).genomic_features(rev, plotstyle="arrow", fc=COLORS["rev"], lw=0.1)

        rna = sector.add_track((79, 82))
        rna.genomic_features(rrna[sid], fc=COLORS["rRNA"])
        rna.genomic_features(trna[sid], fc=COLORS["tRNA"])

        if show_amr:
            hits = [f for f in cds[sid] if is_amr(f)]
            amr_hits += [(sid, f) for f in hits]
            amr_track = sector.add_track((75, 78))
            amr_track.genomic_features(hits, fc=COLORS["amr"])
            if show_labels and hits:
                labels = [(f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0],
                           int(f.location.parts[0].start + f.location.parts[0].end) // 2) for f in hits]
                names, pos = zip(*labels)
                sector.add_track((100, 100)).xticks(pos, names, label_size=6,
                                                    label_orientation="vertical")

        seq = seqid2seq[sid]
        w = min(window, max(len(seq) // 20, 100))
        step = max(w // 2, 1)

        x, gc = gbk.calc_gc_content(w, step, seq=seq)
        gc = gc - gc.mean()
        gtrack = sector.add_track((58, 72))
        lim = np.abs(gc).max() or 1
        gtrack.fill_between(x, gc, y2=0, vmin=-lim, vmax=lim, fc=COLORS["gc"], ec="none")

        x, skew = gbk.calc_gc_skew(w, step, seq=seq)
        strack = sector.add_track((42, 56))
        lim = np.abs(skew).max() or 1
        pos_skew, neg_skew = np.where(skew > 0, skew, 0), np.where(skew < 0, skew, 0)
        strack.fill_between(x, pos_skew, 0, vmin=-lim, vmax=lim, fc=COLORS["skew+"], ec="none")
        strack.fill_between(x, neg_skew, 0, vmin=-lim, vmax=lim, fc=COLORS["skew-"], ec="none")

    fig = circos.plotfig(dpi=150)
    handles = [Patch(color=COLORS[k], label=l) for k, l in [
        ("fwd", "CDS (+)"), ("rev", "CDS (−)"), ("rRNA", "rRNA"), ("tRNA", "tRNA"),
        ("gc", "GC content"), ("skew+", "GC skew +"), ("skew-", "GC skew −")]]
    if show_amr:
        handles.insert(4, Patch(color=COLORS["amr"], label="Resistance genes"))
    fig.legend(handles=handles, loc="upper left", fontsize=8, frameon=False)

    png, svg = io.BytesIO(), io.BytesIO()
    fig.savefig(png, format="png", dpi=300, bbox_inches="tight")
    fig.savefig(svg, format="svg", bbox_inches="tight")

    stats = {
        "Records": len(seqid2size), "Length (bp)": f"{total:,}",
        "GC %": f"{100 * sum(s.upper().count(c) for s in seqid2seq.values() for c in 'GC') / total:.1f}",
        "CDS": sum(map(len, cds.values())), "rRNA": sum(map(len, rrna.values())),
        "tRNA": sum(map(len, trna.values())),
    }
    amr_rows = [{"Record": sid, "Gene": f.qualifiers.get("gene", [""])[0],
                 "Product": f.qualifiers.get("product", [""])[0],
                 "Start": int(f.location.start), "End": int(f.location.end),
                 "Strand": "+" if f.location.strand == 1 else "−"} for sid, f in amr_hits]
    return fig, png.getvalue(), svg.getvalue(), stats, amr_rows

def organism_name(data: bytes, fallback: str) -> str:
    m = re.search(rb"^\s+ORGANISM\s+(.+)$", data[:20_000], re.MULTILINE)
    return m.group(1).decode(errors="ignore").strip() if m else Path(fallback).stem

def gc_plotly(data: bytes, window: int) -> go.Figure:
    gbk = parse(data)
    fig = go.Figure()
    offset = 0
    for sid, seq in gbk.get_seqid2seq().items():
        w = min(window, max(len(seq) // 20, 100))
        x, gc = gbk.calc_gc_content(w, max(w // 2, 1), seq=seq)
        _, skew = gbk.calc_gc_skew(w, max(w // 2, 1), seq=seq)
        fig.add_scatter(x=x + offset, y=gc, name=f"GC % · {sid}", line_width=1)
        fig.add_scatter(x=x + offset, y=skew, name=f"GC skew · {sid}", yaxis="y2", line_width=1)
        offset += len(seq)
    fig.update_layout(height=320, margin=dict(t=20, b=40), xaxis_title="Position (bp)",
                      yaxis=dict(title="GC %"),
                      yaxis2=dict(title="GC skew", overlaying="y", side="right"),
                      legend=dict(orientation="h", y=-0.3))
    return fig


# UI
st.set_page_config(page_title="Circular Genome Viewer", layout="wide")
st.title("Circular Genome Viewer")
st.caption("Upload a bacterial GenBank file to see genes on both strands, rRNA/tRNA, "
           "GC content and GC skew on one circular map.")

with st.sidebar:
    upload = st.file_uploader("GenBank file", type=["gb", "gbk", "gbff", "genbank"])
    if st.button("Load example (Salmonella P-stx-12 .gb)", use_container_width=True):
        st.session_state["data"] = EXAMPLE.read_bytes()
        st.session_state["name"] = EXAMPLE.name
    st.divider()
    window = st.select_slider("GC window (bp)", [1_000, 2_500, 5_000, 10_000, 20_000], 5_000)
    show_amr = st.checkbox("Highlight antibiotic resistance genes", value=True,
                           help="Keyword match on /gene and /product (bla, tet, aac, van, mec, erm…). "
                                "A quick screen, not a substitute for AMRFinderPlus or CARD.")
    show_labels = st.checkbox("Label resistance genes", value=True, disabled=not show_amr)
    st.divider()
    st.caption(f"Circular Genome Viewer · v{VERSION}")
    st.caption(f"https://gitlab.com/vtilloy/cgv")


if upload is not None:
    st.session_state["data"], st.session_state["name"] = upload.getvalue(), upload.name

data = st.session_state.get("data")
if data is None:
    st.info("Upload a GenBank file (.gbk, .gbff) in the sidebar, or click **Load example** to try it.")
    st.stop()

try:
    fig, png, svg, stats, amr_rows = build_figure(data, organism_name(data, st.session_state["name"]), window, show_amr, show_labels)
except Exception as e:  # noqa: BLE001
    st.error(f"Couldn't read **{st.session_state['name']}** as GenBank: {e}. "
             "Make sure the file includes the ORIGIN sequence section.")
    st.stop()

cols = st.columns(len(stats))
for col, (k, v) in zip(cols, stats.items()):
    col.metric(k, v)

left, right = st.columns([3, 1])
with left:
    st.pyplot(fig, use_container_width=True)
with right:
    stem = Path(st.session_state["name"]).stem
    st.download_button("Download PNG", png, f"{stem}_map.png", "image/png", use_container_width=True)
    st.download_button("Download SVG", svg, f"{stem}_map.svg", "image/svg+xml", use_container_width=True)
    st.markdown("**Rings, outside in:** CDS forward, CDS reverse, rRNA/tRNA"
                + (", resistance genes" if show_amr else "")
                + ", GC content (vs. mean), GC skew.")

st.subheader("GC content and skew along the genome")
st.plotly_chart(gc_plotly(data, window), use_container_width=True)

if show_amr:
    st.subheader("Putative resistance genes")
    if amr_rows:
        st.dataframe(amr_rows, use_container_width=True, hide_index=True)
    else:
        st.write("No annotations matched the resistance keyword screen.")