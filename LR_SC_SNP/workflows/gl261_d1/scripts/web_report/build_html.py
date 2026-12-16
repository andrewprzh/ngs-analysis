"""Assemble the portable GL261 D1 report from reviewed counts and figures."""
import base64
from collections import Counter, defaultdict
import csv
from datetime import datetime
import gzip
import mimetypes
from pathlib import Path
from zoneinfo import ZoneInfo

from jinja2 import Environment, FileSystemLoader, StrictUndefined, select_autoescape

from prepare_data import HIGHLIGHTS, ROOT, ZONES


HERE = Path(__file__).resolve().parent
REPORT = ROOT / "web_report"
DATA = REPORT / "data"
FIGURES = REPORT / "figures"
ZONE_NAMES = ["Tumor core", "Inner margin", "Outer margin", "Ipsilateral brain", "Contralateral brain"]
DESCRIPTIONS = {
    "Imp3 D81N": "This missense substitution encodes the published GL261 GARC-1 neoantigen. The core carries 211 alternate molecules. The allele is also detectable in both margins and at low fractions in remote brain.",
    "Kras G12C": "This codon-12 substitution matches a published GL261-luc2 stock. The core contains 21 alternate molecules, compared with two across both remote regions. Margin estimates have only one and three callable molecules.",
    "Trp53 R153P": "This substitution matches an early GL261 stock. The core has the highest VAF, but both remote regions also carry the allele at substantial fractions. It falls outside the report’s tumor-specific subset.",
    "Rsrp1 A241T": "This missense candidate has the most alternate molecules in the tumor core among the single-nucleotide missense candidates in the tumor-specific subset. Both remote regions have more than 500 callable molecules.",
    "Uqcc6": "This allele lies in the 5′ untranslated region of two basic transcripts and in an intron of a third. The core carries 150 alternate molecules out of 152 callable. The segmented-cell recount localizes it to 133 of 134 covered core cells.",
    "Uqcr10": "This allele lies in an intron of the basic Uqcr10 transcript and overlaps an opposite-strand transcript. It was detected in 148 of 156 callable core cells and one of 110 callable remote cells.",
}
LITERATURE = {
    "Johanns et al., 2016": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5215735/#T1",
    "Szatmári et al., 2006": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11159227/",
    "GL261-luc2 sequencing, 2023": "https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1297932/full",
}


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def embed(path):
    mime = mimetypes.guess_type(path)[0] or "application/octet-stream"
    if path.suffix == ".gz":
        mime = "application/gzip"
    value = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:{mime};base64,{value}"


def picture(name):
    return embed(FIGURES / name)


def result_label(row):
    if row["status"] == "Called":
        return "Called"
    if int(row["whole_alt"]):
        return "Below call threshold"
    return "No ALT observed" if int(row["whole_depth"]) else "No callable RNA"


def fraction(row, zone):
    alt, depth = (int(row[f"{zone}_{field}"]) for field in ("alt", "depth"))
    vaf = 100 * alt / depth if depth else None
    return dict(count=f"{alt:,} / {depth:,}", depth=depth, vaf=vaf,
                percent=f"{vaf:.1f}%" if vaf is not None else "—")


def display_site(row):
    gene = row["consequence_gene"] if row["consequence_gene"] != "." else row["gene_name"]
    return [gene, row["variant_id"], row["type"], row["aa_change"]] + [
        fraction(row, z)["percent"] for z in ("core", "ipsilateral", "contralateral")]


def bin_distributions():
    counts = defaultdict(Counter)
    with gzip.open(DATA / "highlighted_bins.tsv.gz", "rt") as source:
        for r in csv.DictReader(source, delimiter="\t"):
            alt, depth = int(r["alt_umis"]), int(r["depth_umis"])
            if depth <= 0:
                continue
            c = counts[r["variant_id"], r["zone"]]
            state = "zero" if alt == 0 else "all_alt" if alt == depth else "mixed"
            c[state] += 1
            c["bins"] += 1
            c["single"] += depth == 1
    return counts


def main():
    variants = []
    bins = bin_distributions()
    for row in rows(DATA / "highlighted_sites.tsv"):
        key = HIGHLIGHTS[row["variant_id"]]
        chrom, pos, ref, alt = row["variant_id"].split(":")
        variants.append(dict(id=row["variant_id"], name=key, title=key.split()[0], change=" ".join(key.split()[1:]),
            locus=f"{chrom}:{int(pos):,} {ref} → {alt}", selected=row["selected"] == "True",
            feature=row["feature"], description=DESCRIPTIONS[key],
            zones=[{"name": name, "bins": bins[row["variant_id"], zone], **fraction(row, zone)}
                   for name, zone in zip(ZONE_NAMES, ZONES)],
            q=f'{float(row["primary_qvalue"]):.2e}', image=picture(f"map-{len(variants)}.jpg")))
    source_names = {url: name for name, url in LITERATURE.items()}
    panel = rows(DATA / "gl261_molecule_evidence.tsv")
    for row in panel:
        row["label"] = result_label(row)
        row["study"] = source_names[row["source"]]
    groups = {}
    for row in panel:
        groups.setdefault((row["gene"], row["published_change"]), []).append(row)
    sites = rows(DATA / "tumor_specific_sites.tsv")
    sites.sort(key=lambda r: (-int(r["core_depth"]), r["variant_id"]))
    hist = [r for r in rows(DATA / "vaf_histograms.tsv") if float(r["left_vaf"]) == 0]
    contrasts = rows(ROOT / "regions/contrast_summary.tsv")
    with gzip.open(ROOT / "regions/regional_evidence.tsv.gz", "rt") as source:
        universe = sum(1 for _ in source) - 1
    final_spatial = ROOT / "spatial/perm9999/bin8.spatial_sites.tsv"
    spatial = None
    featured_spatial = {}
    if final_spatial.exists():
        tumor_sites = {r["variant_id"] for r in sites}
        tumor_passed = 0
        with final_spatial.open() as stream:
            total = passed = eligible = tested = 0
            for record in csv.DictReader(stream, delimiter="\t"):
                total += 1
                passed += record["pass"] == "1"
                eligible += record["status"] != "ineligible"
                tested += record["status"] in ("tested", "stopped_futility")
                if record["pass"] == "1" and record["#variant_id"] in tumor_sites:
                    tumor_passed += 1
                if record["#variant_id"] in HIGHLIGHTS:
                    featured_spatial[record["#variant_id"]] = record
            if total == universe:
                spatial = dict(passed=passed, eligible=eligible, tested=tested, tumor_passed=tumor_passed)
                if featured_spatial.keys() != HIGHLIGHTS.keys():
                    raise ValueError("Completed spatial table is missing a featured allele")
    revision_file = ROOT / "provenance/spatial_revision.txt"
    revision = revision_file.read_text().strip() if revision_file.exists() else None
    downloads = [(name, title, embed(DATA / name)) for name, title in [
        ("tumor_specific_sites.tsv", "All tumor-specific sites"),
        ("highlighted_sites.tsv", "Featured allele counts"),
        ("highlighted_bins.tsv.gz", "Featured 8 µm bins"),
        ("gl261_molecule_evidence.tsv", "GL261 panel and evidence"),
        ("vaf_histograms.tsv", "VAF histogram counts")]]
    template = Environment(loader=FileSystemLoader(HERE), undefined=StrictUndefined,
                           autoescape=select_autoescape(["html"])).get_template("report.html")
    rendered = template.render(variants=variants, sources=LITERATURE, panel_groups=groups,
        sites=[display_site(r) for r in sites], hist=hist, contrasts=contrasts, universe=universe,
        zone_names=dict(zip(ZONES, ZONE_NAMES)), downloads=downloads, picture=picture,
        n_types={t:sum(r["type"]==t for r in sites) for t in ("SNV","DEL","INS")},
        spatial=spatial, featured_spatial=featured_spatial, revision=revision,
        built=datetime.now(ZoneInfo("Europe/Helsinki")).strftime("%d %B %Y, %H:%M EET"))
    target = REPORT / "index.html"
    target.with_suffix(".tmp").write_text(rendered, encoding="utf-8")
    target.with_suffix(".tmp").replace(target)
    print(f"{target} ({target.stat().st_size:,} bytes)")

if __name__ == "__main__":
    main()
