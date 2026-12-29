"""Empirical gene profiles and full-coverage Visium HD cell map for GL261 D1."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix

from simulate_barcoded_mutations import get_attribute


def table(path, **kw):
    return pd.read_csv(path, sep="\t", **kw)


def controls(root):
    panel = table(Path(__file__).with_name("gl261_controls.tsv"))
    evidence = table(root / "snv_o/web_report/data/gl261_molecule_evidence.tsv")
    panel = panel.merge(evidence, left_on=["gene", "change", "site"],
                        right_on=["gene", "published_change", "variant_id"], validate="1:1")
    if len(panel) != 14 or panel.gene.nunique() != 14:
        raise ValueError("Expected 14 distinct GL261 controls in the D1 panel")
    return panel.set_index("gene")


def singlets(root):
    zones = table(root / "snv_o/border_revision/GL261.revised.cells.tsv.gz",
                  usecols=["cell_id", "zone"]).set_index("cell_id")
    labels = table(root / "snv_a/rctd/GL261.cell.results.tsv.gz",
                   usecols=["unit", "spot_class", "first_type"]).set_index("unit")
    cells = zones.join(labels, how="inner", validate="1:1")
    return cells[(cells.zone != "glass") & (cells.spot_class == "singlet")]


def pool_counts(prefix, cells, types):
    """Sum deduplicated long-read gene counts, matching matrix columns by cell ID."""
    ids = table(prefix + ".barcodes.tsv", header=None)[0]
    genes = table(prefix + ".features.tsv", header=None)[0]
    counts = mmread(prefix + ".matrix.mtx").tocsr()
    if counts.shape != (len(genes), len(ids)) or not ids.is_unique or not genes.is_unique:
        raise ValueError("Malformed gene matrix or duplicate identifiers")
    labels = types.get_indexer(cells.first_type.reindex(ids))
    rows = np.flatnonzero(labels >= 0)
    if len(rows) != len(cells):
        raise ValueError("Missing singlets in gene matrix")
    mapping = csr_matrix((np.ones(len(rows)), (rows, labels[rows])), shape=(len(ids), len(types)))
    return pd.DataFrame((counts @ mapping).toarray(), index=genes, columns=types)


def select_transcripts(gtf, abundance, panel):
    # Keep one transcript per gene. For controls require the annotated protein
    # substitution and use the D1 report's transcript-specific residue numbering.
    allowed = {gene: {x.split("(")[0] for x in row.matched_transcripts.split(";")}
               for gene, row in panel.iterrows()}
    rows = []
    with open(gtf) as stream:
        for line in stream:
            if "\ttranscript\t" not in line:
                continue
            attr = line.split("\t")[8]
            name = get_attribute(attr, "gene_name")
            if name == "Cemip2":
                name = "Tmem2"
            tx = get_attribute(attr, "transcript_id")
            if name in allowed:
                if tx not in allowed[name]:
                    continue
            elif abundance.get(tx, 0) <= 0:
                continue
            rows.append((get_attribute(attr, "gene_id"), name, tx, abundance.get(tx, 0)))
    txs = pd.DataFrame(rows, columns=["gene_id", "gene", "transcript", "tx_count"])
    return (txs.sort_values(["tx_count", "transcript"], ascending=[False, True])
            .drop_duplicates("gene_id").set_index("gene_id").sort_index())


def profiles(config, panel, cells, gtf):
    base = Path(config["experiment"]) / "snv_a/isoquant/GL261"
    types = pd.Index(sorted(cells.first_type.unique()))
    counts = pool_counts(str(base / "GL261.gene_grouped_file2_col3_counts"), cells, types)
    abundance = table(base / "GL261.transcript_counts.tsv", index_col=0)["count"].to_dict()
    genes = select_transcripts(gtf, abundance, panel)
    genes["n_types"] = (counts > 0).sum(axis=1).reindex(genes.index, fill_value=0)
    genes["control"] = genes.gene.isin(panel.index)
    genes = genes[(genes.n_types >= config["min_types"]) | genes.control].copy()
    if sorted(genes.gene[genes.control]) != sorted(panel.index):
        raise ValueError("Missing or duplicated control genes")
    kept = counts.reindex(genes.index, fill_value=0)
    if not (kept.sum() > 0).all():
        raise ValueError("Empty type profile after gene filtering")
    prob = kept / kept.sum()
    # Reserve the floor first, scaling only the remaining probability mass.
    floor = config["control_floor_per_million"] / 1e6
    fixed = genes.control & (prob.Tumour < floor)
    while True:
        scale = (1 - fixed.sum() * floor) / prob.Tumour[~fixed].sum()
        extra = genes.control & ~fixed & (prob.Tumour * scale < floor)
        if not extra.any():
            break
        fixed |= extra
    prob["Tumour"] = (prob.Tumour * scale).where(~fixed, floor)
    genes["floor_applied"] = fixed
    if not np.allclose(prob.sum(), 1) or (prob < 0).any().any():
        raise ValueError("Invalid control expression floor")
    return genes, prob


def composition(cells, types, overrides):
    # No margin zones or malignant cells outside the disk.
    zones = {"tumor": cells.zone == "core",
             "brain": cells.zone.isin(["contralateral", "ipsilateral"]) & (cells.first_type != "Tumour")}
    if set(overrides) - zones.keys():
        raise ValueError("Unknown mixture region")
    mixture = {}
    for region, selected in zones.items():
        w = cells.first_type[selected].value_counts()
        if region in overrides:
            w = pd.Series(overrides[region], dtype=float)
        if not w.index.isin(types).all() or not np.isfinite(w).all() or (w < 0).any() or w.sum() <= 0:
            raise ValueError(f"Invalid weights for {region}")
        mixture[region] = w.reindex(types, fill_value=0) / w.sum()
    return pd.DataFrame(mixture)


def layout(config, mixture):
    side, width, height = (config[k] for k in ("side", "cell_width", "cell_height"))
    if side % width or side % height or not 0 < config["tumor_fraction"] <= np.pi / 4:
        raise ValueError("Cells and tumor must fit in the square")
    y, x = np.indices((side // height, side // width))
    # Microns from the top left edge, y increasing downwards.
    x, y = (2 * x.ravel() + 1) * width, (2 * y.ravel() + 1) * height
    radius = 2 * side * np.sqrt(config["tumor_fraction"] / np.pi)
    inside = (x - side)**2 + (y - side)**2 <= radius**2
    region = np.where(inside, "tumor", "brain")
    p = np.random.default_rng(config["seed"]).random(len(x))
    labels = np.empty(len(x), dtype=int)
    for name in mixture:
        select = region == name
        labels[select] = np.searchsorted(mixture[name].cumsum(), p[select], side="right")
    cells = pd.DataFrame(dict(cell_id=np.arange(len(x)), x=x, y=y, region=region,
                              cell_type=mixture.index[labels]))
    if not (inside & (cells.cell_type == "Tumour")).any() or inside.all():
        raise ValueError("Need both malignant and brain cells")
    return cells


def barcodes(config):
    """Cell-major order, then row-major order inside each cell."""
    side, w, h = (config[k] for k in ("side", "cell_width", "cell_height"))
    grid = np.zeros((side, side), dtype="S40")
    with open(config["coordinates"], "rb") as stream:
        for line in stream:
            if line.startswith(b"#"):
                continue
            bc, x, y = line.split()
            x, y = int(x), int(y)
            if 0 <= x < side and 0 <= y < side:
                if len(bc) > 40 or bc.count(b"|") != 1 or grid[y, x]:
                    raise ValueError(f"Invalid barcode or duplicate bin {x},{y}")
                grid[y, x] = bc
    if (grid == b"").any() or len(np.unique(grid)) != side**2:
        raise ValueError("Missing or duplicate barcodes")
    return grid.reshape(side // h, h, side // w, w).transpose(0, 2, 1, 3).reshape(-1)


def prepare(config, prefix):
    root = Path(config["experiment"])
    gtf = Path(config["reference"]) / "gencode.vM36.basic.annotation.gtf"
    panel = controls(root)
    real = singlets(root)
    genes, prob = profiles(config, panel, real, gtf)
    mixture = composition(real, prob.columns, config["mixtures"])
    cells = layout(config, mixture)
    print(f"{len(real)} D1 singlets, {len(genes)} genes, {len(cells)} simulated cells")
    print(pd.crosstab(cells.cell_type, cells.region))
    genes.join(prob).to_csv(prefix + ".profiles.tsv", sep="\t")
    mixture.to_csv(prefix + ".mixtures.tsv", sep="\t", index_label="cell_type")
    cells.to_csv(prefix + ".cells.tsv.gz", index=False, sep="\t")
    for field in ("cell_type", "region"):
        cells[["cell_id", field]].to_csv(prefix + "." + field + ".tsv", sep="\t",
                                        index=False, header=["#cell", field])
    cells[["cell_id", "x", "y"]].to_csv(prefix + ".cell_coords.tsv", sep="\t",
                                       index=False, header=["#cell", "x", "y"])
    bc = barcodes(config)
    np.save(prefix + ".barcodes.npy", bc)
    n = config["cell_width"] * config["cell_height"]
    pd.DataFrame({"#barcode": bc.astype(str), "cell": np.arange(len(bc)) // n}).to_csv(
        prefix + ".barcode_to_cell.tsv.gz", sep="\t", index=False,
        compression={"method": "gzip", "compresslevel": 1})
    return genes, prob, cells, panel
