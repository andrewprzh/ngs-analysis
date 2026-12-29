"""Small deterministic tests without D1 data or a NanoSim installation."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pytest

import gl261_molecules as molecules
import gl261_reads as reads
import gl261_reference as ref
import gl261_variants as variants
from simulate_barcoded_mutations import SNV, Transcript, Variant


def defaults():
    return json.loads(Path(__file__).with_name("gl261.json").read_text())


@pytest.mark.parametrize("fraction", [.10, .20, .30, .40])
def test_geometry(fraction):
    cfg = dict(defaults(), tumor_fraction=fraction)
    mix = pd.DataFrame({"brain": [1., 0.], "tumor": [.6, .4]}, index=["Astro", "Tumour"])
    cells = ref.layout(cfg, mix)
    assert len(cells) == 56448
    masks = variants.masks(cfg, cells)
    disk = masks["tumor_region"]
    assert abs(disk.mean() - fraction) < .001
    assert (masks["upper"] ^ masks["lower"] == disk).all()
    assert np.array_equal(masks["tumor_cells"], cells.cell_type == "Tumour")
    assert not (masks["tumor_cells"] & ~disk).any()
    assert sum(masks["upper_left"]) == sum(disk) // 4
    for name in masks:
        if name.startswith("patch_"):
            assert abs(masks[name].sum() / disk.sum() - .16) < .005
            assert not (masks[name] & ~disk).any()


def test_barcodes(tmp_path):
    path = tmp_path / "barcodes"
    lines = [f"X{x}|Y{y}\t{x}\t{y}\n" for x in range(4) for y in range(4)]
    path.write_text("".join(lines))
    cfg = dict(side=4, cell_width=2, cell_height=2, coordinates=path)
    assert ref.barcodes(cfg)[:5].tolist() == [b"X0|Y0", b"X1|Y0", b"X0|Y1", b"X1|Y1", b"X2|Y0"]
    path.write_text("".join(lines[:-1]))
    with pytest.raises(ValueError):
        ref.barcodes(cfg)


def test_control_isoform(tmp_path):
    path = tmp_path / "toy.gtf"
    path.write_text("".join(f'chr1\t.\ttranscript\t1\t12\t.\t+\t.\tgene_id "g"; '
                            f'transcript_id "{t}"; gene_name "Trp53";\n' for t in ("a", "b", "c")))
    panel = pd.DataFrame({"matched_transcripts": ["b(R153P);c(R153P)"]}, index=["Trp53"])
    genes = ref.select_transcripts(path, {"a": 300, "b": 0, "c": 2}, panel)
    assert genes.at["g", "transcript"] == "c"


def test_region_weights():
    cells = pd.DataFrame({"zone": ["core", "core", "border_out", "ipsilateral", "contralateral"],
                          "first_type": ["Tumour", "A", "A", "Tumour", "A"]})
    mixture = ref.composition(cells, pd.Index(["A", "Tumour"]), {"tumor": {"A": 30, "Tumour": 70}})
    assert mixture.at["Tumour", "tumor"] == .7
    assert mixture.at["Tumour", "brain"] == 0
    with pytest.raises(ValueError):
        ref.composition(cells, pd.Index(["A", "Tumour"]), {"tumor": {"X": 1}})


def test_expected_coverage():
    profiles = pd.DataFrame({"A": [.9, .1, 0.], "Tumour": [.5, 0., .5]})
    mixture = pd.DataFrame({"brain": [1., 0.], "tumor": [.6, .4]}, index=profiles.columns)
    valid = variants.eligibility(defaults(), None, profiles, mixture)
    assert valid["global"].tolist() == [True, True, False]
    assert valid["tumor_cells"].tolist() == [True, False, False]


def test_sampling():
    actual = molecules.copies(np.random.default_rng(42), 100000, 200000)
    assert actual.sum() == 200000
    assert abs(np.count_nonzero(actual) / len(actual) - (1 - np.exp(-2))) < .01
    assert np.array_equal(actual, molecules.copies(np.random.default_rng(42), 100000, 200000))


def test_overlapping_transcripts_and_truth(tmp_path):
    path = tmp_path / "genome.fa"
    path.write_text(">chr1\nACTGACTGACTG\n")
    pysam.faidx(str(path))
    txs = {}
    for tx, strand in (("plus", "+"), ("minus", "-")):
        t = Transcript(tx, "chr1", strand, tx, tx)
        t.exons = [(0, 4), (8, 12)]
        t.finalize()
        txs[tx] = t
    sites = []
    for i, (pos, alt, af) in enumerate([(1, "T", 1.), (9, "A", .5)]):
        v = Variant("chr1", pos, SNV, "C", alt)
        v.index, v.variant_id = i, f"v{i}"
        v.transcripts = [(tx, i) for tx in txs]
        v.shape, v.vaf = "tumor", af
        sites.append(v)
    edits = molecules.transcript_edits(sites, txs)
    assert edits["minus"][0][1:] == (6, "A")
    assert edits["minus"][1][1:] == (2, "T")
    assert reads.edit_sequence("CAGTCAGT", molecules_edits(edits["minus"]), 3) == "CATTCAAT"

    prefix = str(tmp_path / "toy")
    genes = pd.DataFrame({"transcript": list(txs)})
    profiles = pd.DataFrame({"A": [1., 0.], "Tumour": [0., 1.]})
    cells = pd.DataFrame({"cell_type": ["A", "Tumour"]})
    masks = {"tumor": np.array([False, True])}
    cfg = dict(defaults(), cell_width=2, cell_height=1, templates=2000, reads=4000)
    with pysam.FastaFile(str(path)) as fa:
        molecules.generate(cfg, prefix, genes, profiles, cells, masks, sites, txs, fa)
    np.save(prefix + ".barcodes.npy", np.array([b"aa", b"bb", b"cc", b"dd"]))
    pd.DataFrame(masks).astype(int).to_csv(prefix + ".carrier_masks.tsv.gz", sep="\t")
    molecules.sparse_truth(cfg, prefix)
    for unit in ("barcode", "cell"):
        table = ref.table(prefix + f".variant_{unit}_counts.tsv.gz")
        assert not table.duplicated(list(table.columns[:2])).any()
        assert (table.alt_templates <= table.is_carrier * table.covering_templates).all()
        assert table.groupby("#variant_id").covering_templates.sum().tolist() == [2000, 2000]
        assert table.groupby("#variant_id").alt_templates.sum().tolist() == [v.alt_templates for v in sites]
    assert .4 < sites[1].alt_templates / sites[0].alt_templates < .6


def molecules_edits(edits):
    return [(v.variant_id, pos, alt, v.shape) for v, pos, alt in edits]
