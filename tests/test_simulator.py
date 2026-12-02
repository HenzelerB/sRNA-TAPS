import gzip
import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sim", HERE / "simulate_taps_srna.py")
sim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sim)


def test_templates_are_consistent():
    templates = sim.load_templates()
    assert all(templates[bt] for bt in sim.BIOTYPE_WEIGHTS)
    for lst in templates.values():
        for t in lst:
            assert len(t["sequence"]) == t["end"] - t["start"]
            for p in t["seeded"]:
                assert t["sequence"][p] == "C"
            for i, length in t["windows"]:
                assert 0 <= i and i + length <= len(t["sequence"])


def test_genomic_position_follows_strand():
    plus = {"start": 100, "end": 120, "strand": "+"}
    minus = {"start": 100, "end": 120, "strand": "-"}
    assert sim.genomic_position(plus, 3) == 103
    assert sim.genomic_position(minus, 3) == 116


def test_same_seed_gives_identical_reads(tmp_path):
    templates = sim.load_templates()
    a = sim.simulate_sample("treat_HEK_R1", "treat", 500, tmp_path, templates, 42).read_bytes()
    (tmp_path / "treat_HEK_R1.fastq.gz").unlink()
    b = sim.simulate_sample("treat_HEK_R1", "treat", 500, tmp_path, templates, 42).read_bytes()
    assert gzip.decompress(a) == gzip.decompress(b)


def test_seeded_sites_convert_in_treat_not_in_control(tmp_path):
    templates = {bt: [] for bt in sim.BIOTYPE_WEIGHTS}
    t = {"biotype": "miRNA", "name": "x", "chrom": "1", "start": 0, "end": 10, "strand": "+",
         "sequence": "AACAAAAAAA", "seeded": [2], "windows": [(0, 10)]}
    templates["miRNA"] = [t]

    def t_fraction(sample, condition):
        f = sim.simulate_sample(sample, condition, 2000, tmp_path, templates, 1)
        reads = gzip.decompress(f.read_bytes()).decode().splitlines()[1::4]
        return sum(r[2] == "T" for r in reads) / len(reads)

    assert 0.55 < t_fraction("treat_HEK_R1", "treat") < 0.95
    assert t_fraction("no-treat_Ctrl_HEK_R1", "no_treat") < 0.06
