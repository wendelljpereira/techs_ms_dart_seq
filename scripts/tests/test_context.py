"""Check the optional genomic-context and transposable-element reports."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
PLUS = "methylated_sites/msdart_methylatied_sites_only_plus.bed"
MERGED = "position_of_the_sampled_sites/msdartseq_methylation_sites_of_sequenced_fragments_merged.bed"


def write(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def generate(work):
    for pattern in ("*.R", "Snakefile", "*.yaml"):
        for path in ROOT.glob(pattern):
            shutil.copyfile(path, work / path.name)
    ids = ["tag1|tag11", *[f"tag{i}" for i in range(2, 11)]]
    sampled = [["Chr01", i * 20 + j, i * 20 + j + 1, tag, 0, strand]
               for i, tag in enumerate(ids, 1) for j, strand in ((1, "+"), (2, "-"))]
    write(work / MERGED, sampled)
    write(work / PLUS, sampled[:14:2])
    keys = [f"{cl}_{t}" for cl in ("Q8", "B2", "D4", "E5", "A1") for t in ("wood", "leaf")]
    results = work / "DEseq2_results"
    for g in ("2", "3"):
        # Store the columns in opposite orders. Only MG calls the seventh site.
        calls = [keys] + [[name] * len(keys) for name in ids[:7 if g == "2" else 6]]
        eligible = [keys[::-1]] + [[name] * len(keys) for name in ids[:-1]]
        write(results / f"deseq_group_{g}_consensus_methylated_sites_intersect.tst", calls)
        write(results / f"deseq_group_{g}_eligible_sites_intersect.tst", eligible)
    genes = []
    for i in (1, 2, 3, 4, 5, 8, 11):
        for j in range(2 if i in (1, 4) else 1):
            # Two isoforms of one gene at site 1, two genes at site 4.
            locus = f"Eucgr.A{i + (j * 100 if i == 4 else 0):05d}"
            if i != 1 or not j:
                genes.append(["Chr01", "test", "gene", i * 20, i * 20 + 8,
                              ".", "+", ".", f"Name={locus};ID={locus}.v2.0"])
            if i in (1, 3, 4):
                genes.append(["Chr01", "test", "exon", i * 20, i * 20 + 6,
                              ".", "+", ".", f"Parent={locus};ID={locus}.{j + 1}.v2.0.exon.1"])
    genes.append(["Chr01", "test", "mRNA", 120, 128, ".", "+", ".", "ID=contains_gene"])
    write(work / "Egrandis_297_v2.0.gene_exons.gff3", genes)
    # Site 3 is exonic. Include two distinct TE loci with the same name, a
    # noncalled eligible site (8) and an ineligible site (10).
    write(work / "Egrandis_297_v2.0_transposons.bed",
          [["Chr01", i * 20, i * 20 + 6, name, 0, "+"]
           for i, name in ((3, "RIX"), (5, "RLX"), (6, "RLX"), (8, "DHX"), (10, "DTX,DMX"))])


def run(work):
    subprocess.run(["snakemake", "--cores", "2", "--show-failed-logs", "genomic_context",
                    "transposons_plots", "--allowed-rules", "gene_features", "genomic_intersections",
                    "genomic_context", "transposons_plots", "site_transposon_overlaps"],
                   cwd=work, check=True)


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    with tempfile.TemporaryDirectory(prefix="techs-context-") as tmp:
        work = Path(tmp)
        generate(work)
        run(work)
        overall = read(work / "Mehylated_sites_distribution_graph_table.tst")
        assert [int(r["count"]) for r in overall if r["ring"] == "y"] == [1] * 7
        for g, expected in (("2", 7), ("3", 6)):
            sample = read(work / f"group_{g}_B2_leaf_Mehylated_sites_distribution_graph_table.tst")
            assert sum(int(r["count"]) for r in sample if r["ring"] == "x") == expected
        context = work / "genomic_context_files"
        tables = list(context.glob("group*TEs_superexact_table.tst"))
        assert len(tables) == 4
        for path in tables:
            rows = read(path)
            assert len(rows) == 31
            assert all(int(r["Population"]) == 3 and int(r["Observed.Overlap"]) == 2 for r in rows)
            assert all(int(r["Shared.CpGs"]) == 9 for r in rows)
        classes = read(context / "transposons_classification_table.tst")
        assert sum(int(row["count"]) for row in classes if row["sample"] == "Genome") == 5
        assert sum(int(row["count"]) for row in classes if row["sample"] == "MG_A1_leaf") == 2
        # A run with no annotations or calls is valid.
        (work / PLUS).write_text("")
        for path in (work / "DEseq2_results").glob("*_consensus*"):
            path.write_text(path.read_text().splitlines()[0] + "\n")
        (work / "Egrandis_297_v2.0_transposons.bed").write_text("")
        run(work)
        assert all(int(r["count"]) == 0 for r in read(work / "Mehylated_sites_distribution_graph_table.tst"))
        assert all(r["Population"] == "0" for path in tables for r in read(path))
        print("Genomic context and TE checks passed.")


if __name__ == "__main__":
    main()
