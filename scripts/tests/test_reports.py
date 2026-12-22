"""Exercise local annotation joins and interval reports without any live query."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def cache_and_blast(d, cfg):
    (d / cfg["make_annotation_table"]["annotation_table_inputs"][0]).write_text(
        "Sequence.Name\tSequence.Description\tAnnotation.GO.ID\tAnnotation.GO.Term\tEnzyme.Code\t"
        "Enzyme.Name\tInterPro.Name\tInterPro.GO.ID\tInterPro.GO.Term\n"
        "Eucgr.A00001\tDNA-binding\tGO:1\tterm\tEC:1.2\tname\tIPR\tGO:2\texample\n")
    cache = cfg["biomart_params"]["annotation_file_rda"]
    subprocess.run(["Rscript", "--vanilla", "-e",
                    'biomart_annot=data.frame(gene_name1="Eucgr.A00001",gene_description="RNA",'
                    'go_id="GO:2",go_desc="term",kegg_enzyme_id="1.2",kegg_enzyme_desc="name");'
                    f'save(biomart_annot,file="{cache}")'], cwd=d, check=True)
    assert (d / cache).is_file()


def main():
    with tempfile.TemporaryDirectory(prefix="techs-reports-") as tmp:
        d = Path(tmp)
        for pattern in ("Snakefile", "*.R", "*.yaml"):
            for path in ROOT.glob(pattern):
                shutil.copyfile(path, d / path.name)
        cfg = yaml.safe_load((d / "config.yaml").read_text())
        pos = d / "position_of_the_sampled_sites"
        pos.mkdir()
        merged = pos / "msdartseq_methylation_sites_of_sequenced_fragments_merged.bed"
        merged.write_text("Chr01\t100\t101\ta\t0\t+\nChr01\t101\t102\ta\t0\t-\n"
                          "Chr01\t990\t991\tb\t0\t+\nChr01\t991\t992\tb\t0\t-\n")
        sampled = pos / "msdartseq_sequenced_fragments.bed"
        sampled.write_text("Chr01\t10\t54\ta\t0\t+\tChr01\t50\t54\tMspI\t0\t+\n")
        (d / cfg["reference_genome"]).write_text(">Chr01 demo\n" + "A" * 1000 + "\n")
        (d / "restriction_sites").mkdir()
        (d / "restriction_sites/msp_pst_sites_positions.bed").write_text(
            "Chr01\t10\t16\tPstI\t0\t+\nChr01\t50\t54\tMspI\t0\t+\n")
        (d / cfg["genome_annotation_file"]).write_text(
            "Chr01\ttest\tgene\t101\t111\t.\t+\t.\tName=Eucgr.A00001;ID=Eucgr.A00001.v2.0\n")
        cache_and_blast(d, cfg)
        subprocess.run(["snakemake", "--cores", "2", "--show-failed-logs", "make_annotation_table",
                        "fragments_analysis", "distribution_of_the_selected_marks", "--allowed-rules",
                        "fragments_analysis", "distribution_of_the_selected_marks", "gene_features",
                        "distance_methylated_sites_to_genes", "BioMart", "make_annotation_table"],
                       cwd=d, check=True)
        annotations = table(next((d / "annotation/biomart_blast2go").glob("*.txt")))
        by_site = {row["locus"]: row for row in annotations}
        assert len(annotations) == 2 and by_site["a"]["position_to_gene"] == "overlapping"
        assert float(by_site["b"]["distance_to_gene(kb)"]) == 0.88
        assert by_site["b"]["position_to_gene"] == "downstream"
        assert all(row["gene_description_merged"] == "RNA;DNA-binding" for row in annotations)
        sizes = table(d / "in_silico_frags/fragments_descriptive_statistics.txt")
        assert [float(row["mean"]) for row in sizes] == [39, 36, 44]
        windows = table(d / "images/sites_distribution/fragment_windows.tsv")
        assert windows == [dict(chr="Chr01", start="0", end="1000", intervals="1")]
        print("Cached annotation and interval reports passed.")


if __name__ == "__main__":
    main()
