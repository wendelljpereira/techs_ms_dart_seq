"""Check unpaired, descriptive study summaries using generated tree records."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]


def measurements(work, cfg):
    with (work / cfg["phenotype_input"]).open("w", encoding="utf-8") as handle:
        rows = csv.writer(handle, lineterminator="\n")
        rows.writerow(["date_for_measurement", "Throughfall_exclusion", "Site", "Clone",
                       "Volume", "Total_height", "DBH"])
        for cl in cfg["clones_names"]:
            rows.writerow(["10/1/15", "Não", 30, cl, 2, 8, ""])
            rows.writerow(["10/1/15", "Não", 30, cl, 4, 9, 10])
            rows.writerow(["10/1/15", "Não", 42, cl, 6, 10, ""])
        rows.writerow(["10/1/15", "Sim", 30, "A1", 999, 999, 999])
        rows.writerow(["11/1/15", "Não", 30, "A1", 999, 999, 999])
        rows.writerow(["10/1/15", "Não", 30, "other", 999, 999, 999])


def main():
    with tempfile.TemporaryDirectory(prefix="techs-traits-") as tmp:
        work = Path(tmp)
        for name in ("Snakefile", "config.yaml", "environment.yaml", "phenotype.R"):
            shutil.copyfile(ROOT / name, work / name)
        cfg = yaml.safe_load((work / "config.yaml").read_text())
        measurements(work, cfg)
        subprocess.run(["snakemake", "--cores", "1", "--show-failed-logs", "phenotype"], cwd=work, check=True)
        with (work / "phenotype/growth_trait_summary.tsv").open() as handle:
            result = list(csv.DictReader(handle, delimiter="\t"))
        assert len(result) == 30
        by_id = {(r["clone"], r["trait"], r["site"]): r for r in result}
        for cl in cfg["clones_names"]:
            dry = by_id[cl, "Volume", "30"]
            assert dry["n"] == "2" and dry["mean"] == dry["median"] == "3"
            assert by_id[cl, "Volume", "42"]["n"] == "1"
            assert by_id[cl, "DBH", "30"]["missing"] == "1"
            assert by_id[cl, "DBH", "30"]["mean"] == "10"
            assert by_id[cl, "DBH", "42"]["mean"] == "NA"
            assert by_id[cl, "DBH", "42"]["n"] == "0"
        for name in cfg["phenotype_outs"]:
            assert (work / "images/phenotype" / name).stat().st_size > 1000
        print("Descriptive growth reports passed with unequal sample counts and missing traits.")


if __name__ == "__main__":
    main()
