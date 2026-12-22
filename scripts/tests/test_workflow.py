"""Run the TECHS design end to end on generated libraries, with no study data."""

from collections import defaultdict
import argparse
import csv
import gzip
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]
FINAL = "methylated_sites/msdart_methylatied_sites_only_plus.bed"
COUNTS = "counts/ms_dartseq_counts_final.csv"
SENTINELS = ["mapping/stale.sam", "mapping/old_mm0.single_map.bam", "multiple_bed/17",
             "multiple_bed/good_clusters/old", "other_qc.fq", "tempfile", "tmp.bam", "rename.sh"]


def study_labels(cfg):
    """Two biological replicates per combination, plus the 26 configured technical pairs."""
    technical = cfg["techinical_replicates"]["samples"]
    labels = []
    for g in ("2", "3"):
        for cl in cfg["clones_names"]:
            for tissue in cfg["tissues"]:
                reps = sorted({s.split("_")[1] for s in technical
                               if s.startswith(g + "_") and s.endswith(f"_{cl}_{tissue}_ms")})
                for i in range(len(reps), 2):
                    reps.append(f"r{i}")
                for rep in reps:
                    for enzyme in ("ms", "hp"):
                        key = f"{g}_{rep}_{cl}_{tissue}_{enzyme}"
                        labels.append(key)
                        if key in technical:
                            # Exercise both repeated and suffixed technical labels.
                            labels.append(key if enzyme == "ms" else key + "_tech2")
    return labels


def generate(work):
    for pattern in ("*.R", "*.py", "Snakefile", "environment.yaml"):
        for path in ROOT.glob(pattern):
            shutil.copyfile(path, work / path.name)
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    labels = study_labels(config)
    assert len(labels) == len(config["fastq"]) == 106
    samples = ["001", "1", *[f"sample_{i}" for i in range(2, len(labels))]]
    config.update(fastq=samples, reference_genome="different.fa",
                  barcodes_files=["lane1.txt", "lane2.txt"], adapters_file="adapters.fa",
                  find_methylation_site_position_inputs_p2=["enzymes.fa"])
    config["mapping"]["threads"] = 1
    with (work / config["names_correspondence"]).open("w") as out:
        for name, label in reversed(list(zip(samples, labels))):
            out.write(f"mapping/{name}_combined.bam,{label}\n")
    (work / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    for lane, name in enumerate(config["barcodes_files"]):
        (work / name).write_text("\n".join(f"{s} ACGT 4" for s in samples[lane::2]))
    (work / "adapters.fa").write_text(">adapter\n" + "A" * 36 + "\n")
    (work / "enzymes.fa").write_text(">MspI\nCCGG\n>PstI\nCTGCAG\n")
    for stale in SENTINELS:
        (work / stale).parent.mkdir(exist_ok=True, parents=True)
        (work / stale).write_text("unrelated\n")

    rng = random.Random(1407)
    expected, reads = {}, {name: [] for name in samples}
    sequence = ""
    complement = str.maketrans("ACGT", "TGCA")
    for i in range(240):
        n_tags = 5 if i in (2, 3) else 2 if i in (4, 5) else 1
        # Test both strands with and without a reference PstI anchor.
        anchor = "GACTTA" if i in (4, 5) else "CTGCAG"
        while True:
            forward = anchor + "".join(
                "".join(rng.choices("ACGT", k=42)) + "CCGG" for _ in range(n_tags)
            )
            if forward.count("CCGG") == n_tags and forward.count("CTGCAG") == int(anchor == "CTGCAG"):
                break
        reverse = i % 2
        pos = len(sequence)
        sequence += (forward.translate(complement)[::-1] if reverse else forward) + "N" * 40
        for tag in range(n_tags):
            fragment = forward[:6 + (tag + 1) * 46]
            start = pos + len(forward) - len(fragment) if reverse else pos
            end = start + len(fragment)
            key = (start, end, "-" if reverse else "+")
            mean = rng.randint(18, 40)
            counts = []
            for name, label in zip(samples, labels):
                g, rep, cl, tissue, enzyme = label.split("_")[:5]
                hp = enzyme == "hp"
                signal = (i < 25 or (i < 45 and g == "2") or (45 <= i < 65 and g == "3"))
                level = 1 if signal and hp else mean
                count = max(1, round(rng.gammavariate(10, level / 10)))
                if i in (65, 66) and not hp:
                    # Exactly one failing tissue. All other libraries have ample depth.
                    count = 0 if cl == "D4" and tissue == ("leaf" if i == 65 else "wood") else 70
                if i in (67, 68):
                    count = 80 if hp else i - 65
                if i in (69, 70):
                    count = 1 if hp or g == ("2" if i == 69 else "3") else 80
                if i == 71 and hp:
                    count = 0
                counts.append(count)
                for copy in range(count):
                    read = "ACGT" + fragment
                    if copy == 0 and i in (6, 7, 8):
                        end_change = 20 + i - 5
                        read = read[:20] + read[20:end_change].translate(complement) + read[end_change:]
                    quality = "!" + "I" * (len(read) - 1)
                    reads[name].append(f"@{name}_{i}_{tag}_{copy}\n{read}\n+\n{quality}\n")
            expected[key] = (counts, i)

    (work / "different.fa").write_text(">001 generated chromosome\n" + sequence + "\n")
    for name, records in reads.items():
        with gzip.open(work / f"{name}.FASTQ.gz", "wt") as handle:
            handle.writelines(records)
    print(f"Generated {sum(map(len, reads.values()))} reads in {len(samples)} libraries.", flush=True)
    return config, labels, expected


def run(work, *targets):
    subprocess.run(["snakemake", "--cores", "4", "--show-failed-logs", *targets],
                   cwd=work, check=True)


def columns(path):
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        result = {name: set() for name in reader.fieldnames}
        for row in reader:
            for name, value in row.items():
                if value and value != "NA":
                    result[name].add(value)
    return result


def check_counts(work, cfg, labels, expected):
    by_id, special = {}, {}
    with (work / "bed_files/msdartseq_positions_fixed.bed").open() as handle:
        for chrom, a, b, tag, score, strand in csv.reader(handle, delimiter="\t"):
            key = (int(a), int(b), strand)
            assert chrom == "001" and key in expected and tag not in by_id, key
            by_id[tag] = key
            special[expected[key][1]] = tag
    assert len(by_id) == len(expected) == len(set(by_id.values())) == 250
    with (work / "counts/msdartseq_counts_fixed.tst").open() as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows)
        assert len(header) == len(set(header)) == 107
        seen = set()
        for tag, *values in rows:
            assert list(map(int, values)) == expected[by_id[tag]][0], (tag, by_id[tag])
            seen.add(tag)
        assert seen == set(by_id)

    indices = defaultdict(list)
    for i, label in enumerate(labels):
        group, rep, clone, tissue, enzyme = label.split("_")[:5]
        indices[f"{group}_{clone}_{tissue}_{enzyme}.{rep}"].append(i)
    assert len(indices) == 80
    assert sum(len(ids) == 2 for ids in indices.values()) == 26
    with (work / COUNTS).open() as handle:
        rows = csv.DictReader(handle)
        assert set(rows.fieldnames[1:]) == set(indices)
        seen = set()
        for row in rows:
            tag = row["Geneid"]
            seen.add(tag)
            raw = expected[by_id[tag]][0]
            for label, ids in indices.items():
                value = round(sum(raw[i] for i in ids) / len(ids))
                assert int(row[label]) == value, (tag, label, value, row[label])
        assert seen == set(by_id)
    with (work / "counts/correlation_between_tec_rep.tst").open() as handle:
        observed = {row["sample_name"] for row in csv.DictReader(handle, delimiter="\t")}
        assert observed == set(cfg["techinical_replicates"]["samples"])
    for path in SENTINELS:
        assert (work / path).read_text() == "unrelated\n", path
    print("Verified 26,500 raw counts and 20,000 biological counts, including technical pairs.")
    return special


def check_outputs(work, cfg, special):
    results = work / "DEseq2_results"
    with (results / "filter_summary.tsv").open() as handle:
        audit = list(csv.DictReader(handle, delimiter="\t"))
    assert len(audit) == 20
    assert len(list(results.glob("*_msp_bigger_than_threshold.txt"))) == 20
    for row in audit:
        g, cl, tissue = row["group"], row["clone"], row["tissue"]
        passing = set((results / f"{g}_{cl}_{tissue}_msp_bigger_than_threshold.txt").read_text().splitlines())
        assert int(row["tissue_intersection"]) == 249
        assert len(passing) == int(row["passed_depth"])
        assert (special[65] in passing) == (tissue == "wood")
        assert (special[66] in passing) == (tissue == "leaf")
        assert special[67] not in passing and special[68] in passing and special[71] in passing
        assert (special[69] in passing) == (g == "3")
        assert (special[70] in passing) == (g == "2")

    merged = next((work / "position_of_the_sampled_sites").glob("*_merged.bed"))
    plus, minus = {}, {}
    with merged.open() as handle:
        for chrom, a, b, tag, score, strand in csv.reader(handle, delimiter="\t"):
            assert int(b) - int(a) == 1 and chrom == "001"
            (plus if strand == "+" else minus)[tag] = int(a)
    assert len(plus) == len(minus) == 250
    assert all(plus[tag] + 1 == minus[tag] for tag in plus)

    eligible, calls = {}, {}
    names = {f"{cl}_{t}" for cl in cfg["clones_names"] for t in cfg["tissues"]}
    for g in ("2", "3"):
        eligible[g] = columns(results / f"deseq_group_{g}_eligible_sites_intersect.tst")
        calls[g] = columns(results / f"deseq_group_{g}_consensus_methylated_sites_intersect.tst")
        assert set(eligible[g]) == set(calls[g]) == names
        assert all(calls[g][k] <= eligible[g][k] <= set(plus) for k in names)
    with (work / FINAL).open() as handle:
        observed = {line.split("\t")[3] for line in handle}
    assert observed == set.union(*calls["2"].values(), *calls["3"].values())
    pairs = work / "intersections_to_bar_plot"
    with (pairs / "shared_eligible_counts.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 10
    for row in rows:
        cl, t = row["clone"], row["tissue"]
        key = f"{cl}_{t}"
        common = eligible["2"][key] & eligible["3"][key]
        a, b = (calls[g][key] & common for g in ("2", "3"))
        assert len(common) == int(row["shared_eligible"])
        suffixes = cfg["SuperExactTest"]["sufix_input_files_" + t]
        for suffix, ids, field in zip(suffixes, (a-b, a&b, b-a), ("MG_only", "both", "PR_only")):
            assert set((pairs / (cl + suffix)).read_text().splitlines()) == ids
            assert len(ids) == int(row[field])
    summaries = list((work / "super_exact_out").glob("summary_*.txt"))
    assert len(summaries) == 15
    for path in summaries:
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) in (15, 31)
        for row in rows:
            assert 0 <= int(row["Observed.Overlap"]) <= int(row["Population"]) <= 250
            if row["Status"] == "tested":
                assert 0 <= float(row["P.value"]) <= float(row["BH.within.table"]) <= 1
    assert len(list((work / "images/PCAs").glob("*.svg"))) == 36
    assert all(p.stat().st_size > 100 for p in (work / "images").rglob("*.svg"))
    return observed


def study_inputs(work, cfg, expected):
    from test_phenotype import measurements
    from test_reports import cache_and_blast

    measurements(work, cfg)
    cache_and_blast(work, cfg)
    genes, repeats = [], []
    for index, (a, b, direction) in enumerate(expected, 1):
        base = a + 1 if direction == "-" else b - 3
        kind = index % 7
        if kind < 5:
            for j in range(2 if kind == 3 else 1):
                locus = f"Eucgr.A{index + 1000*j:05d}"
                genes.append(["001", "test", "gene", base, base+3, ".", "+", ".",
                              f"ID={locus}.v2.0;Name={locus}"])
                if kind in (1, 2, 3):
                    genes.append(["001", "test", "exon", base, base+2, ".", "+", ".",
                                  f"Parent={locus};ID={locus}.1.v2.0.exon.1"])
        if kind in (2, 4, 5):
            repeats.append(["001", base, base+1, f"RLX_{index}", 0, "+"])
    for path, rows in ((cfg["genome_annotation_file"], genes), (cfg["transposons_file"], repeats)):
        with (work / path).open("w") as handle:
            csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def check_study(work, cfg, observed):
    assert len(list((work / "fastqc_after_trimming").glob("*.html"))) == 2 * len(cfg["fastq"])
    assert len(list((work / "fastqc_after_trimming").glob("*.zip"))) == 2 * len(cfg["fastq"])
    with (work / "Mehylated_sites_distribution_graph_table.tst").open() as handle:
        assert sum(int(row["count"]) for row in csv.DictReader(handle, delimiter="\t")
                   if row["ring"] == "y") == len(observed)
    with (work / "phenotype/growth_trait_summary.tsv").open() as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 30
    annotations = next((work / "annotation/biomart_blast2go").glob("*.txt"))
    with annotations.open() as handle:
        assert {row["locus"] for row in csv.DictReader(handle, delimiter="\t")} >= observed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--study", action="store_true", help="Also run all optional reports on generated files.")
    args = parser.parse_args()
    target = "study" if args.study else "all"
    with tempfile.TemporaryDirectory(prefix="techs-synthetic-") as tmp:
        work = Path(tmp)
        cfg, labels, expected = generate(work)
        if args.study:
            study_inputs(work, cfg, expected)
        else:
            # Plan the optional reports without running them or querying an annotation service.
            for name in (cfg["genome_annotation_file"], cfg["transposons_file"], cfg["phenotype_input"],
                         cfg["make_annotation_table"]["annotation_table_inputs"][0]):
                (work / name).touch()
            run(work, "study", "--dry-run", "--quiet")
        run(work, target)
        special = check_counts(work, cfg, labels, expected)
        observed = check_outputs(work, cfg, special)
        if args.study:
            check_study(work, cfg, observed)
        assert observed, "The designed positive controls should yield calls."
        print(f"Verified {len(observed)} distinct called sites, both tissue lists and all 20 models.")

        # In the same directory, remove every depth-qualified tag. All dependent
        # tables must be refreshed, including empty columns and empty BED files.
        cfg["DEseq2_with_DArTCounts_params"]["min_msp"] = 10**8
        (work / "config.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
        run(work, target)
        if args.study:
            check_study(work, cfg, set())
        assert (work / FINAL).stat().st_size == 0
        assert not (work / cfg["counts_larger_than_threshold"]).read_text()
        for path in (work / "DEseq2_results").glob("*_DE_marks.txt"):
            result = columns(path)
            assert len(result) == 10 and not any(result.values())
        for path in (work / "super_exact_out").glob("summary_*.txt"):
            with path.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
                assert rows and all(r["Population"] == "0" and r["P.value"] == "NA" for r in rows)
        print("Empty rerun passed without stale calls, sites or overlap tests.")


if __name__ == "__main__":
    main()
