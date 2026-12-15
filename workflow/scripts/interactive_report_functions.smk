"""Helpers for workflow/rules/interactive_report.smk (rnaseq-report)."""

STRING_DB_FILES = [
    "enrichment.csv",
    "network.svg",
    "id_mapping.csv",
    "string_version.txt",
    "meta.json",
]


def interactive_report_config():
    """
    The interactive_report section of the config, with defaults filled in
    for config files written before it existed.
    """
    string_db = {"run": True, "top_genes": 100}
    string_db.update((config.get("interactive_report") or {}).get("string_db") or {})
    return {"string_db": string_db}


def string_db_species():
    """Species for STRING-db; the test genome is human chr22."""
    return "human" if config["genome"] == "test" else config["genome"]


def string_db_targets(files=("meta.json",)):
    """
    Output files of every STRING-db query (up and down per comparison): by
    default meta.json, which `rnaseq-report build --string` takes.
    """
    if not interactive_report_config()["string_db"]["run"]:
        return []
    return expand(
        "results/interactive_report/stringdb/genes/{comparison}/{direction}/{file}",
        comparison=sorted(COMPARISONS),
        direction=["up", "down"],
        file=files,
    )


def interactive_report_args():
    """
    --results, --split, --vst and --string arguments of `rnaseq-report build`.

    The DESeq2 tables mark host and viral genes in their `class` column:
    --split gives each its own tab (one tab without a viral genome). With a
    viral genome, the Samples tab offers all features and host genes only.
    """
    csvs = expand("results/deseq2/{comparison}.csv", comparison=sorted(COMPARISONS))
    vst = "results/deseq2/vst.csv.gz"
    args = [f"--results genes Genes {' '.join(csvs)}", "--split genes class"]
    if config["viral_genome"]["apply"]:
        args += [
            f"--vst all 'All features' {vst}",
            f"--vst host 'Host genes' {vst}",
            "--vst-filter host '^ENS'",
        ]
    else:
        args.append(f"--vst genes Genes {vst}")
    metas = string_db_targets()
    if metas:
        args.append(f"--string {' '.join(metas)}")
    return " ".join(args)
