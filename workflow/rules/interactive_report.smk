# Interactive HTML report of the DESeq2 results, made with rnaseq-report
# (https://github.com/niekwit/rnaseq-report).


# Only run when interactive_report.string_db.run is set: see
# string_db_targets(). STRING-db is queried over the internet, which cluster
# compute nodes often lack, so this rule is in the Snakefile's localrules.
# Only host genes (class = the host genome) are sent to STRING-db.
rule string_db:
    input:
        csv="results/deseq2/{comparison}.csv",
    output:
        enrichment="results/interactive_report/stringdb/genes/{comparison}/{direction}/enrichment.csv",
        svg="results/interactive_report/stringdb/genes/{comparison}/{direction}/network.svg",
        id_mapping="results/interactive_report/stringdb/genes/{comparison}/{direction}/id_mapping.csv",
        version="results/interactive_report/stringdb/genes/{comparison}/{direction}/string_version.txt",
        meta="results/interactive_report/stringdb/genes/{comparison}/{direction}/meta.json",
    params:
        species=string_db_species(),
        genome=resources.genome,
        fdr=config["fdr_cutoff"],
        lfc=config["fc_cutoff"],
        top_genes=interactive_report_config()["string_db"]["top_genes"],
        outdir=lambda wildcards, output: os.path.dirname(output.meta),
    wildcard_constraints:
        comparison="|".join(COMPARISONS),
        direction="up|down",
    threads: 1
    resources:
        runtime=config["resources"]["plotting"]["time"],
    conda:
        "../envs/rnaseq-report.yml"
    log:
        "logs/interactive_report/string_db_{comparison}_{direction}.log",
    shell:
        "rnaseq-report string-db "
        "--results {input.csv} "
        "--direction {wildcards.direction} "
        "--species {params.species} "
        "--fdr {params.fdr} "
        "--lfc {params.lfc} "
        "--top-genes {params.top_genes} "
        "--filter 'class={params.genome}' "
        "--set genes "
        "--outdir {params.outdir} "
        "> {log} 2>&1"


rule interactive_report:
    input:
        samples="config/samples.csv",
        mapping_rates="results/plots/mapping_rates.csv",
        csv=expand("results/deseq2/{comparison}.csv", comparison=COMPARISONS),
        vst="results/deseq2/vst.csv.gz",
        # the report reads every STRING-db output next to each meta.json
        string=string_db_targets(STRING_DB_FILES),
    output:
        html=report(
            "results/interactive_report.html",
            caption="../report/interactive_report.rst",
            category="Interactive report",
        ),
    params:
        args=interactive_report_args(),
        fdr=config["fdr_cutoff"],
        lfc=config["fc_cutoff"],
        species=string_db_species(),
        title=f"rna-seq-star-deseq2 {VERSION}",
    threads: 1
    resources:
        runtime=config["resources"]["plotting"]["time"],
    conda:
        "../envs/rnaseq-report.yml"
    log:
        "logs/interactive_report/build.log",
    shell:
        "rnaseq-report build "
        "--samples {input.samples} "
        "--mapping-rates {input.mapping_rates} "
        "--species {params.species} "
        "--fdr {params.fdr} "
        "--lfc {params.lfc} "
        "{params.args} "
        "--title '{params.title}' "
        "--output {output.html} "
        "> {log} 2>&1"
