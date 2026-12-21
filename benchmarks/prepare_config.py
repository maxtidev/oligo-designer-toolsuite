from argparse import ArgumentParser
from typing import Any

import yaml


def parse() -> dict[str, Any]:
    parser = ArgumentParser(prog="Config Helper")
    parser.add_argument(
        "--pipeline",
        type=str,
    )
    parser.add_argument(
        "--n_jobs",
        type=int,
    )
    parser.add_argument(
        "--n_regions",
        type=int,
    )
    parser.add_argument(
        "--data_path",
        type=str,
    )
    parser.add_argument(
        "--branch",
        type=str,
    )
    args = parser.parse_args()
    return vars(args)


def overwrite_pydantic(config: Any, n_jobs: int, file_regions: str | None, data_path: str) -> Any:
    config["general"]["n_jobs"] = n_jobs
    config["target_probe"]["oligo_generation"]["file_region_ids"] = (
        f"{data_path}/" + file_regions if file_regions is not None else None
    )

    config["general"]["dir_output"] = f"{data_path}/" + config["general"]["dir_output"]

    paths = config["target_probe"]["oligo_generation"]["files_fasta_probe_database"]
    paths = [f"{data_path}/" + path for path in paths]
    config["target_probe"]["oligo_generation"]["files_fasta_probe_database"] = paths

    paths = config["target_probe"]["specificity_filters"]["specificity_blastn_filter"][
        "files_fasta_reference_database"
    ]
    paths = [f"{data_path}/" + path for path in paths]
    config["target_probe"]["specificity_filters"]["specificity_blastn_filter"][
        "files_fasta_reference_database"
    ] = paths

    return config


def overwrite_plain(config: Any, n_jobs: int, file_regions: str | None, data_path: str) -> Any:
    config["n_jobs"] = n_jobs
    config["file_regions"] = f"{data_path}/" + file_regions if file_regions is not None else None

    config["dir_output"] = f"{data_path}/" + config["dir_output"]

    for file_reference in (
        "files_fasta_target_probe_database",
        "files_fasta_reference_database_target_probe",
        "files_fasta_reference_database_primer",
    ):
        if file_reference not in config:
            continue
        paths = config[file_reference]
        paths = [f"{data_path}/" + path for path in paths]
        config[file_reference] = paths

    # overwrite codebook for CycleHCR pipeline
    if "file_codebook" in config:
        config["file_codebook"] = None

    return config


def should_be_skipped(
    branch: str, pipeline: str, n_jobs: int, file_regions: str | None
) -> bool:
    return branch in ("bachelor-thesis", "set-selection-dp") and n_jobs > 1


def main() -> None:
    args = parse()

    pipeline = args["pipeline"]
    n_jobs = args["n_jobs"]
    n_regions = args["n_regions"]
    data_path = args["data_path"]
    branch = args["branch"]

    if n_regions == 1666:
        # None uses all, which is 1666 in the source file
        file_regions = None
    else:
        file_regions = f"data/genes/custom_{n_regions}.txt"

    config_path = f"data/configs/{pipeline}_probe_designer.yaml"
    with open(config_path) as handle:
        config = yaml.safe_load(handle)

    if "schema_version" in config:
        config = overwrite_pydantic(config, n_jobs, file_regions, data_path)
        if should_be_skipped(branch, pipeline, n_jobs, file_regions):
            del config["general"]["dir_output"]
    else:
        config = overwrite_plain(config, n_jobs, file_regions, data_path)
        if should_be_skipped(branch, pipeline, n_jobs, file_regions):
            del config["dir_output"]

    with open(f"benchmark_config_{pipeline}_{n_regions}x{n_jobs}.yaml", "+w") as handle:
        yaml.safe_dump(config, handle)


if __name__ == "__main__":
    main()
