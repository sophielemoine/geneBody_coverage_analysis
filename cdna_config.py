"""Shared path configuration for the cDNA_ONT scripts.

Paths are read from an INI file (see config.example.ini), never hard-coded in the scripts.
The configuration file is searched in this order:
  1. --config FILE on the command line (scripts that call add_config_argument)
  2. the CDNA_CONFIG environment variable
  3. ./config.ini in the current directory
  4. config.ini next to the scripts
The CDNA_ANALYSES_DIR environment variable overrides [paths] analyses_dir.
All paths, directory and file name patterns, sample identifiers and the RSeQC Docker image are defined in the configuration file only.
"""

import configparser
import os
from dataclasses import dataclass
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Config:
    analyses_dir: Path
    projects: dict  # project label -> directory name below analyses_dir
    reference_project: str  # project whose sam2bam_output directory holds the BED files
    bed_stem: str  # common prefix of the BED file names
    layout: dict  # directories (relative to a project directory) of BAM, expression and Sequali files (see [layout])
    rseqc_image: str  # Docker image used to run RSeQC
    samples: dict  # sample label (used in figures) -> sample identifier (used in file names)
    files: dict  # file name patterns; {id} = sample identifier, {label} = sample label
    reference_sample: str  # label of the sample whose expression table maps transcripts to genes

    def project_path(self, label):
        return self.analyses_dir / self.projects[label]

    def bam_dir(self, label):
        return self.project_path(label) / self.layout["bam_dir"]

    def expression_dir(self, label):
        return self.project_path(label) / self.layout["expression_dir"]

    def sequali_dir(self, label):
        return self.project_path(label) / self.layout["sequali_dir"]

    @property
    def bed_dir(self):
        return self.bam_dir(self.reference_project)

    def _pattern(self, key, sample):
        return self.files[key].format(id=self.samples[sample], label=sample)

    def bam_path(self, project, sample):
        return self.bam_dir(project) / self._pattern("bam", sample)

    def expression_file(self, project, sample):
        return self._single_match(self.expression_dir(project), self._pattern("expression", sample))

    def expression_files(self, project):
        return [self.expression_file(project, sample) for sample in self.samples]

    def sequali_json(self, project, sample):
        return self._single_match(self.sequali_dir(project), self._pattern("sequali_json", sample))

    def global_coverage_file(self, project):
        return self.bam_dir(project) / self.files["global_coverage"]

    @staticmethod
    def _single_match(directory, pattern):
        matches = sorted(directory.glob(pattern))
        if len(matches) != 1:
            raise SystemExit(f"Expected one file matching {pattern} in {directory}, found {len(matches)}")
        return matches[0]


def add_config_argument(parser):
    parser.add_argument("--config", type=Path,
                        help="INI configuration file (default: $CDNA_CONFIG, ./config.ini or scripts/config.ini)")


def _find_config(explicit):
    candidates = [explicit, os.environ.get("CDNA_CONFIG"), Path("config.ini"), SCRIPT_DIR / "config.ini"]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return Path(candidate)
    raise SystemExit("No configuration file found. Copy config.example.ini to config.ini and edit it, "
                     "or use --config / the CDNA_CONFIG environment variable.")


def load_config(path=None):
    path = _find_config(path)
    parser = configparser.ConfigParser()
    parser.optionxform = str  # keep the case of project labels
    parser.read(path, encoding="utf-8")
    try:
        analyses_dir = os.environ.get("CDNA_ANALYSES_DIR") or parser["paths"]["analyses_dir"]
        projects = dict(parser["projects"])
        reference = parser["reference"]
        reference_project, bed_stem = reference["project"], reference["bed_stem"]
        layout = dict(parser["layout"])
        rseqc_image = parser["rseqc"]["image"]
        samples = dict(parser["samples"])
        files = dict(parser["files"])
        reference_sample = reference["sample"]
        for key in ("bam_dir", "expression_dir", "sequali_dir"):
            layout[key]
        for key in ("bam", "expression", "sequali_json", "global_coverage"):
            files[key]
    except KeyError as error:
        raise SystemExit(f"Missing entry {error} in {path}") from None
    if reference_project not in projects:
        raise SystemExit(f"[reference] project '{reference_project}' is not listed in [projects] of {path}")
    if reference_sample not in samples:
        raise SystemExit(f"[reference] sample '{reference_sample}' is not listed in [samples] of {path}")
    return Config(Path(analyses_dir), projects, reference_project, bed_stem, layout, rseqc_image,
                  samples, files, reference_sample)


def config_from_args(args):
    return load_config(getattr(args, "config", None))
