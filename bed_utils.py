"""BED12 reading shared by several scripts: transcripts with their exons and a genomic bin index."""

from collections import defaultdict
from dataclasses import dataclass

BIN_SIZE = 16384  # genomic bin width used to find candidate overlapping transcripts


@dataclass(frozen=True)
class Transcript:
    chrom: str
    start: int
    end: int
    name: str
    strand: str
    exons: tuple[tuple[int, int], ...]


def load_bed(path):
    transcripts = []
    bins = defaultdict(set)
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            try:
                if len(fields) < 12:
                    raise ValueError("12 columns expected")
                chrom, name, strand = fields[0], fields[3], fields[5]
                start, end, count = int(fields[1]), int(fields[2]), int(fields[9])
                sizes = [int(x) for x in fields[10].rstrip(",").split(",")]
                offsets = [int(x) for x in fields[11].rstrip(",").split(",")]
                if strand not in ("+", "-") or start < 0 or end <= start:
                    raise ValueError("invalid coordinates or strand")
                if count < 1 or len(sizes) != count or len(offsets) != count:
                    raise ValueError("inconsistent block count")
                exons = tuple((start + offset, start + offset + size)
                              for offset, size in zip(offsets, sizes))
                if any(a < start or b > end or b <= a for a, b in exons):
                    raise ValueError("invalid exon coordinates")
                if any(exons[i][1] > exons[i + 1][0] for i in range(len(exons) - 1)):
                    raise ValueError("unsorted or overlapping exons")
            except ValueError as exc:
                raise ValueError(f"{path}, line {line_number}: {exc}") from exc
            index = len(transcripts)
            transcripts.append(Transcript(chrom, start, end, name, strand, exons))
            for a, b in exons:
                for bin_number in range(a // BIN_SIZE, (b - 1) // BIN_SIZE + 1):
                    bins[(chrom, bin_number)].add(index)
    if not transcripts:
        raise ValueError(f"No transcripts in {path}")
    return transcripts, bins
