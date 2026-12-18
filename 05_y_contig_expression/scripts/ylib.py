"""File and interval helpers. Intervals are 0-based and half-open."""
import bisect
import gzip
import os


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path):
    """Yield (name, upper-case sequence); the name ends at the first space."""
    name, parts = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper()


def read_tsv(path):
    with open_text(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in handle if line.strip()]


def write_tsv(path, header, rows):
    """Write to a temporary file, then rename, so a partial table is never left."""
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as out:
        if header:
            out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join(str(v) for v in row) + "\n")
    os.replace(tmp, path)


def merge(intervals):
    merged = []
    for start, end in sorted(intervals):
        if end <= start:
            continue
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def subtract(intervals, remove):
    """Parts of the merged list `intervals` not covered by the merged list `remove`."""
    result, i = [], 0
    for start, end in intervals:
        while i < len(remove) and remove[i][1] <= start:
            i += 1
        j, pos = i, start
        while j < len(remove) and remove[j][0] < end:
            if remove[j][0] > pos:
                result.append((pos, remove[j][0]))
            pos = max(pos, remove[j][1])
            j += 1
        if pos < end:
            result.append((pos, end))
    return result


class Intervals:
    """Overlap queries on a merged interval list."""

    def __init__(self, intervals):
        self.items = merge(intervals)
        self.starts = [s for s, _ in self.items]

    def contains(self, pos):
        i = bisect.bisect_right(self.starts, pos) - 1
        return i >= 0 and pos < self.items[i][1]

    def overlap(self, start, end):
        """Number of bases of [start, end) covered."""
        i = max(bisect.bisect_right(self.starts, start) - 1, 0)
        total = 0
        while i < len(self.items) and self.items[i][0] < end:
            total += max(0, min(end, self.items[i][1]) - max(start, self.items[i][0]))
            i += 1
        return total


class ContigIndex:
    """Finds the contig covering a scaffold position."""

    def __init__(self, contig_rows):
        self.by_scaffold = {}
        for r in contig_rows:
            self.by_scaffold.setdefault(r["scaffold"], []).append(
                (int(r["start"]), int(r["end"]), r["contig"]))
        for rows in self.by_scaffold.values():
            rows.sort()
        self.starts = {k: [r[0] for r in v] for k, v in self.by_scaffold.items()}

    def locate(self, scaffold, pos):
        if scaffold not in self.starts:
            return None
        i = bisect.bisect_right(self.starts[scaffold], pos) - 1
        if i < 0:
            return None
        start, end, name = self.by_scaffold[scaffold][i]
        return name if pos < end else None


def parse_region(text):
    scaffold, span = text.rsplit(":", 1)
    start, end = span.replace(",", "").split("-")
    return scaffold, int(start) - 1, int(end)
