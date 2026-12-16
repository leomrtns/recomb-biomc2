"""Check configuration precedence and posterior tables against original draws.

Copyright (C) 2026 Leonardo de Oliveira Martins
SPDX-License-Identifier: GPL-2.0-or-later

Reference calculations expand original posterior rows directly. They therefore
check that internal compaction preserves each draw's multiplicity.
"""

import ast
import csv
import json
import math
import os
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BIN_DIR = Path(os.environ.get("BIOMC2_BINDIR", Path.cwd() / "src")).resolve()


def run(name, arguments=(), directory=None, success=True):
    """Run a real command and preserve its diagnostics when a check fails."""
    result = subprocess.run(
        [str(BIN_DIR / name), *map(str, arguments)],
        cwd=directory,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=120,
    )
    assert (result.returncode == 0) == success, (
        name, arguments, result.returncode, result.stdout, result.stderr
    )
    return result


def read_table(path):
    """Read an exported table while preserving the published column order."""
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames
        rows = list(reader)
    assert rows, path
    assert all(None not in row for row in rows), path
    return fields, rows


def read_trace(path):
    """Parse each original draw, without using compact summary outputs."""
    lines = path.read_text().splitlines()
    header = lines[0].split()
    metric = header[header.index("Metric") + 1] if "Metric" in header else "dspr"
    positions = list(map(int, lines[1].split()))
    samples = []
    for line in lines[2:]:
        fields = line.split("|")
        iteration, score, distance, count, rate, kappa = fields[0].split()
        boundaries = dict(tuple(map(int, field.split())) for field in fields[1:])
        sample = {
            "iteration": int(iteration),
            "score": float(score),
            "distance": int(distance),
            "breakpoints": int(count),
            "rate": float(rate),
            "kappa": float(kappa),
            "boundaries": boundaries,
        }
        assert len(boundaries) == sample["breakpoints"]
        assert sum(boundaries.values()) == sample["distance"]
        samples.append(sample)
    assert samples
    return metric, positions, samples


def nearest_rank(values, probability):
    """Invert the empirical CDF, retaining repeated observations."""
    ordered = sorted(values)
    return ordered[max(0, math.ceil(probability * len(ordered)) - 1)]


def close(actual, expected):
    """Compare finite statistics with room for decimal output rounding."""
    number = float(actual)
    assert math.isfinite(number) and math.isclose(
        number, expected, rel_tol=1e-10, abs_tol=1e-10
    ), (actual, expected)


def write_posterior(directory, boundary_sets):
    """Write matching quartet trees and RF traces with repeated mosaic draws.

    Adjacent distinct quartet topologies have RF distance two. Continuous
    columns differ even when two draws share the same mosaic.
    """
    topologies = ("(s0,s1,(s2,s3));", "(s0,s2,(s1,s3));", "(s0,s3,(s1,s2));")
    trees = ["#NEXUS\nBegin trees;\n"]
    rows = [f"Nseg 4 Nsamples {len(boundary_sets)} Metric rf\n", "4 8 12 16\n"]
    for index, boundaries in enumerate(boundary_sets):
        pairs = "".join(f" | {boundary} 2" for boundary in boundaries)
        rows.append(
            f"{index + 1} {-11 + index} {2 * len(boundaries)} {len(boundaries)} "
            f"{0.25 * (index + 1)} {1 + 0.5 * index}{pairs}\n"
        )
        for segment in range(len(boundaries) + 1):
            trees.append(f"tree draw{index}part{segment} = {topologies[segment % 3]}\n")
    trees.append("End;\n")
    tree = directory / "posterior.tree"
    trace = directory / "posterior.dist"
    tree.write_text("".join(trees))
    trace.write_text("".join(rows))
    return tree, trace


def check_posterior_tables(directory, trace):
    """Recompute every exported statistic from uncompressed posterior rows."""
    metric, positions, samples = read_trace(trace)
    count_frequencies = Counter(sample["breakpoints"] for sample in samples)
    modal_count = min(count_frequencies, key=lambda value: (-count_frequencies[value], value))
    groups = {
        "all": samples,
        "modal": [sample for sample in samples if sample["breakpoints"] == modal_count],
    }

    def check_metadata(row):
        assert row["metric"] == metric, row
        assert int(row["alignment_length"]) == positions[-1], row
        assert int(row["schema_version"]) == 1, row

    fields, profile = read_table(directory / "breakpoint-profile.tsv")
    assert fields == [
        "group", "position", "weight", "break_weight", "distance_sum",
        "modal_count", "alignment_length", "metric", "break_probability",
        "mean_distance", "mean_distance_given_change", "distance_median",
        "distance_q025", "distance_q975", "schema_version",
    ], fields
    assert len(profile) == 2 * (len(positions) - 1)
    for group, selected in groups.items():
        rows = [row for row in profile if row["group"] == group]
        assert [int(row["position"]) for row in rows] == positions[:-1]
        for index, row in enumerate(rows):
            values = [sample["boundaries"].get(index, 0) for sample in selected]
            changes = sum(value > 0 for value in values)
            total_distance = sum(values)
            check_metadata(row)
            assert int(row["weight"]) == len(selected)
            assert int(row["break_weight"]) == changes
            assert int(row["distance_sum"]) == total_distance
            assert int(row["modal_count"]) == modal_count
            close(row["break_probability"], changes / len(selected))
            close(row["mean_distance"], total_distance / len(selected))
            if changes:
                close(row["mean_distance_given_change"], total_distance / changes)
            else:
                assert row["mean_distance_given_change"] == "NA"
            close(row["distance_median"], nearest_rank(values, 0.5))
            close(row["distance_q025"], nearest_rank(values, 0.025))
            close(row["distance_q975"], nearest_rank(values, 0.975))

    fields, summaries = read_table(directory / "posterior-summary.tsv")
    assert fields == [
        "group", "variable", "weight", "mean", "sd", "mode", "minimum",
        "q025", "median", "q975", "maximum", "probability_zero", "metric",
        "alignment_length", "schema_version",
    ], fields
    fields, distributions = read_table(directory / "posterior-distributions.tsv")
    assert fields == [
        "group", "variable", "value", "weight", "total_weight", "probability",
        "metric", "alignment_length", "schema_version",
    ], fields
    variables = {"breakpoint_count": "breakpoints", "total_distance": "distance"}
    assert len(summaries) == len(groups) * len(variables)
    expected_distribution_rows = 0
    for group, selected in groups.items():
        for variable, key in variables.items():
            values = [sample[key] for sample in selected]
            counts = Counter(values)
            mode = min(counts, key=lambda value: (-counts[value], value))
            mean = math.fsum(values) / len(values)
            variance = math.fsum((value - mean) ** 2 for value in values) / len(values)
            matches = [row for row in summaries
                       if row["group"] == group and row["variable"] == variable]
            assert len(matches) == 1, (group, variable, matches)
            row = matches[0]
            check_metadata(row)
            assert int(row["weight"]) == len(values)
            expected = {
                "mean": mean, "sd": math.sqrt(variance), "mode": mode,
                "minimum": min(values), "q025": nearest_rank(values, 0.025),
                "median": nearest_rank(values, 0.5), "q975": nearest_rank(values, 0.975),
                "maximum": max(values), "probability_zero": counts[0] / len(values),
            }
            for column, value in expected.items():
                close(row[column], value)
            rows = [row for row in distributions
                    if row["group"] == group and row["variable"] == variable]
            expected_distribution_rows += len(counts)
            assert [int(row["value"]) for row in rows] == sorted(counts)
            for row in rows:
                check_metadata(row)
                value = int(row["value"])
                assert int(row["weight"]) == counts[value]
                assert int(row["total_weight"]) == len(values)
                close(row["probability"], counts[value] / len(values))
    assert len(distributions) == expected_distribution_rows


def check_summary_fixtures(directory):
    """Exercise multiplicities, tied modes, coldspots and a zero-breakpoint run."""
    for name, boundary_sets in (
        ("weighted", [(), (), (0,), (0,), (1,), (0, 1), (0, 1), (0, 1)]),
        ("all-zero", [(), (), ()]),
    ):
        work = directory / name
        work.mkdir()
        tree, trace = write_posterior(work, boundary_sets)
        run("biomc2.summarise", (tree, trace), work)
        check_posterior_tables(work, trace)

    historical = directory / "historical"
    historical.mkdir()
    trace = ROOT / "example/post.dist"
    run("biomc2.summarise", (ROOT / "example/post.tree", trace), historical)
    check_posterior_tables(historical, trace)


def read_resolved_config(text):
    """Decode the printer's flat YAML mapping without a Python YAML dependency."""
    result = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("#") or line.strip() == "---":
            continue
        name, separator, value = line.partition(":")
        assert separator and name not in result, line
        value = value.strip()
        if value in ("true", "false"):
            parsed = value == "true"
        elif value in ("null", "~"):
            parsed = None
        elif value.startswith('"'):
            parsed = json.loads(value)
        elif value.startswith("'"):
            assert value.endswith("'"), value
            parsed = value[1:-1].replace("''", "'")
        else:
            try:
                parsed = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                parsed = value
        result[name] = parsed
    assert result, text
    return result


def write_configs(directory, options):
    """Express identical settings in both supported on-disk formats."""
    yaml = directory / "sampler.yaml"
    legacy = directory / "sampler.ctrl"
    yaml.write_text("\n".join(f"{key}: {json.dumps(value)}" for key, value in options.items()) + "\n")
    rows = []
    for key, value in options.items():
        if isinstance(value, list):
            scalar = " ".join(map(str, value))
        elif isinstance(value, bool):
            scalar = str(int(value))
        elif key in ("treefile", "seqfile"):
            scalar = json.dumps(value)
        else:
            scalar = str(value)
        rows.append(f"{key} = {scalar}\n")
    legacy.write_text("".join(rows))
    return yaml, legacy


def command_options(options):
    """Convert scalars and tuples into direct CLI arguments without a shell."""
    arguments = []
    for key, value in options.items():
        arguments.append(f"--{key}")
        values = value if isinstance(value, list) else [value]
        arguments.extend(str(int(item)) if isinstance(item, bool) else str(item) for item in values)
    return arguments


def check_configurations(directory):
    """Verify defaults, file/CLI precedence and deterministic input equivalence."""
    inputs = directory / "input paths #1"
    inputs.mkdir()
    tree = inputs / "initial tree.tre"
    alignment = inputs / "aligned sequences.nex"
    shutil.copyfile(ROOT / "example/paup.tre", tree)
    shutil.copyfile(ROOT / "example/paup.nexus", alignment)
    paths = ["--treefile", str(tree), "--seqfile", str(alignment)]
    defaults = read_resolved_config(run("biomc2", [*paths, "--print-config"], directory).stdout)
    expected_defaults = {
        "metric": "dspr", "ngen": 10000, "nsamples": 100,
        "warmup": 100, "burnin": 1000, "rate": 1, "kappa": 1,
        "distance": [1, 1], "penalty": [1, 1], "update": [0.5] * 4,
        "proposal": [5, 1],
    }
    for key, expected in expected_defaults.items():
        assert defaults[key] == expected, (key, defaults[key], expected)
    template = read_resolved_config(run("biomc2", ["--print-config"], directory).stdout)
    for key, expected in expected_defaults.items():
        assert template[key] == expected, (key, template[key], expected)
    assert "treefile" not in template and "seqfile" not in template
    assert not (directory / "post.dist").exists(), "printing configuration ran the sampler"

    options = {
        "treefile": str(tree), "seqfile": str(alignment), "metric": "rf",
        "maxdist": 8, "nsegments": 4, "ngen": 40, "nsamples": 10,
        "warmup": 1, "burnin": 1, "prior": False, "seed": 0,
        "rate": 0.3, "kappa": 2.5, "distance": [1, 4], "penalty": [1, 2],
        "update": [0.3, 0.4, 0.5, 0.6], "proposal": [5, 1],
        "annealing": 1.5, "mc3": [0.8, 1], "awadhi": [1, 0],
        "minisampler": [1, 1],
    }
    yaml, legacy = write_configs(directory, options)
    file_options = {"ngen": 80, "rate": 0.25, "metric": "dspr", "seed": 99}
    precedence = directory / "precedence.yml"
    precedence.write_text("\n".join(f"{key}: {json.dumps(value)}" for key, value in file_options.items()) + "\n")
    overrides = ["--ngen=40", "--rate", "0.4", "--metric=rf", "--seed", "0", "--distance=1", "4"]
    first = read_resolved_config(run(
        "biomc2", [*paths, "--config", precedence, *overrides, "--print-config"], directory
    ).stdout)
    second = read_resolved_config(run(
        "biomc2", [*overrides, "--print-config", *paths, "--config", precedence], directory
    ).stdout)
    assert first == second, (first, second)
    assert (first["ngen"], first["rate"], first["metric"], first["seed"]) == (40, 0.4, "rf", 0)
    assert first["distance"] == [1, 4] and first["kappa"] == 1

    block_yaml = directory / "block-options.yml"
    block_yaml.write_text("# Standard YAML block sequences and scalar quoting\n"
                          "distance:\n  - 2\n  - 7\nprior: true\n")
    block_config = read_resolved_config(run(
        "biomc2", [*paths, "--config", block_yaml, "--print-config"], directory
    ).stdout)
    assert block_config["distance"] == [2, 7] and block_config["prior"] is True

    cases = (
        ("legacy-positional", [legacy]),
        ("legacy-explicit", ["--config", legacy]),
        ("yaml", ["--config", yaml]),
        ("cli", command_options(options)),
        ("cli-zero-again", command_options(options)),
    )
    baseline = None
    for name, arguments in cases:
        work = directory / name
        work.mkdir()
        run("biomc2", arguments, work)
        output = ((work / "post.tree").read_bytes(), (work / "post.dist").read_bytes())
        assert len(read_trace(work / "post.dist")[2]) == 10
        if baseline is None:
            baseline = output
        else:
            assert output == baseline, f"configuration form changed seeded output: {name}"
    last_work = directory / cases[-1][0]
    run("biomc2.summarise", (last_work / "post.tree", last_work / "post.dist"), last_work)
    check_posterior_tables(last_work, last_work / "post.dist")

    assert "--config" in run("biomc2", ["--help"], directory).stdout
    assert "biomc2" in run("biomc2", ["--version"], directory).stdout.lower()
    # A buffered write failure must reject an incomplete configuration export.
    if Path("/dev/full").exists():
        for option in ("--print-config", "--help"):
            with open("/dev/full", "wb") as output:
                result = subprocess.run(
                    [str(BIN_DIR / "biomc2"), option], cwd=directory,
                    stdout=output, stderr=subprocess.PIPE, text=True, timeout=120,
                )
            assert result.returncode != 0 and "cannot write" in result.stderr
    check_invalid_configurations(directory, paths)


def check_invalid_configurations(directory, paths):
    """Ensure malformed YAML and CLI options fail before sampling starts."""
    run("biomc2", directory=directory, success=False)
    run("biomc2", ["--config"], directory, success=False)
    bad_yaml = (
        "ngen: [40]\n", "ngen: 40\nngen: 80\n", "unknown_setting: 5\n",
        "distance: [1, 2, 3]\n", "update: [1, 2, 3]\n", "metric: invalid\n",
        "seed: -1\n", "rate: .nan\n", "ngen: never\n", "ngen: 999999999999999999999999\n",
    )
    for index, text in enumerate(bad_yaml):
        config = directory / f"invalid-{index}.yaml"
        config.write_text(text)
        run("biomc2", [*paths, "--config", config, "--print-config"], directory, success=False)
    for arguments in (
        ["--unknown-setting", "1"], ["--ngen"], ["--ngen=invalid"],
        ["--distance", "1"], ["--distance", "1", "2", "3"],
        ["--update", "1", "2", "3"], ["--seed=-1"], ["--prior=maybe"],
    ):
        run("biomc2", [*paths, *arguments, "--print-config"], directory, success=False)
    recovered = read_resolved_config(run("biomc2", [*paths, "--ngen=40", "--print-config"], directory).stdout)
    assert recovered["ngen"] == 40


def check_invalid_traces(directory):
    """Reject totals or breakpoint payloads inconsistent with their trace rows."""
    work = directory / "invalid-traces"
    work.mkdir()
    tree, trace = write_posterior(work, [(0,)])
    valid = trace.read_text().splitlines()
    bad_rows = (
        "1 -1 5 1 1 1 | 0 2",  # Reported total exceeds the sole boundary distance.
        "1 -1 2 1 1 1 | 0 2 | 1 2",  # Payload exceeds the reported breakpoint count.
        "1 -1 -2 1 1 1 | 0 2",  # Total distance is an unsigned biological count.
        "1 nan 2 1 1 1 | 0 2",  # Nonfinite continuous parameters invalidate a draw.
    )
    for row in bad_rows:
        trace.write_text("\n".join([*valid[:2], row]) + "\n")
        run("biomc2.summarise", (tree, trace), work, success=False)
    trace.write_text("\n".join(valid) + "\n")
    run("biomc2.summarise", (tree, trace), work)
    check_posterior_tables(work, trace)


def main():
    """Keep every generated configuration and posterior in disposable storage."""
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temporary:
        directory = Path(temporary)
        check_configurations(directory)
        check_summary_fixtures(directory)
        check_invalid_traces(directory)


if __name__ == "__main__":
    main()
