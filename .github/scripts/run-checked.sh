#!/usr/bin/env bash
# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Preserve CI output/status and expose a bounded failure tail in check annotations.
set -uo pipefail

if (( $# == 0 )); then
  printf '%s\n' 'Usage: run-checked.sh command [argument ...]' >&2
  exit 2
fi

ci_log=$(mktemp)
trap 'rm -f "$ci_log"' EXIT
"$@" 2>&1 | tee "$ci_log"
ci_pipeline=("${PIPESTATUS[@]}")
ci_status=${ci_pipeline[0]}
if (( ci_status == 0 )); then
  ci_status=${ci_pipeline[1]}
fi
if (( ci_status != 0 )); then
  python3 - "$ci_log" "$ci_status" "${1##*/}" <<'PY'
import pathlib
import re
import sys

with pathlib.Path(sys.argv[1]).open("rb") as stream:
    stream.seek(0, 2)
    stream.seek(max(0, stream.tell() - 8192))
    message = stream.read(8192).decode("utf-8", errors="replace")
message = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", message)
message = "".join(character for character in message if character in "\n\r\t" or ord(character) >= 32)
# GitHub stores at most 4096 characters per annotation. Send the final part
# first so terminal compiler errors remain visible even in compact summaries.
parts = [message[start:start + 3000] for start in range(0, len(message), 3000)] or ["No output captured."]
for index in range(len(parts) - 1, -1, -1):
    body = parts[index]
    for original, escaped in (("%", "%25"), ("\r", "%0D"), ("\n", "%0A")):
        body = body.replace(original, escaped)
    title = f"{sys.argv[3]} failed with exit code {sys.argv[2]} (tail {index + 1}/{len(parts)})"
    for original, escaped in (("%", "%25"), ("\r", "%0D"), ("\n", "%0A"), (":", "%3A"), (",", "%2C")):
        title = title.replace(original, escaped)
    print(f"::error title={title}::{body}")
PY
fi
exit "$ci_status"
