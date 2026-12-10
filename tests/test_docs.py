"""Run the quickstarts and workflows as standalone user-facing examples."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DOCS = ("README.md", "README.zh-CN.md", "docs/USAGE.md")


@pytest.mark.parametrize("path", DOCS)
def test_python_examples(path):
    source = (ROOT / path).read_text(encoding="utf-8")
    examples = list(re.finditer(r"^```python\n(.*?)^```$", source, re.MULTILINE | re.DOTALL))
    assert examples, f"No runnable examples in {path}"
    for example in examples:
        line = source.count("\n", 0, example.start()) + 1
        result = subprocess.run(
            [sys.executable, "-c", example[1]],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert result.returncode == 0, f"{path}:{line}\n{result.stdout}{result.stderr}"
