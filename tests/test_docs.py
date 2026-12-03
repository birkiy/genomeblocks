"""The code of the front pages runs: README, the docs landing page, the quickstart and the Cell guide.

The first ``python`` block of the quickstart writes the example files; every other block of each
page then runs in order in one namespace, in a directory that holds those files."""
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
BLOCK = re.compile(r"^```python\n(.*?)^```", re.S | re.M)


def blocks(path):
    return BLOCK.findall((ROOT / path).read_text())


@pytest.fixture(scope="module")
def example_dir(tmp_path_factory):
    d = tmp_path_factory.mktemp("docs")
    with pytest.MonkeyPatch.context() as m:
        m.chdir(d)
        exec(compile(blocks("docs/quickstart.md")[0], "quickstart: example files", "exec"), {})
    return d


@pytest.mark.parametrize("page", ["README.md", "docs/index.md", "docs/quickstart.md", "docs/guide/cell.md",
                                  "docs/concepts.md"])
def test_the_code_blocks_of_a_page_run(page, example_dir, monkeypatch):
    monkeypatch.chdir(example_dir)
    code = blocks(page)
    assert code, page
    ns = {}
    for k, block in enumerate(code[1:] if page == "docs/quickstart.md" else code):
        exec(compile(block, f"{page}: block {k + 1}", "exec"), ns)


def test_the_concept_is_stated_in_the_same_words_everywhere():
    readme = (ROOT / "README.md").read_text()
    paragraphs = [p for p in readme.split("\n\n") if p.startswith(("Almost every regulatory", "Genomeblocks makes that"))]
    assert len(paragraphs) == 2
    import genomeblocks as gb
    doc = " ".join(gb.__doc__.split())
    for p in paragraphs:
        assert p in (ROOT / "docs/index.md").read_text()
        assert " ".join(p.split()) in doc
