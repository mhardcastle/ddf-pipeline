#!/usr/bin/env python3
"""Consistency checks for the ddf-pipeline, DDFacet and killMS documentation.

Checks:
- option tables in each repository's ``docs/reference`` match the parser
  (``utils/parset.py`` for ddf-pipeline, ``DefaultParset.cfg`` for DDFacet/killMS);
- relative Markdown links resolve to existing files;
- cross-repository GitHub URLs on the documentation branch resolve to existing
  files when the sibling repositories are available locally;
- no OSKAR or DDF-docs references remain in the migrated documentation.

Run from the ddf-pipeline checkout: ``python scripts/check_docs.py``.
Only the local repository is required; sibling repositories are checked when
present next to it (``../DDFacet`` and ``../killMS``).
"""
import argparse
import pathlib
import re
import sys

BRANCH = "HackathonRennes_June26_Adastra_CI"
URL_PREFIXES = {
    f"https://github.com/mhardcastle/ddf-pipeline/blob/{BRANCH}/": "ddf-pipeline",
    f"https://github.com/cyriltasse/DDFacet/blob/{BRANCH}/": "DDFacet",
    f"https://github.com/cyriltasse/killMS/blob/{BRANCH}/": "killMS",
}
LOCAL_ONLY = {"index.md", "testing.md", "references.md"}


def _option_list_from_parset_py(path):
    import ast
    tree = ast.parse(path.read_text())
    for node in ast.walk(tree):
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "option_list"):
            names = set()
            for elt in node.value.elts:
                if isinstance(elt, ast.Tuple) and len(elt.elts) >= 2:
                    second = elt.elts[1]
                    if isinstance(second, ast.Constant) and isinstance(second.value, str):
                        names.add(second.value)
            return names
    return None


def _options_from_doc_pipeline(path):
    text = path.read_text()
    return set(re.findall(r"^\|\s*`([A-Za-z0-9_]+)`\s*\|\s*(?:int|float|bool|str|list)\s*\|",
                          text, re.M))


def _parset_cfg_options(path):
    sections = {}
    section = None
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if stripped.startswith("[") and stripped.endswith("]"):
            section = stripped[1:-1]
            sections.setdefault(section, set())
            continue
        if section is not None and "=" in line and not line.lstrip().startswith("#"):
            name = line.split("=", 1)[0].strip()
            if name and not name.startswith("_"):
                sections[section].add(name)
    return sections


def _options_from_doc_ddfacet(path):
    text = path.read_text()
    rows = re.findall(r"^\|\s*`--([A-Za-z0-9]+)-([A-Za-z0-9_]+)`\s*\|", text, re.M)
    return {"%s-%s" % (section, option) for section, option in rows}


def _options_from_doc_killms(path):
    text = path.read_text()
    rows = re.findall(
        r"^\|\s*`(?:--)?([A-Za-z][A-Za-z0-9_]*)`\s*\|[^|\n]*\|\s*"
        r"(?:str|int|float|bool|parset only)\s*\|", text, re.M)
    return set(rows)


def check_option_tables(repo_root):
    """Return a list of error strings for one repository."""
    errors = []
    docs = repo_root / "docs"
    if repo_root.name == "ddf-pipeline":
        doc_page = docs / "reference" / "options.md"
        src = repo_root / "utils" / "parset.py"
        if doc_page.is_file() and src.is_file():
            documented = _options_from_doc_pipeline(doc_page)
            expected = _option_list_from_parset_py(src)
            if expected is None:
                errors.append("could not parse option_list in %s" % src)
            else:
                missing = sorted(expected - documented)
                extra = sorted(documented - expected)
                if missing:
                    errors.append("ddf-pipeline options missing from docs: %s" % ", ".join(missing))
                if extra:
                    errors.append("ddf-pipeline options documented but not in parser: %s" % ", ".join(extra))
    elif repo_root.name == "DDFacet":
        doc_page = docs / "reference" / "ddf-options.md"
        src = repo_root / "DDFacet" / "Parset" / "DefaultParset.cfg"
        if doc_page.is_file() and src.is_file():
            sections = _parset_cfg_options(src)
            expected = {"%s-%s" % (s, o) for s, opts in sections.items() for o in opts}
            documented = _options_from_doc_ddfacet(doc_page)
            missing = sorted(expected - documented)
            extra = sorted(documented - expected)
            if missing:
                errors.append("DDFacet options missing from docs: %s" % ", ".join(missing))
            if extra:
                errors.append("DDFacet options documented but not in parser: %s" % ", ".join(extra))
    elif repo_root.name == "killMS":
        doc_page = docs / "reference" / "kms-options.md"
        src = repo_root / "killMS" / "Parset" / "DefaultParset.cfg"
        if doc_page.is_file() and src.is_file():
            sections = _parset_cfg_options(src)
            expected = {o for opts in sections.values() for o in opts}
            documented = _options_from_doc_killms(doc_page)
            missing = sorted(expected - documented)
            extra = sorted(documented - expected)
            if missing:
                errors.append("killMS options missing from docs: %s" % ", ".join(missing))
            if extra:
                errors.append("killMS options documented but not in parser: %s" % ", ".join(extra))
    return errors


def _doc_markdown_files(repo_root):
    docs = repo_root / "docs"
    files = []
    if docs.is_dir():
        for path in sorted(docs.rglob("*.md")):
            rel = path.relative_to(docs)
            if rel.parts[0] in ("adr", "agents") or path.name in LOCAL_ONLY:
                continue
            files.append(path)
    for name in ("README.md",):
        path = repo_root / name
        if path.is_file():
            files.append(path)
    return files


def _strip_code_blocks(text):
    lines = []
    in_fence = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_fence = not in_fence
            lines.append("")
            continue
        lines.append("" if in_fence else line)
    return "\n".join(lines)


def check_links(repo_root, repos):
    """Return list of (file, link) broken links and missing cross-repo targets."""
    errors = []
    files = _doc_markdown_files(repo_root)
    for path in files:
        text = _strip_code_blocks(path.read_text(errors="ignore"))
        for match in re.finditer(r"\[[^\]]*\]\(([^)]+)\)", text):
            target = match.group(1).strip().split()[0].strip("<>")
            if not target or target.startswith("#") or target.startswith("mailto:"):
                continue
            if target.startswith(("http://", "https://")):
                for prefix, repo_name in URL_PREFIXES.items():
                    if target.startswith(prefix):
                        if repo_name not in repos:
                            continue
                        rest = target[len(prefix):].split("#")[0]
                        target_path = repos[repo_name] / rest
                        if not target_path.exists():
                            errors.append((str(path.relative_to(repo_root)), target))
                        break
                continue
            local = (path.parent / target.split("#")[0]).resolve()
            if not local.exists():
                errors.append((str(path.relative_to(repo_root)), target))
    return errors


def check_forbidden(repo_root):
    errors = []
    pattern = re.compile(r"oskar|DDF-docs", re.I)
    for path in _doc_markdown_files(repo_root):
        for lineno, line in enumerate(path.read_text(errors="ignore").splitlines(), 1):
            if pattern.search(line):
                errors.append("%s:%d mentions %r" % (path.relative_to(repo_root), lineno,
                                                   pattern.search(line).group(0)))
    return errors


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=None,
                        help="ddf-pipeline checkout (default: parent of scripts/)")
    args = parser.parse_args(argv)
    root = pathlib.Path(args.root).resolve() if args.root else pathlib.Path(__file__).resolve().parent.parent
    repos = {"ddf-pipeline": root}
    for name in ("DDFacet", "killMS"):
        sibling = root.parent / name
        if sibling.is_dir():
            repos[name] = sibling
    failed = False
    for name, repo in repos.items():
        problems = check_option_tables(repo)
        problems += ["%s: link %s" % f for f in check_links(repo, repos)]
        problems += check_forbidden(repo)
        if problems:
            failed = True
            print("[FAIL] %s" % name)
            for problem in problems:
                print("   %s" % problem)
        else:
            print("[ok] %s docs" % name)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
