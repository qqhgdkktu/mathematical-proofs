"""Check the bibliography and its links in the front page, without network access."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parents[1]
RAW = "https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/"


def check(records, readme, research_ref=None):
    if not records:
        raise ValueError("Empty bibliography")
    for field in ("id", "title", "URL"):
        for value, count in Counter(item[field] for item in records).items():
            if count > 1:
                raise ValueError(f"Duplicate {field}: {value}")

    links = set(re.findall(r"\]\(([^)]+)\)", readme))
    abstracts = {}
    for line in readme.splitlines():
        if "[Abstract](" not in line:
            continue
        pages = re.findall(r"\[Abstract\]\((https://mikitaaharodni\.com/papers/[^)]+\.html)\)", line)
        if len(pages) != 1 or pages[0] in abstracts:
            raise ValueError(f"Missing or duplicate abstract page: {line[:100]}")
        abstracts[pages[0]] = set(re.findall(r"\]\(([^)]+\.pdf)\)", line))

    matched = set()
    for item in records:
        for field in ("id", "title", "author", "issued", "abstract", "archive",
                      "genre", "language", "keyword", "URL"):
            if not item.get(field):
                raise ValueError(f"Missing {field} in {item.get('id')}")
        url = item["URL"]
        parsed = urlsplit(url)
        if parsed.scheme != "https" or not parsed.hostname or not parsed.path.endswith(".pdf"):
            raise ValueError(f"Expected a direct HTTPS PDF URL: {url}")
        if item["language"] == "en" and item["title"] not in readme:
            raise ValueError(f"English title missing in README: {item['title']}")

        targets = {url}
        if url.startswith(RAW):
            ref, path = url[len(RAW):].split("/", 1)
            if ref == "research":
                if research_ref:
                    subprocess.run(["git", "cat-file", "-e", f"{research_ref}:{path}"],
                                   cwd=ROOT, check=True)
            else:
                targets.add(path)
                if not (ROOT / path).is_file():
                    raise ValueError(f"Missing file: {path}")
        if not links.intersection(targets):
            raise ValueError(f"PDF not linked from README: {item['id']}")
        pages = [page for page, pdfs in abstracts.items() if pdfs.intersection(targets)]
        if len(pages) != 1 or pages[0] in matched:
            raise ValueError(f"Expected a distinct abstract beside the PDF: {item['id']}")
        matched.add(pages[0])
    if matched != set(abstracts):
        raise ValueError("Uncatalogued abstract link in README")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research-ref", help="Local Git ref for the research branch")
    args = parser.parse_args()
    papers = json.loads((ROOT / "papers.json").read_text(encoding="utf-8"))
    check(papers, (ROOT / "README.md").read_text(encoding="utf-8"), args.research_ref)
    print(f"{len(papers)} distinct records with PDF and abstract links in README")
    for archive, count in Counter(item["archive"] for item in papers).items():
        print(f"{archive}: {count}")
