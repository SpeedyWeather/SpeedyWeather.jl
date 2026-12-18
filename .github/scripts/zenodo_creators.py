"""Regenerate .zenodo.json with all GitHub contributors as Zenodo creators.

Run by .github/workflows/zenodo_authors.yml when a PR gets the "update zenodo authors"
label. Contributors are ordered by number of commits (ties by login). Optional
per-person metadata (name, ORCID, affiliation, exclusion) is read from .github/zenodo_authors.toml, keyed by GitHub login.
"""

import json
import os
import sys
try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11, only for local testing
    tomllib = None
import urllib.request

REPO = os.environ.get("GITHUB_REPOSITORY", "SpeedyWeather/SpeedyWeather.jl")
TOKEN = os.environ.get("GITHUB_TOKEN")
OVERRIDES = ".github/zenodo_authors.toml"
OUTPUT = ".zenodo.json"


def api(path):
    request = urllib.request.Request(f"https://api.github.com/{path}")
    request.add_header("Accept", "application/vnd.github+json")
    if TOKEN:
        request.add_header("Authorization", f"Bearer {TOKEN}")
    with urllib.request.urlopen(request) as response:
        return json.load(response)


def contributors():
    page, everyone = 1, []
    while batch := api(f"repos/{REPO}/contributors?per_page=100&page={page}"):
        everyone += batch
        page += 1
    return [c for c in everyone if c["type"] == "User" and not c["login"].endswith("[bot]")]


def main():
    overrides = {}
    if tomllib and os.path.exists(OVERRIDES):
        with open(OVERRIDES, "rb") as file:
            overrides = tomllib.load(file)

    creators = []
    by_commits = sorted(contributors(), key=lambda c: (-c["contributions"], c["login"].lower()))
    for contributor in by_commits:
        login = contributor["login"]
        extra = overrides.get(login, {})
        if extra.get("exclude", False):
            continue
        name = extra.get("name") or api(f"users/{login}").get("name") or login
        creator = {"name": name}
        for key in ("orcid", "affiliation"):
            if key in extra:
                creator[key] = extra[key]
        creators.append(creator)

    metadata = {}
    if os.path.exists(OUTPUT):
        with open(OUTPUT) as file:
            metadata = json.load(file)
    metadata.setdefault("title", "SpeedyWeather.jl")
    metadata.setdefault("upload_type", "software")
    metadata.setdefault("license", "eupl-1.2")
    metadata["description"] = api(f"repos/{REPO}")["description"]
    metadata["creators"] = creators

    with open(OUTPUT, "w") as file:
        json.dump(metadata, file, indent=2, ensure_ascii=False)
        file.write("\n")
    print(f"{len(creators)} creators written to {OUTPUT}", file=sys.stderr)


if __name__ == "__main__":
    main()
