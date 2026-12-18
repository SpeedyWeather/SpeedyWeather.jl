# Zenodo creators from GitHub contributors, updated via a PR label

> Status: **completed**. Workflow, generator script and initial `.zenodo.json` added.

Date of initial draft: 2026-12-18

Base revision: 0dba778f08be461b97502582fc2a3b100fa7c3f1

## Originating prompt

> Why do the Zenodo author's say "SpeedyWeather contributors" only?

> What if a new person is contributing at a later release? I don't want to deal with this manually

> please open a PR do define this workflow running on every push to main

## Revision log

> Related, the zenodo DOI has to wrong license attached, why is that?
> → `LICENSE` is EUPL-1.2 but `CITATION.cff` said MIT. Both `.zenodo.json` (`eupl-1.2`) and `CITATION.cff` (`EUPL-1.2`) now state the actual license.

> The abstract in the CITATION.cff should also be updated to our current repo description
> → abstract updated; `.zenodo.json` description follows the repo description automatically.

> Hold on, with this workflow, every commit to main would get a second commit with an updated `.zenodo.json` ?

> Can we create a label like "update zenodo authors" such that the workflow would run when that label is added to a PR? Then we can remember to add it to a version bumping PR
> → trigger changed from every push to `main` to the PR label; ties in commit count broken by login so reruns are deterministic.

## Problem description

Without a `.zenodo.json`, Zenodo takes its creators from the top-level `authors` of
`CITATION.cff`, which is the single entry "SpeedyWeather contributors". Every version DOI
therefore lists no names. The license on the records is also wrong. Keeping a list
by hand is error-prone as new people contribute.

## Background

Zenodo's GitHub integration reads `.zenodo.json` (preferred over `CITATION.cff`) at the
release tag. Tags are created by TagBot after registration, so the file must already be
current on `main` when a release is made.

## Summary of changes

- `.github/workflows/zenodo_authors.yml`: when a PR gets the label `update zenodo authors`
  (meant for the version-bump PR before a release), or manually, run the generator on `main`
  and commit `.zenodo.json` to `main` if it changed (`[skip ci]`). Uses
  `pull_request_target` so fork PRs work too; only `main` is checked out, never PR code.
- `.github/scripts/zenodo_creators.py`: Python stdlib only. Lists contributors via the
  GitHub API, drops bots, uses the GitHub profile name (or login), ordered by number
  of commits, ties by login. Keeps other `.zenodo.json` fields, sets title, `upload_type`, `license` (`eupl-1.2`, as in `LICENSE`).
- `.github/zenodo_authors.toml`: optional per-login `name`, `orcid`, `affiliation`, `exclude`.
- `.zenodo.json`: initial version generated from the current contributors.
- `CITATION.cff`: license corrected from MIT to EUPL-1.2, abstract set to the current repo description (authors unchanged).
- `.zenodo.json` `description` taken from the GitHub repo description on every run.

## Testing and verification

Generator run locally against the GitHub API: 41 creators written, first entries match
the main contributors.

## Documentation changes

None beyond the comments in `zenodo_authors.toml`.

## Known limitations

- If `main` is protected against pushes from `GITHUB_TOKEN`, the commit step fails; the
  workflow then needs a token allowed to bypass protection, or should open a PR instead.
- Co-authors credited only via `Co-authored-by` trailers are not in the contributors API.
- Existing Zenodo records are not changed; edit them by hand on zenodo.org if wanted.
- Profile names are used as written (e.g. "Given Family"), not split into family/given.

## Future work

- Fill `zenodo_authors.toml` with ORCIDs/affiliations of the paper authors.
