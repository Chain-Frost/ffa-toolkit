# Publishing FFA Toolkit releases

[PR #178](https://github.com/Chain-Frost/ffa-toolkit/pull/178) shipped
[0.1.0a1 on PyPI](https://pypi.org/project/ffa-toolkit/0.1.0a1/) from protected tag
`v0.1.0a1` at `685005baff6dcb2e82a0e1d91da60327e0691d78`.
The [release receipt](https://github.com/Chain-Frost/ffa-toolkit/releases/tag/v0.1.0a1)
records the checksums and qualification. The [upload](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/50750858891/job/156612245634)
succeeded before a PowerShell syntax error in the verification job.
[Read-only recovery](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/50752710327)
verified both original artifacts, signed attestations and separate PyPI installations without another upload.

## Release policy

PR #179 introduced automatic alpha publication for merged PRs on protected main,
including documentation changes. Confirm that the current owner authorisation covers
publication before merging with automation enabled. If publication is on hold, verify
that the repository switch is disabled before merging. A successful quality check
alone cannot establish whether an upload occurred. Check the release workflow and
the published artifact verification for the actual revision.
Keep the existing independent review requirement and required Windows CPython 3.11 quality check.
Space merges so each release completes before the next merge. As in ryan-tools, a newer tip supersedes
a stale run. Never publish a superseded commit to fill a gap. Calendar releases are authorised. Publishing a package does not establish
native Flike equivalence. See the [supported calculations](initial-delivery-matrix.md).

Only a successful **push** run of `.github/workflows/python-quality.yml` from this repository's main
at the current SHA can initiate publication. The release workflow checks the associated merged PR and
its base repository, branch and merge SHA. A manual dispatch with no input exercises the build on an eligible revision.
For read-only recovery within the seven-day artifact retention period, set `verify_run` to the original
main publishing run ID. This verifies that run's artifacts against the protected tag and PyPI.
Neither manual path can create a tag or publish.
The repository variable `PYPI_PUBLISH_ENABLED` must equal `true` for unattended releases.
Set it to `false` to pause future publication. Check in-flight jobs separately before maintenance.

## Reproducing a release

The full-history build checkout starts at source version `0.1.0.dev0`. New releases use
`YY.M.D.N` with the Perth date and a daily revision starting at 1. A historical
calendar alpha such as `26.12.31.2a1` consumes revision 2. The next release
on that date is `26.12.31.3`. Existing tags and published files stay unchanged.
The package can be installed without opting into prereleases. The first-parent
anchor still guards eligibility. Allocation advances past PyPI and Git history.
A tagged checkout reuses its protected tag. The development placeholder
does not identify a published package. In a disposable checkout of an exact release SHA after #179,
`python scripts/release_calendar.py <full-sha>` writes the matching project metadata, CLI version,
installation pin and documentation links before the build. The tagged Git source retains the
placeholder. The sdist includes the generated metadata and can be installed without Git.

Full pytest (both comparator seeds), Ruff, strict Pyright, build, distribution checks and outside-checkout
wheel smoke run on Windows CPython 3.11. The workflow compares wheel and sdist metadata to the generated
version. An existing PyPI version suppresses upload. Only a 404 permits proceeding. A separate tag job
with contents write access creates or verifies the exact protected calendar release tag. Updates and deletions
are blocked. Neither job has OIDC write access.

## Trusted Publishing and verification

| Field | Value |
| --- | --- |
| PyPI project | `ffa-toolkit` |
| GitHub owner | `Chain-Frost` |
| Repository | `ffa-toolkit` |
| Workflow filename | `pypi-publish.yml` |
| GitHub environment | `pypi` |

Keep the environment restricted to main, without administrator bypass or a manual reviewer.
Only the upload job receives OIDC write permission. It checks main and the tag again immediately
before uploading the same run's validated distributions with attestations. Use no personal PyPI tokens.

The Windows verification job compares both PyPI SHA-256 values with the uploaded artifacts, verifies
signed attestations and the publisher identity, then installs each file separately and checks the CLI
outside the checkout. Retain run links, resolved SHA, tag, file URLs and hashes in the release record.
A failed verification may follow a successful upload. Check [PyPI](https://pypi.org/project/ffa-toolkit/)
and the [integrity API](https://docs.pypi.org/api/integrity/) before recovery. Never move a tag or retry
an upload blindly. To recover a pre-upload failure on the current tip, rerun the failed job or the
original main push CI after resolving the cause. Manual dispatch cannot publish.

See [Trusted Publishing](https://docs.pypi.org/trusted-publishers/using-a-publisher/).
