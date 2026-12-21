# Publishing FFA Toolkit alphas

[Initial release PR and publication record](https://github.com/Chain-Frost/ffa-toolkit/pull/178)
covers [v0.1.0a1](https://github.com/Chain-Frost/ffa-toolkit/tree/v0.1.0a1) at
`685005baff6dcb2e82a0e1d91da60327e0691d78`. Check the
[publication run](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/50750858891)
and [PyPI version](https://pypi.org/project/ffa-toolkit/0.1.0a1/) for the upload and verification status.

## Release policy

PR #179 enables automation without publishing its own merge. The owner approved automatic alpha publication for each merged PR on protected main, including
documentation changes. The merge authorizes the next alpha. Review the release impact before merging.
Keep the existing independent review requirement and required Windows CPython 3.11 quality check.
Space merges so each release completes before the next merge. As in ryan-tools, a newer tip supersedes
a stale run. Never publish a superseded commit to fill a gap. Stable versions, other release series
and native Flike equivalence are outside this authorization. See the [supported calculations](initial-delivery-matrix.md).

Only a successful **push** run of `.github/workflows/python-quality.yml` from this repository's main
at the current SHA can initiate publication. The release workflow checks the associated merged PR and
its base repository, branch and merge SHA. A manual dispatch only validates the selected revision.
The repository variable `PYPI_PUBLISH_ENABLED` must equal `true` for unattended releases.
Set it to `false` to pause future publication. Check in-flight jobs separately before maintenance.

## Reproducing a release

The full-history build checkout starts at source version `0.1.0.dev0`. The release number equals
the first-parent distance from the immutable first alpha commit, counting #179 as the skipped
cutover step. For example the next main merge after #179
produces `0.1.0a2`. Repeating the same commit yields the same version. The development placeholder
does not identify a published package. In a disposable checkout of an exact release SHA after #179,
`python scripts/release_alpha.py <full-sha>` writes the matching project metadata, CLI version,
installation pin and documentation links before the build. The tagged Git source retains the
placeholder. The sdist includes the generated metadata and can be installed without Git.

Full pytest (both comparator seeds), Ruff, strict Pyright, build, distribution checks and outside-checkout
wheel smoke run on Windows CPython 3.11. The workflow compares wheel and sdist metadata to the generated
version. An existing PyPI version suppresses upload. Only a 404 permits proceeding. A separate tag job
with contents write access creates or verifies the exact protected `v0.1.0a*` tag. Updates and deletions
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
