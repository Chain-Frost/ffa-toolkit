# Publishing FFA Toolkit

The first candidate is `ffa-toolkit==0.1.0a1` under Sustainable Use License 1.0.
The command is `ffa` and the internal namespace is `ffa_methods`. See the
[changelog](../CHANGELOG.md) and [supported calculations](initial-delivery-matrix.md).
The alpha covers the documented subset. Remaining work in issues #1 and #5 stays open.
No native Flike equivalence is claimed.

## Preflight

Confirm the pending entry in the [owner's PyPI account](https://pypi.org/manage/account/publishing/).
Re-register if missing. A pending publisher [does not reserve a name](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/).
Check both the name and the publisher immediately before release. Stop on an unexpected registration.

| Field | Value |
| --- | --- |
| PyPI project | `ffa-toolkit` |
| GitHub owner | `Chain-Frost` |
| Repository | `ffa-toolkit` |
| Workflow filename | `pypi-publish.yml` |
| GitHub environment | `pypi` |

## Owner-controlled release

1. Keep `PYPI_PUBLISH_ENABLED=false` during preparation. Obtain independent review on the
   final PR commit, green required Windows CPython 3.11 CI and manual full Python quality
   qualification (both comparator seeds). Record the runs and explicit owner acceptance of
   this limited scope. Keep the licence, notices and admission checks intact.
2. After approval, merge the reviewed PR. Confirm the resulting main SHA, tree and successful
   push checks. Protect `v0.1.0a1` against update and deletion before tagging that SHA.
   Verify the remote tag resolves to the approved main commit.
3. Check that the `pypi` environment allows only the main branch, requires Chain-Frost review
   and disallows administrator bypass. Check for other active dispatches. Enable the repository
   gate for this run only. Dispatch `pypi-publish.yml` on main with `publish=true`,
   `approve_alpha=true` and `release_tag=v0.1.0a1`. The only admitted prerelease is this
   exact alpha. Stable releases require the alpha switch off. Both switches default to false.
4. Review validation logs and both file hashes before owner deployment approval. Validation
   runs full pytest, build, distribution verification and clean installed CLI smoke on Windows
   Python 3.11. Only the upload job receives OIDC write permission. It rechecks main and tag,
   then publishes the same run's artifacts with attestations. Restore the gate to false on
   completion, cancellation or failure. Never upload a dummy package or use a personal token.
5. Check the read-only Windows verification job for both SHA-256 matches, publisher identity,
   signed attestations and separate wheel and sdist installs. Record the version, tag, SHA,
   PR, reviews, CI and publishing runs, PyPI links, file hashes, provenance and limitations
   in the GitHub receipt. Link that receipt here after publication. If verification fails,
   inspect PyPI before taking action. Never blindly rerun an upload or move a released tag.

Pushes, tags and releases do not dispatch publishing. A manual run with `publish=false` on
main performs validation only and retains the distributions for seven days. It cannot confirm
PyPI authentication. See [Trusted Publishing](https://docs.pypi.org/trusted-publishers/using-a-publisher/).
