"""Install and exercise the wheel from a clean venv outside the checkout."""

import sys
from pathlib import Path

if __package__:
    from .installed_smoke.runner import smoke_installed
else:
    from installed_smoke.runner import smoke_installed


def main(args: list[str] | None = None) -> int:
    """Accept the build output directory as the sole argument."""
    argv = sys.argv[1:] if args is None else args
    if len(argv) != 1:
        msg = "usage: python scripts/smoke_installed.py DIST_DIRECTORY"
        raise SystemExit(msg)
    smoke_installed(Path(argv[0]).resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
