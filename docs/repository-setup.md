# Repository setup

See [development](development.md) for executable commands and CI policy. Windows CPython 3.11 is
the sole current validation target. Other versions/platforms do not require new qualification runs. `pyproject.toml` pins tools and strict Pyright; `ruff.toml` sets 120-column formatting.
Use isolated environments and verify wheels outside checkout. The distribution name is `ffa-toolkit`,
the internal namespace is `ffa_methods`, and the installed command is `ffa`.
