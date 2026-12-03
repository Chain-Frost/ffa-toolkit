# Repository setup

See [development](development.md) for executable commands and CI policy. Use CPython 3.11 on any
supported operating system for development and validation. Retain the required single hosted Windows
3.11 job without redundant platform/version campaigns. `pyproject.toml` pins tools and strict
Pyright; `ruff.toml` sets 120-column formatting.
Use isolated environments and verify wheels outside checkout. The distribution name is `ffa-toolkit`,
the internal namespace is `ffa_methods`, and the installed command is `ffa`.
