"""Shared directory validation for calculations and example export."""

import ntpath
import sys
from collections.abc import Callable
from pathlib import Path, PureWindowsPath
from stat import FILE_ATTRIBUTE_REPARSE_POINT, S_ISDIR, S_ISLNK
from typing import cast


def _reserved_windows_component(part: str) -> bool:
    is_reserved = cast(Callable[[str], bool] | None, getattr(ntpath, "isreserved", None))
    if is_reserved is not None:
        return is_reserved(part)
    return PureWindowsPath(part).is_reserved() or ":" in part or part.endswith((".", " "))


def validate_output_path(destination: Path) -> Path:
    """Require a new directory beneath an existing, non-redirected parent."""
    if ".." in destination.parts:
        msg = "output directory must not traverse parent components"
        raise ValueError(msg)
    target = destination.absolute()
    if sys.platform == "win32" and any(_reserved_windows_component(part) for part in target.parts[1:]):
        msg = "output path contains a Windows device, stream or ambiguous component"
        raise ValueError(msg)
    for path in reversed(target.parents):
        info = path.lstat()
        if S_ISLNK(info.st_mode) or (
            sys.platform == "win32" and info.st_file_attributes & FILE_ATTRIBUTE_REPARSE_POINT
        ):
            msg = f"output directory must not traverse symbolic links or reparse points: {path}"
            raise ValueError(msg)
        if not S_ISDIR(info.st_mode):
            msg = f"output parent is not a directory: {path}"
            raise NotADirectoryError(msg)
    try:
        target.lstat()
    except FileNotFoundError:
        return target
    msg = f"output directory already exists: {destination}"
    raise FileExistsError(msg)
